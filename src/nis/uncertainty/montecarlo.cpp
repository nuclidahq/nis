#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

#include <Eigen/Eigenvalues>

#include "nis/cram.hpp"
#include "nis/decayheat.hpp"
#include "nis/solver.hpp"
#include "nis/io/helpers.hpp"

#include "nis/uncertainty/parallel.hpp"
#include "nis/uncertainty/setup.hpp"

// Monte Carlo uncertainty propagation: each sample changes all the parameters at the same time, makes the matrices
// again and solves all the steps. The parameters are lognormal: the mean of each is its nominal value, they have the
// relative covariance of the data, and they stay positive (a normal distribution gives negative half-lives and cross
// sections for large uncertainties). The branching ratios of a nuclide, and the yields of a yield set, are then
// normalised to their nominal sums.

namespace nis {
    namespace uncertainty {

        double normal_quantile(double p){
            if(!(p > 0.0) || !(p < 1.0)){
                throw std::invalid_argument("normal_quantile needs 0 < p < 1");
            }
            // P. J. Acklam's rational approximation (relative error 1.15e-9), then one step of Halley's method
            // with the exact distribution (std::erfc), which gives full double precision
            static const double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                                       1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
            static const double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                                       6.680131188771972e+01, -1.328068155288572e+01};
            static const double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                                       -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
            static const double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                                       3.754408661907416e+00};
            const double p_low = 0.02425;
            double x;
            if(p < p_low){
                const double q = std::sqrt(-2.0*std::log(p));
                x = (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5])/((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
            }
            else if(p <= 1.0 - p_low){
                const double q = p - 0.5;
                const double r = q*q;
                x = (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5])*q
                    /(((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1.0);
            }
            else{
                const double q = std::sqrt(-2.0*std::log(1.0 - p));
                x = -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5])/((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1.0);
            }
            const double e = 0.5*std::erfc(-x/std::sqrt(2.0)) - p;
            const double u = e*2.5066282746310002*std::exp(x*x/2.0);
            return x - u/(1.0 + x*u/2.0);
        }

        namespace {

            // a uniform number in (0, 1) from 52 random bits, strictly inside (0, 1) and the same on all platforms
            double _uniform(std::mt19937_64& rng){
                return (static_cast<double>(rng() >> 12) + 0.5)*(1.0/4503599627370496.0);
            }

            Eigen::MatrixXd _normal_samples(const Options& options, int n_params, unsigned long long seed){
                const int n = options.samples;
                if(n < 2){
                    throw std::invalid_argument("Monte Carlo needs at least 2 samples");
                }
                std::mt19937_64 rng(seed);
                Eigen::MatrixXd z(n, n_params);
                if(options.sampling == "random"){
                    for(int j = 0; j < n_params; ++j){
                        for(int i = 0; i < n; ++i){
                            z(i, j) = normal_quantile(_uniform(rng));
                        }
                    }
                    return z;
                }
                if(options.sampling == "sobol"){
                    throw std::invalid_argument("Sobol sampling is only in Python (nispy): give the samples, or use lhs or random");
                }
                if(options.sampling != "lhs"){
                    throw std::invalid_argument("The sampling must be lhs or random, not " + options.sampling);
                }
                // Latin hypercube: for each parameter, one sample in each of n strata of equal probability
                std::vector<int> strata(n);
                for(int j = 0; j < n_params; ++j){
                    std::iota(strata.begin(), strata.end(), 0);
                    for(int i = n - 1; i > 0; --i){
                        std::swap(strata[i], strata[static_cast<int>(rng() % static_cast<unsigned long long>(i + 1))]);
                    }
                    for(int i = 0; i < n; ++i){
                        z(i, j) = normal_quantile((strata[i] + _uniform(rng))/n);
                    }
                }
                return z;
            }

            // the lognormal distribution of each block: log(f) is normal with covariance S = log(1 + C) and
            // mean -S_ii/2, so the mean of f is 1 and the covariance of f is C
            struct LogBlock {
                std::vector<int> parameters;
                Eigen::MatrixXd factor;
                Eigen::VectorXd half_variance;
            };

            std::vector<LogBlock> _log_blocks(const detail::Setup& setup, std::vector<std::string>& warnings){
                std::vector<LogBlock> blocks;
                for(const auto& block: setup.blocks){
                    const Eigen::MatrixXd s = block.relative_covariance.unaryExpr([](double c){
                        return std::log1p(std::max(c, -0.999999));
                    });
                    Eigen::MatrixXd factor;
                    if(s.rows() == 1){
                        factor = Eigen::MatrixXd::Constant(1, 1, std::sqrt(std::max(s(0, 0), 0.0)));
                    } else {
                        // A valid PSD covariance C with strong negative correlations can map to an indefinite
                        // S = log(1 + C) because lognormal variables have a tighter negative-correlation bound.
                        // Project S onto the PSD cone so sampling still succeeds with E[f] = 1.
                        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(s);
                        if(solver.info() != Eigen::Success){
                            throw std::runtime_error("Could not decompose the log-space covariance matrix of " + block.name);
                        }
                        const Eigen::VectorXd& values = solver.eigenvalues();
                        const double largest = std::max(values.cwiseAbs().maxCoeff(), 0.0);
                        if(values.minCoeff() < -1e-6*largest){
                            warnings.push_back("The log-space covariance of " + block.name
                                               + " was projected to the nearest positive semi-definite matrix");
                        }
                        factor = solver.eigenvectors()*values.cwiseMax(0.0).cwiseSqrt().asDiagonal();
                    }
                    // the variance of the factor, so that the mean of f is exactly 1
                    const Eigen::VectorXd half_variance = 0.5*(factor*factor.transpose()).diagonal();
                    blocks.push_back({block.parameters, std::move(factor), half_variance});
                }
                return blocks;
            }

            Eigen::VectorXd _factors(const std::vector<LogBlock>& blocks, const Eigen::VectorXd& z, int n_params){
                Eigen::VectorXd f = Eigen::VectorXd::Ones(n_params);
                for(const auto& block: blocks){
                    const Eigen::VectorXd zb = z(block.parameters);
                    f(block.parameters) = (block.factor*zb - block.half_variance).array().exp().matrix();
                }
                return f;
            }

            // The data of one sample: each parameter changed by its factor f (nominal*f), with the branching ratios
            // and the yield sets normalised to their nominal sums. Only the changes are made, from the decay rows,
            // the yield sets and the effects of the setup, so the nuclear data is not copied.
            struct SampledData {
                Eigen::SparseMatrix<double> decay_mat;
                Eigen::SparseMatrix<double> reaction_mat;
                core::DecayEnergyData<double> energy_data;
            };

            void _add(detail::Triplets& out, const detail::Triplets& triplets, double factor){
                if(factor == 0.0){
                    return;
                }
                for(const auto& t: triplets){
                    out.emplace_back(t.row(), t.col(), t.value()*factor);
                }
            }

            Eigen::SparseMatrix<double> _with_changes(const Eigen::SparseMatrix<double>& nominal,
                                                      const detail::Triplets& changes){
                if(changes.empty()){
                    return nominal;
                }
                Eigen::SparseMatrix<double> delta(nominal.rows(), nominal.cols());
                delta.setFromTriplets(changes.begin(), changes.end());
                return nominal + delta;
            }

            SampledData _sample_data(const detail::Setup& setup, const Eigen::VectorXd& f){
                using detail::Kind;
                SampledData sampled;
                sampled.energy_data = setup.energy_data;
                detail::Triplets decay_changes;
                detail::Triplets reaction_changes;
                double flux = 1.0;

                // the factors of the decay rows: the half-life and the branching ratio of each mode
                std::vector<double> half_life(setup.rows.size(), 1.0);
                std::vector<std::vector<double>> branching(setup.rows.size());
                for(std::size_t r = 0; r < setup.rows.size(); ++r){
                    branching[r].assign(setup.rows[r].modes.size(), 1.0);
                }
                // the yield sets: sum over the parameters of coefficient*(f - 1), and if a parameter changes
                std::vector<double> yield_sum(setup.yield_sets.size(), 0.0);
                std::vector<char> yield_changed(setup.yield_sets.size(), 0);

                for(std::size_t p = 0; p < setup.parameters.size(); ++p){
                    const auto& parameter = setup.parameters[p];
                    const auto& effect = parameter.effect;
                    const double factor = f(static_cast<Eigen::Index>(p));
                    switch(parameter.kind){
                        case Kind::half_life:
                            half_life[parameter.row] = factor;
                            break;
                        case Kind::branching_ratio:
                            branching[parameter.row][parameter.mode] = factor;
                            break;
                        case Kind::decay_energy: {
                            auto& energy = sampled.energy_data;
                            Eigen::VectorXd& values = (parameter.energy == detail::Energy::light_particle) ? energy.light_particle
                                : ((parameter.energy == detail::Energy::electromagnetic) ? energy.electromagnetic
                                                                                         : energy.heavy_particle);
                            values(effect.index) *= factor;
                            break;
                        }
                        case Kind::fission_yield:
                        case Kind::sf_yield:
                            yield_sum[effect.yield_set] += effect.yield_coefficient*(factor - 1.0);
                            yield_changed[effect.yield_set] = 1;
                            break;
                        case Kind::reaction:
                            _add(reaction_changes, effect.reaction, factor - 1.0);
                            break;
                        case Kind::flux:
                            flux = factor;
                            break;
                    }
                }

                // The change of each yield set: y_p -> y_p*f_p*S/T' with T' = sum_q y_q f_q, so with P the production
                // of the set and E_p the production of product p (rate*y_p, the effect of its parameter),
                //     change = (S/T') sum_p (f_p - 1) E_p + (S/T' - 1) P,   S/T' = 1/(1 - sum_p coefficient_p (f_p - 1))
                // with coefficient_p = -y_p/S.
                std::vector<detail::Triplets> yield_changes(setup.yield_sets.size());
                std::vector<double> ratio(setup.yield_sets.size(), 1.0);
                for(std::size_t s = 0; s < setup.yield_sets.size(); ++s){
                    if(yield_changed[s]){
                        ratio[s] = 1.0/(1.0 - yield_sum[s]);
                        _add(yield_changes[s], setup.yield_sets[s].production, ratio[s] - 1.0);
                    }
                }
                for(std::size_t p = 0; p < setup.parameters.size(); ++p){
                    const auto& parameter = setup.parameters[p];
                    if((parameter.kind == Kind::fission_yield) || (parameter.kind == Kind::sf_yield)){
                        const auto& effect = parameter.effect;
                        _add(yield_changes[effect.yield_set], parameter.kind == Kind::fission_yield ? effect.reaction : effect.decay,
                             ratio[effect.yield_set]*(f(static_cast<Eigen::Index>(p)) - 1.0));
                    }
                }
                // fission: a part of the reaction matrix, scaled by the factor of the fission reaction too (its own
                // change, (f - 1) times the nominal production, is in the reaction change). Spontaneous fission: with
                // the decay row below.
                std::vector<int> sf_set_of_row(setup.rows.size(), -1);
                for(std::size_t s = 0; s < setup.yield_sets.size(); ++s){
                    const auto& set = setup.yield_sets[s];
                    if(!yield_changed[s]){
                        continue;
                    }
                    if(set.reaction){
                        const double rate = set.reaction_parameter >= 0 ? f(set.reaction_parameter) : 1.0;
                        _add(reaction_changes, yield_changes[s], rate);
                    }
                    else{
                        sf_set_of_row[set.row] = static_cast<int>(s);
                    }
                }

                // The decay rows: with r_m = f_m*S/sum_k br_k f_k the change of the branching ratio of mode m,
                //     row = (1/f_h) [loss + sum_m r_m M_m + sum_{m in SF} r_m (br_m/sf_ratio) change_sf]
                // where M_m is the nominal production of mode m and change_sf the change of the spontaneous fission
                // production at the nominal rate.
                for(std::size_t r = 0; r < setup.rows.size(); ++r){
                    const auto& row = setup.rows[r];
                    const auto& f_modes = branching[r];
                    const bool branching_changed = std::any_of(f_modes.begin(), f_modes.end(), [](double v){ return v != 1.0; });
                    const int sf_set = sf_set_of_row[r];
                    if((half_life[r] == 1.0) && !branching_changed && (sf_set < 0)){
                        continue;
                    }
                    const double inverse = 1.0/half_life[r];
                    double weighted = 0.0;
                    for(std::size_t m = 0; m < f_modes.size(); ++m){
                        weighted += row.branching_ratios[m]*f_modes[m];
                    }
                    _add(decay_changes, row.loss, inverse - 1.0);
                    for(std::size_t m = 0; m < row.modes.size(); ++m){
                        const double r_m = weighted > 0.0 ? f_modes[m]*row.branching_sum/weighted : 1.0;
                        _add(decay_changes, row.modes[m], r_m*inverse - 1.0);
                        if((sf_set >= 0) && row.spontaneous_fission[m] && (row.sf_ratio > 0.0)){
                            _add(decay_changes, yield_changes[sf_set], r_m*inverse*row.branching_ratios[m]/row.sf_ratio);
                        }
                    }
                    sampled.energy_data.decay_constants(row.index) = row.decay_constant*inverse;
                }

                sampled.decay_mat = _with_changes(setup.decay_mat, decay_changes);
                if(setup.has_reactions){
                    sampled.reaction_mat = _with_changes(setup.reaction_mat, reaction_changes)*flux;
                }
                return sampled;
            }

            // the results of one step for one sample: activity, heat (total, light, em, heavy), then the nuclides
            constexpr int N_TOTALS = 5;

            void _fill(const std::vector<core::ModelResult<double>>& results, const core::DecayEnergyData<double>& energy,
                       const std::vector<std::vector<std::string>>& names, int sample,
                       std::vector<Eigen::MatrixXd>& values){
                for(std::size_t k = 0; k < results.size(); ++k){
                    const Eigen::VectorXd inventory = io::helpers::vector_from_inventory<double>(results[k].nuclides);
                    const auto heat = core::compute_decay_heat<double>(energy, inventory);
                    Eigen::MatrixXd& v = values[k];
                    v(0, sample) = core::compute_activity<double>(energy, inventory);
                    v(1, sample) = heat.total();
                    v(2, sample) = heat.light_particle;
                    v(3, sample) = heat.electromagnetic;
                    v(4, sample) = heat.heavy_particle;
                    for(std::size_t q = 0; q < names[k].size(); ++q){
                        const auto found = results[k].nuclides.find(names[k][q]);
                        v(N_TOTALS + q, sample) = found != results[k].nuclides.end() ? found->second : 0.0;
                    }
                }
            }

            double _percentile(const std::vector<double>& sorted, double p){
                // linear between the order statistics (the default of numpy)
                const double position = p*(sorted.size() - 1);
                const std::size_t low = static_cast<std::size_t>(std::floor(position));
                const std::size_t high = std::min(low + 1, sorted.size() - 1);
                return sorted[low] + (position - low)*(sorted[high] - sorted[low]);
            }

            Estimate _estimate(double nominal, const Eigen::RowVectorXd& samples){
                const double n = static_cast<double>(samples.size());
                Estimate estimate;
                estimate.value = nominal;
                estimate.mean = samples.mean();
                const Eigen::RowVectorXd centred = samples.array() - estimate.mean;
                const double m2 = centred.squaredNorm()/n;
                const double m4 = centred.array().pow(4).sum()/n;
                const double variance = centred.squaredNorm()/(n - 1.0);
                estimate.std = std::sqrt(variance);
                // the standard error of the standard deviation, from the variance of the sample variance
                // (with the kurtosis of the samples, so it is also right for a distribution that is not normal)
                if(estimate.std > 0.0){
                    const double var_of_variance = std::max(m4 - m2*m2*(n - 3.0)/(n - 1.0), 0.0)/n;
                    estimate.std_error = std::sqrt(var_of_variance)/(2.0*estimate.std);
                }
                std::vector<double> sorted(samples.data(), samples.data() + samples.size());
                if(std::any_of(sorted.begin(), sorted.end(), [](double x){ return std::isnan(x); })){
                    const double nan = std::numeric_limits<double>::quiet_NaN();
                    estimate.lower = nan;
                    estimate.upper = nan;
                    return estimate;
                }
                std::sort(sorted.begin(), sorted.end());
                estimate.lower = _percentile(sorted, 0.025);
                estimate.upper = _percentile(sorted, 0.975);
                return estimate;
            }

            UncertaintyResult _run(const detail::Setup& setup, const core::BasicModel<double>& model,
                                   const Options& options, const Eigen::MatrixXd& z){
                const int n_params = static_cast<int>(setup.parameters.size());
                if(z.cols() != n_params){
                    throw std::invalid_argument("The samples must have one column for each parameter: "
                                                + std::to_string(n_params) + ", not " + std::to_string(z.cols()));
                }
                if(z.rows() < 2){
                    throw std::invalid_argument("Monte Carlo needs at least 2 samples");
                }
                if(!z.allFinite()){
                    throw std::invalid_argument("The normal samples must be finite");
                }
                const int n_samples = static_cast<int>(z.rows());
                const solver::solver_func<double> cram = &core::cram48::solve<double>;
                const Eigen::SparseMatrix<double> no_reactions;

                // the nominal results, and the nuclides of the results in each step
                const auto nominal = solver::compute_steps<double>(model, setup.decay_mat,
                                                                   setup.has_reactions ? setup.reaction_mat : no_reactions,
                                                                   setup.spectrum_total, cram);
                std::vector<std::vector<std::string>> names(nominal.size());
                std::vector<Eigen::MatrixXd> values(nominal.size());
                for(std::size_t k = 0; k < nominal.size(); ++k){
                    for(const auto& [name, atoms]: nominal[k].nuclides){
                        // as core::filter_nuclides (the nominal inventory only has values above zero)
                        if(atoms >= options.threshold){
                            names[k].push_back(name);
                        }
                    }
                    values[k] = Eigen::MatrixXd::Zero(N_TOTALS + names[k].size(), n_samples);
                }
                std::vector<Eigen::MatrixXd> nominal_values(nominal.size());
                for(std::size_t k = 0; k < nominal.size(); ++k){
                    nominal_values[k] = Eigen::MatrixXd::Zero(values[k].rows(), 1);
                }
                _fill(nominal, setup.energy_data, names, 0, nominal_values);

                std::vector<std::string> warnings = setup.warnings;
                const std::vector<LogBlock> blocks = _log_blocks(setup, warnings);
                const int threads = detail::number_of_threads(options.threads);
                detail::parallel_for(n_samples, threads, 1, [&](int first, int last){
                    for(int sample = first; sample < last; ++sample){
                        const Eigen::VectorXd f = _factors(blocks, z.row(sample).transpose(), n_params);
                        const SampledData sampled = _sample_data(setup, f);
                        const auto results = solver::compute_steps<double>(model, sampled.decay_mat,
                                                                           setup.has_reactions ? sampled.reaction_mat : no_reactions,
                                                                           setup.spectrum_total, cram);
                        // each sample writes its own column
                        _fill(results, sampled.energy_data, names, sample, values);
                    }
                });

                UncertaintyResult result;
                result.method = "monte_carlo";
                result.samples = n_samples;
                result.parameters = detail::parameter_infos(setup);
                result.warnings = std::move(warnings);
                for(std::size_t k = 0; k < nominal.size(); ++k){
                    const Eigen::MatrixXd& v = values[k];
                    const Eigen::MatrixXd& nom = nominal_values[k];
                    StepUncertainty step;
                    step.activity = _estimate(nom(0, 0), v.row(0));
                    step.heat = _estimate(nom(1, 0), v.row(1));
                    step.heat_light_particle = _estimate(nom(2, 0), v.row(2));
                    step.heat_electromagnetic = _estimate(nom(3, 0), v.row(3));
                    step.heat_heavy_particle = _estimate(nom(4, 0), v.row(4));
                    for(std::size_t q = 0; q < names[k].size(); ++q){
                        step.nuclides[names[k][q]] = _estimate(nom(N_TOTALS + q, 0), v.row(N_TOTALS + q));
                    }
                    result.steps.push_back(std::move(step));
                }
                return result;
            }
        }

        unsigned long long random_seed(){
            std::random_device device;
            return (static_cast<unsigned long long>(device()) << 32) ^ static_cast<unsigned long long>(device());
        }

        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            const unsigned long long seed = options.seed.has_value() ? options.seed.value() : random_seed();
            UncertaintyResult result = _run(setup, model, options,
                                            _normal_samples(options, static_cast<int>(setup.parameters.size()), seed));
            result.seed = seed;
            return result;
        }

        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options,
                                                const NormalSampler& sampler){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            if(options.samples < 2){
                throw std::invalid_argument("Monte Carlo needs at least 2 samples");
            }
            const Eigen::MatrixXd z = sampler(options.samples, static_cast<int>(setup.parameters.size()));
            if(z.rows() != options.samples){
                throw std::invalid_argument("The sampler must give " + std::to_string(options.samples) + " samples, not "
                                            + std::to_string(z.rows()));
            }
            UncertaintyResult result = _run(setup, model, options, z);
            // the seed of the sampler, if it has one
            result.seed = options.seed;
            return result;
        }

        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options,
                                                const Eigen::MatrixXd& normal_samples){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            return _run(setup, model, options, normal_samples);
        }

    }
}
