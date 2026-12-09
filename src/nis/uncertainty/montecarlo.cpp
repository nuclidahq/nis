#include <algorithm>
#include <cmath>
#include <exception>
#include <mutex>
#include <numeric>
#include <random>
#include <stdexcept>
#include <thread>

#include "nis/cram.hpp"
#include "nis/decayheat.hpp"
#include "nis/solver.hpp"
#include "nis/io/helpers.hpp"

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

            // a uniform number in (0, 1) from 53 random bits, the same on all platforms
            double _uniform(std::mt19937_64& rng){
                return (static_cast<double>(rng() >> 11) + 0.5)*(1.0/9007199254740992.0);
            }

            Eigen::MatrixXd _normal_samples(const Options& options, int n_params){
                const int n = options.samples;
                if(n < 2){
                    throw std::invalid_argument("Monte Carlo needs at least 2 samples");
                }
                std::mt19937_64 rng(options.seed);
                Eigen::MatrixXd z(n, n_params);
                if(options.sampling == "random"){
                    for(int j = 0; j < n_params; ++j){
                        for(int i = 0; i < n; ++i){
                            z(i, j) = normal_quantile(_uniform(rng));
                        }
                    }
                    return z;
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

            std::vector<LogBlock> _log_blocks(const detail::Setup& setup){
                std::vector<LogBlock> blocks;
                for(const auto& block: setup.blocks){
                    const Eigen::MatrixXd s = block.relative_covariance.unaryExpr([](double c){
                        return std::log1p(std::max(c, -0.999999));
                    });
                    blocks.push_back({block.parameters, detail::covariance_factor(s), 0.5*s.diagonal()});
                }
                return blocks;
            }

            Eigen::VectorXd _factors(const std::vector<LogBlock>& blocks, const Eigen::VectorXd& z, int n_params){
                Eigen::VectorXd f = Eigen::VectorXd::Ones(n_params);
                for(const auto& block: blocks){
                    const int k = static_cast<int>(block.parameters.size());
                    Eigen::VectorXd zb(k);
                    for(int i = 0; i < k; ++i){
                        zb(i) = z(block.parameters[i]);
                    }
                    const Eigen::VectorXd u = block.factor*zb - block.half_variance;
                    for(int i = 0; i < k; ++i){
                        f(block.parameters[i]) = std::exp(u(i));
                    }
                }
                return f;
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

            double _percentile(std::vector<double> sorted, double p){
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
                std::sort(sorted.begin(), sorted.end());
                estimate.lower = _percentile(sorted, 0.025);
                estimate.upper = _percentile(sorted, 0.975);
                return estimate;
            }

            UncertaintyResult _run(const detail::Setup& setup, const core::BasicModel<double>& model,
                                   const NuclearData& nuclear_data, const Options& options, const Eigen::MatrixXd& z){
                const int n_params = static_cast<int>(setup.parameters.size());
                if(z.cols() != n_params){
                    throw std::invalid_argument("The samples must have one column for each parameter: "
                                                + std::to_string(n_params) + ", not " + std::to_string(z.cols()));
                }
                if(z.rows() < 2){
                    throw std::invalid_argument("Monte Carlo needs at least 2 samples");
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
                        if(atoms > options.threshold){
                            names[k].push_back(name);
                        }
                    }
                    values[k] = Eigen::MatrixXd::Zero(N_TOTALS + names[k].size(), n_samples);
                }
                std::vector<Eigen::MatrixXd> nominal_matrix(nominal.size());
                {
                    std::vector<Eigen::MatrixXd> one(nominal.size());
                    for(std::size_t k = 0; k < nominal.size(); ++k){
                        one[k] = Eigen::MatrixXd::Zero(values[k].rows(), 1);
                    }
                    _fill(nominal, setup.energy_data, names, 0, one);
                    nominal_matrix = std::move(one);
                }

                const std::vector<LogBlock> blocks = _log_blocks(setup);
                std::mutex mutex;
                int next = 0;
                std::exception_ptr error;
                const auto worker = [&](){
                    while(true){
                        int sample;
                        {
                            std::lock_guard<std::mutex> lock(mutex);
                            if((next >= n_samples) || error){
                                return;
                            }
                            sample = next++;
                        }
                        try{
                            const Eigen::VectorXd f = _factors(blocks, z.row(sample).transpose(), n_params);
                            const detail::SampledData sampled = detail::sample_data(setup, model, nuclear_data, f);
                            const auto results = solver::compute_steps<double>(model, sampled.decay_mat,
                                                                               setup.has_reactions ? sampled.reaction_mat : no_reactions,
                                                                               setup.spectrum_total, cram);
                            // each sample writes its own column
                            _fill(results, sampled.energy_data, names, sample, values);
                        }
                        catch(...){
                            std::lock_guard<std::mutex> lock(mutex);
                            if(!error){
                                error = std::current_exception();
                            }
                        }
                    }
                };
                const int threads = std::min(detail::number_of_threads(options.threads), n_samples);
                if(threads <= 1){
                    worker();
                }
                else{
                    std::vector<std::thread> pool;
                    for(int t = 0; t < threads; ++t){
                        pool.emplace_back(worker);
                    }
                    for(auto& thread: pool){
                        thread.join();
                    }
                }
                if(error){
                    std::rethrow_exception(error);
                }

                UncertaintyResult result;
                result.method = "monte_carlo";
                result.samples = n_samples;
                result.parameters = detail::parameter_infos(setup);
                for(std::size_t k = 0; k < nominal.size(); ++k){
                    const Eigen::MatrixXd& v = values[k];
                    const Eigen::MatrixXd& nom = nominal_matrix[k];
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

        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            return _run(setup, model, nuclear_data, options,
                        _normal_samples(options, static_cast<int>(setup.parameters.size())));
        }

        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options,
                                                const Eigen::MatrixXd& normal_samples){
            const detail::Setup setup = detail::make_setup(model, nuclear_data, options);
            return _run(setup, model, nuclear_data, options, normal_samples);
        }

    }
}
