#ifndef NIS_UNCERTAINTY_HPP
#define NIS_UNCERTAINTY_HPP

#include <cmath>
#include <functional>
#include <istream>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include <Eigen/Core>

#include "nis/model.hpp"
#include "nis/data/decay.hpp"
#include "nis/data/fission_yields.hpp"
#include "nis/data/reaction.hpp"

// Uncertainty propagation: the uncertainties of the nuclear data (and of the flux) give the uncertainties of the
// inventory, the activity and the decay heat of each step.
//
// The uncertain parameters are relative changes (eps) of the data: the value is nominal*(1 + eps).
//  - half-lives, branching ratios and average decay energies (ENDF MF=8 MT=457: the uncertainties in the file)
//  - independent fission yields (MF=8 MT=454, neutron induced and spontaneous)
//  - reaction rates: the cross sections collapsed with the spectrum, with the covariances of ReactionCovarianceData
//  - the flux of the irradiation steps (one value for all the steps)
// The branching ratios of a nuclide keep their sum, and so do the yields of each fission yield set.
//
// Two methods:
//  - propagate_linear: first order (the sandwich rule) with exact derivatives of the CRAM solution. The derivatives
//    use the LU factorisations of the nominal solve again: no new factorisation, only 24 back-substitutions for each
//    parameter in each step. It also gives the budget: how much of the variance comes from each parameter (or group of correlated ones).
//  - propagate_monte_carlo: correlated lognormal sampling (the mean of each parameter is the nominal value,
//    and the values stay positive), with Latin hypercube or random samples, or samples you give (i.e. Sobol).
//    It is correct also for large uncertainties, and gives the mean, the percentiles and the error of the
//    standard deviation from the number of samples.

namespace nis {
    namespace uncertainty {

        // A reaction, for its uncertainty. product_zai is 0 for a whole reaction (all the residual states together,
        // MF=3), for MT=4 (n,n') the ZAI of the isomer of the target, and for MT=5 (n,anything) the ZAI of the product
        // (as in data::CrossSection: product_za*10 + final_state).
        struct ReactionKey {
            int parent_zai = 0;
            int mt_number = 0;
            int product_zai = 0;

            bool operator<(const ReactionKey& other) const {
                return std::tie(parent_zai, mt_number, product_zai)
                       < std::tie(other.parent_zai, other.mt_number, other.product_zai);
            }
            bool operator==(const ReactionKey& other) const {
                return (parent_zai == other.parent_zai) && (mt_number == other.mt_number)
                       && (product_zai == other.product_zai);
            }
        };

        // The relative covariance of the cross sections of 2 reactions in energy groups, for example from ENDF MF=33
        // (or MF=40) processed with ERRORR. relative_covariance(g, h) is the covariance of the cross section of `first`
        // in group g and of `second` in group h, divided by the 2 cross sections.
        // energies are the group bounds in eV, in order (one more than the groups). No energies is one group for all
        // energies: a 1x1 matrix with the square of the relative standard deviation.
        // The covariance of a reaction with itself has first == second. For 2 different reactions, give the pair
        // one time only. NIS collapses each with the spectrum and the cross section (the sandwich rule), so the
        // groups can be coarser than the groups of the cross sections.
        struct ReactionCovariance {
            ReactionKey first;
            ReactionKey second;
            std::vector<double> energies;
            Eigen::MatrixXd relative_covariance;
        };

        using ReactionCovarianceData = std::vector<ReactionCovariance>;

        // a reaction with one relative standard deviation for all energies, i.e. 0.1 for 10 %
        ReactionCovariance relative_uncertainty(const ReactionKey& key, double relative_std);

        // the nuclear data of a problem. Only decay is required: no reactions is decay only.
        // The data is not copied, so it must stay there until the function returns.
        struct NuclearData {
            const data::DecayData* decay = nullptr;
            // the reactions need the spectrum of the model
            const data::ReactionData* reactions = nullptr;
            const data::FissionYieldData* fission_yields = nullptr;
            const data::FissionYieldData* sf_yields = nullptr;
            const ReactionCovarianceData* reaction_covariances = nullptr;
        };

        struct Options {
            // which uncertainties to use
            bool half_lives = true;
            bool branching_ratios = true;
            bool decay_energies = true;
            bool fission_yields = true;
            bool reactions = true;
            // relative standard deviation of the flux of all the irradiation steps (fully correlated), i.e. 0.05
            double flux_uncertainty = 0.0;
            // relative standard deviation of each reaction that has no covariance data, 0 is no uncertainty
            double default_reaction_uncertainty = 0.0;

            // the results have the nuclides with more atoms than this (with the nominal data), in each step
            double threshold = 0.0;
            // the number of items in each budget (linear only)
            int budget_size = 10;
            // the budget of these nuclides too, not only of the activity and the decay heat (linear only)
            std::vector<std::string> budget_nuclides;
            // linear only: "forward" (the default) gives the uncertainty of each nuclide, and of the totals. "adjoint"
            // gives the uncertainty of the totals (the activity, the decay heat) and of the budget nuclides only: the
            // other nuclides have the values, and std is not a number. The adjoint is quicker for many parameters and
            // not many steps; it keeps the LU factors of all the steps.
            std::string derivatives = "forward";

            // Monte Carlo
            int samples = 500;
            // the seed of the random numbers. Empty (the default): a random seed (random_seed), so each run has
            // other samples. The seed that is used is UncertaintyResult::seed: give it here to repeat a run.
            std::optional<unsigned long long> seed;
            // "lhs" (Latin hypercube) or "random" ("sobol" is only in Python: see the NormalSampler overload)
            std::string sampling = "lhs";
            // 0 uses all the cores. More threads than cores are not used.
            int threads = 0;
        };

        // One uncertain parameter, the relative change of one value of the data
        struct ParameterInfo {
            // i.e. "Co60 half-life", "Co59 (n,g)", "U235 fission yield Cs137 (E=0.0253 eV)"
            std::string name;
            // half_life, branching_ratio, decay_energy, reaction, fission_yield, sf_yield or flux
            std::string kind;
            // the nuclide (the parent of a reaction or a fission), 0 for the flux
            int zai = 0;
            // the relative standard deviation
            double relative_uncertainty = 0.0;
            // parameters in the same block are correlated, the blocks are independent
            int block = 0;
        };

        // the uncertainty of one result
        struct Estimate {
            // with the nominal data
            double value = 0.0;
            // the standard deviation
            double std = 0.0;
            // Monte Carlo: the mean of the samples (linear: the nominal value)
            double mean = 0.0;
            // Monte Carlo: the 2.5 and 97.5 percentiles of the samples (a 95 % interval), linear: not a number
            double lower = std::numeric_limits<double>::quiet_NaN();
            double upper = std::numeric_limits<double>::quiet_NaN();
            // Monte Carlo: the standard error of std, from the number of samples and the kurtosis of the samples,
            // for independent samples (random). Latin hypercube samples usually give a smaller error, so for them it is
            // an upper limit; for Sobol samples it does not apply. Linear: 0
            double std_error = 0.0;

            double relative_std() const {
                return value != 0.0 ? std/std::abs(value) : 0.0;
            }
        };

        // the part of the variance of a result that comes from one parameter, or one block of correlated parameters
        struct Contribution {
            std::string name;
            double variance = 0.0;
            // variance / total variance
            double fraction = 0.0;
        };

        struct StepUncertainty {
            // atoms, by nuclide name
            std::map<std::string, Estimate> nuclides;
            // Bq
            Estimate activity;
            // W
            Estimate heat;
            Estimate heat_light_particle;
            Estimate heat_electromagnetic;
            Estimate heat_heavy_particle;
            // linear only, the largest first
            std::vector<Contribution> activity_budget;
            std::vector<Contribution> heat_budget;
            std::map<std::string, std::vector<Contribution>> nuclide_budgets;
        };

        struct UncertaintyResult {
            // "linear" or "monte-carlo" (as the method of the input)
            std::string method;
            int samples = 0;
            // Monte Carlo: the seed of the samples (Options::seed, or the random seed); empty for samples that are
            // given (normal_samples), and for the linear method
            std::optional<unsigned long long> seed;
            std::vector<ParameterInfo> parameters;
            // one for each step of the model
            std::vector<StepUncertainty> steps;
            // data that was given but is not used, i.e. the uncertainty of a reaction that is not in the reaction data
            std::vector<std::string> warnings;
        };

        // the uncertain parameters of the problem: only the data of the nuclides that atoms can get to
        std::vector<ParameterInfo> uncertain_parameters(const core::BasicModel<double>& model,
                                                        const NuclearData& nuclear_data,
                                                        const Options& options);

        // first order, with exact derivatives of the CRAM48 solution
        UncertaintyResult propagate_linear(const core::BasicModel<double>& model,
                                           const NuclearData& nuclear_data,
                                           const Options& options);

        // Monte Carlo, with options.samples samples (options.sampling)
        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options);

        // Gives standard normal samples: one row for each sample, one column for each parameter
        using NormalSampler = std::function<Eigen::MatrixXd(int samples, int parameters)>;

        // Monte Carlo with the samples of the sampler, i.e. a scrambled Sobol sequence. It is called one time, with
        // options.samples and the number of parameters (the parameters of uncertain_parameters, in that order).
        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options,
                                                const NormalSampler& sampler);

        // Monte Carlo with the samples given: one row for each sample, one column for each parameter of
        // uncertain_parameters
        UncertaintyResult propagate_monte_carlo(const core::BasicModel<double>& model,
                                                const NuclearData& nuclear_data,
                                                const Options& options,
                                                const Eigen::MatrixXd& normal_samples);

        // a random seed for Monte Carlo (from std::random_device)
        unsigned long long random_seed();

        // the inverse of the standard normal cumulative distribution, for 0 < p < 1
        double normal_quantile(double p);

        // the readable name of a reaction, i.e. "Co59 (n,g)", "Fe56 (n,x) Mn54"
        std::string reaction_name(const ReactionKey& key);

        // Reads reaction uncertainties in CSV: target,mt,relative_uncertainty[,product], one reaction on each line,
        // i.e. "Co59,102,0.05" or "Fe56,5,0.2,Mn54". The product is only for MT=4 (the isomer of the target) and
        // MT=5 (the product), and they need it. Empty lines and lines that start with # are not used, and a first
        // line that starts with "target" is a header. A line that is not correct, or a reaction that is given
        // 2 times, throws std::invalid_argument with the line number. `source` is the name for the messages.
        ReactionCovarianceData read_reaction_uncertainties(std::istream& input, const std::string& source = "input");
        ReactionCovarianceData read_reaction_uncertainties_from_file(const std::string& filename);
        // the same checks for the "reaction <target> <mt> <relative_uncertainty> [product]" lines of the input deck
        ReactionCovarianceData reaction_uncertainties(const std::vector<core::ReactionUncertaintyLine>& lines);

    }
}

#endif // NIS_UNCERTAINTY_HPP
