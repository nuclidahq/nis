#ifndef NIS_UNCERTAINTY_SETUP_HPP
#define NIS_UNCERTAINTY_SETUP_HPP

#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/decayheat.hpp"
#include "nis/model.hpp"
#include "nis/uncertainty/uncertainty.hpp"

// The parts that the linear and the Monte Carlo methods share: the nominal matrices, the parameters
// and how each one changes the matrices. Not part of the public API.

namespace nis {
    namespace uncertainty {
        namespace detail {

            using Triplets = std::vector<Eigen::Triplet<double>>;

            // The derivative of the matrices (parent, daughter) and of the decay energy data for one parameter,
            // for a relative change eps of the parameter (d/d eps at eps = 0).
            struct Effect {
                // d(decay matrix)/d eps
                Triplets decay;
                // d(reaction matrix)/d eps, the reaction matrix of the spectrum as it is given (it is scaled by the
                // flux of each step)
                Triplets reaction;
                // and shared_coefficient times a shared matrix (SharedMatrix), -1 for none
                int shared = -1;
                double shared_coefficient = 0.0;
                // the change of the decay energy data at one nuclide index, -1 for none
                int index = -1;
                double decay_constant = 0.0;
                double light_particle = 0.0;
                double electromagnetic = 0.0;
                double heavy_particle = 0.0;
            };

            // a matrix that many parameters use, i.e. the production of all the fission products of one yield set
            struct SharedMatrix {
                // a part of the reaction matrix (else of the decay matrix)
                bool reaction = false;
                Triplets entries;
            };

            struct Parameter {
                ParameterInfo info;
                Effect effect;
                // what it changes, for Monte Carlo
                // branching_ratio: the index of the mode
                int mode = -1;
                // decay_energy: 0 light particle, 1 electromagnetic, 2 heavy particle
                int component = -1;
                // reaction
                ReactionKey key;
                // fission_yield, sf_yield: the index of the yield set and the product
                int energy_set = -1;
                int product = 0;
            };

            struct Block {
                std::string name;
                // the indices of the parameters
                std::vector<int> parameters;
                // their relative covariance
                Eigen::MatrixXd relative_covariance;
            };

            struct Setup {
                std::vector<Parameter> parameters;
                std::vector<Block> blocks;
                std::vector<SharedMatrix> shared;

                // the nominal data
                Eigen::SparseMatrix<double> decay_mat;
                Eigen::SparseMatrix<double> reaction_mat;
                core::DecayEnergyData<double> energy_data;
                bool has_reactions = false;
                double spectrum_total = 0.0;

                // the nuclide indices that atoms can get to in the steps, in order
                std::vector<int> relevant;

                // Monte Carlo: the part of the reaction matrix of each reaction that changes, and its data
                std::map<ReactionKey, Eigen::SparseMatrix<double>> reaction_parts;
                std::map<ReactionKey, data::ReactionData> reaction_part_data;
                // the fission reactions to make again with the sampled fission yields
                std::set<ReactionKey> fission_keys;
            };

            Setup make_setup(const core::BasicModel<double>& model, const NuclearData& nuclear_data,
                             const Options& options);

            std::vector<ParameterInfo> parameter_infos(const Setup& setup);

            // The data with each parameter changed by its factor (nominal*factor), the branching ratios and the
            // yield sets normalised to their nominal sums
            struct SampledData {
                Eigen::SparseMatrix<double> decay_mat;
                Eigen::SparseMatrix<double> reaction_mat;
                core::DecayEnergyData<double> energy_data;
            };

            SampledData sample_data(const Setup& setup, const core::BasicModel<double>& model,
                                    const NuclearData& nuclear_data, const Eigen::VectorXd& factors);

            // C = L L^T, from the eigenvalues (negative ones are rounding, they are made 0)
            Eigen::MatrixXd covariance_factor(const Eigen::MatrixXd& covariance);

            // the total of the spectrum of the model, 0 if it has none
            double spectrum_total(const core::BasicModel<double>& model);

            // 0 is all the cores
            int number_of_threads(int requested);
        }
    }
}

#endif // NIS_UNCERTAINTY_SETUP_HPP
