#ifndef NIS_UNCERTAINTY_SETUP_HPP
#define NIS_UNCERTAINTY_SETUP_HPP

#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>

#include "nis/decayheat.hpp"
#include "nis/model.hpp"
#include "nis/uncertainty/uncertainty.hpp"

// The parts that the linear and the Monte Carlo methods share: the nominal matrices, the parameters, and the data
// that tells how each parameter changes the matrices. Not part of the public API.
//
// Each parameter is a relative change eps of one value of the data: value*(1 + eps). The linear method uses the
// derivative of the matrices at eps = 0 (Effect). The Monte Carlo method uses the exact change for a factor f = 1 + eps
// (montecarlo.cpp), which it makes from the same data: the decay rows, the yield sets and the Effect of the reactions.

namespace nis {
    namespace uncertainty {
        namespace detail {

            using Triplets = std::vector<Eigen::Triplet<double>>;

            enum class Kind { half_life, branching_ratio, decay_energy, fission_yield, sf_yield, reaction, flux };

            // the name of ParameterInfo::kind
            std::string kind_name(Kind kind);

            enum class Energy { light_particle = 0, electromagnetic = 1, heavy_particle = 2 };

            // The derivative of the matrices (parent, daughter) and of the decay energy data for one parameter,
            // for a relative change eps of the parameter (d/d eps at eps = 0).
            struct Effect {
                // d(decay matrix)/d eps
                Triplets decay;
                // d(reaction matrix)/d eps, the reaction matrix of the spectrum as it is given (it is scaled by the
                // flux of each step)
                Triplets reaction;
                // and yield_coefficient times the production of a yield set (YieldSet), -1 for none
                int yield_set = -1;
                double yield_coefficient = 0.0;
                // the change of the decay energy data at one nuclide index, -1 for none
                int index = -1;
                double decay_constant = 0.0;
                double light_particle = 0.0;
                double electromagnetic = 0.0;
                double heavy_particle = 0.0;
            };

            // The row of the decay matrix of a nuclide with an uncertain half-life, branching ratio or spontaneous
            // fission yield: loss + sum over the modes. The modes are at their nominal branching ratios.
            struct DecayRow {
                int index = -1;
                double decay_constant = 0.0;
                // the diagonal, -lambda
                Triplets loss;
                // the production of each mode
                std::vector<Triplets> modes;
                std::vector<double> branching_ratios;
                // 1 for the spontaneous fission modes
                std::vector<char> spontaneous_fission;
                double branching_sum = 0.0;
                double sf_ratio = 0.0;
            };

            // The yields of one set (of the fission of a nuclide at one energy, or of its spontaneous fission) that
            // has uncertain yields. Each yield y_p is y_p*(1 + eps_p), then all are normalised to the nominal sum.
            struct YieldSet {
                // fission (a part of the reaction matrix), else spontaneous fission (of the decay matrix)
                bool reaction = false;
                // the nominal production of all the products of the set: rate*y_p at (parent, product)
                Triplets production;
                // fission: the parameter of the fission reaction (it scales the set too), -1 for none
                int reaction_parameter = -1;
                // spontaneous fission: the DecayRow of the nuclide
                int row = -1;
            };

            struct Parameter {
                ParameterInfo info;
                Kind kind = Kind::half_life;
                // the derivative, for the linear method
                Effect effect;
                // half_life, branching_ratio: the DecayRow
                int row = -1;
                // branching_ratio: the index of the mode in the row
                int mode = -1;
                // decay_energy: the energy it changes (at effect.index)
                Energy energy = Energy::light_particle;
                // reaction: the reaction
                ReactionKey key;
            };

            struct Block {
                std::string name;
                // the indices of the parameters
                std::vector<int> parameters;
                // their relative covariance, and a factor L of it (C = L L^T)
                Eigen::MatrixXd relative_covariance;
                Eigen::MatrixXd factor;
            };

            struct Setup {
                std::vector<Parameter> parameters;
                std::vector<Block> blocks;
                std::vector<DecayRow> rows;
                std::vector<YieldSet> yield_sets;

                // the nominal data
                Eigen::SparseMatrix<double> decay_mat;
                Eigen::SparseMatrix<double> reaction_mat;
                core::DecayEnergyData<double> energy_data;
                bool has_reactions = false;
                double spectrum_total = 0.0;

                // the nuclide indices that atoms can get to in the steps, in order
                std::vector<int> relevant;

                // data that was given but is not used, i.e. the uncertainty of a reaction that is not in the data
                std::vector<std::string> warnings;
            };

            // throws std::invalid_argument for covariance data that is not valid
            Setup make_setup(const core::BasicModel<double>& model, const NuclearData& nuclear_data,
                             const Options& options);

            std::vector<ParameterInfo> parameter_infos(const Setup& setup);

            // A factor L of a covariance matrix, C = L L^T, from its eigenvalues. A negative eigenvalue from rounding
            // (above -1e-6 of the largest) is made 0. A more negative one means the matrix is not a covariance
            // matrix: that throws std::invalid_argument with the name.
            Eigen::MatrixXd covariance_factor(const Eigen::MatrixXd& covariance, const std::string& name);

            // The same factor of the nearest positive semi-definite matrix: all the negative eigenvalues are made 0.
            // If an eigenvalue is more negative than the rounding limit, a warning with the name is added.
            Eigen::MatrixXd nearest_covariance_factor(const Eigen::MatrixXd& covariance, const std::string& name,
                                                      std::vector<std::string>& warnings);
        }
    }
}

#endif // NIS_UNCERTAINTY_SETUP_HPP
