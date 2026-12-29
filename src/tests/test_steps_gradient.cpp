// Fast unit tests of the parts of the solver and of the adjoint of the steps: the size checks, the helpers of
// nis/solver.hpp, nis/cram_adjoint.hpp and nis/steps_gradient.hpp (detail::), on matrices of 3 nuclides.
// test_cram_adjoint.cpp and test_gradient.cpp test the full gradient against finite differences.

#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/cram_adjoint.hpp"
#include "nis/decayheat.hpp"
#include "nis/gradient.hpp"
#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/steps_gradient.hpp"
#include "nis/zai.hpp"

using namespace nis;

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::Equals;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

    using Triplets = std::vector<Eigen::Triplet<double>>;
    using Matrix = Eigen::SparseMatrix<double>;
    using Vector = Eigen::VectorX<double>;

    Matrix make_matrix(Eigen::Index size, const Triplets& triplets){
        Matrix mat(size, size);
        mat.setFromTriplets(triplets.begin(), triplets.end());
        mat.makeCompressed();
        return mat;
    }

    // 0 -> 1 -> 2 (stable)
    Matrix chain_decay(){
        return make_matrix(3, {{0, 0, -1e-3}, {0, 1, 1e-3}, {1, 1, -2e-4}, {1, 2, 2e-4}});
    }

    // 2 -> 0, a reaction of the stable end of the chain
    Matrix chain_reaction(){
        return make_matrix(3, {{2, 2, -1e-4}, {2, 0, 1e-4}});
    }

    Vector vec(std::initializer_list<double> values){
        Vector v(static_cast<Eigen::Index>(values.size()));
        Eigen::Index i = 0;
        for(const double x: values){
            v(i++) = x;
        }
        return v;
    }

    int index(const std::string& name){
        return data::ZAI_MAP.at(zai::get_from_name(name));
    }

    Matrix full_matrix(const Triplets& triplets){
        return make_matrix(data::ZAI_SIZE, triplets);
    }

    const solver::solver_func<double> cram = &core::cram48::solve<double>;

    const auto identity_clean = [](const Vector& n){ return n; };
    const auto identity_clean_adjoint = [](Vector nbar){ return nbar; };
}

TEST_CASE( "reachable_indices: the matrix must be square, with the size of the inventory", "[solver]" ) {
    const Vector n0 = vec({1.0, 0.0, 0.0});
    REQUIRE_THROWS_WITH( solver::reachable_indices<double>(Matrix(3, 2), n0),
                         Equals("The matrix must be square, with the same size as the inventory.\n") );
    REQUIRE_THROWS_AS( solver::reachable_indices<double>(Matrix(2, 2), n0), std::invalid_argument );
}

TEST_CASE( "spectrum_total_of: the given value, else the total of the spectrum, else 0", "[solver]" ) {
    core::BasicModel<double> model;
    REQUIRE( solver::spectrum_total_of(model) == 0.0 );
    REQUIRE( solver::spectrum_total_of(model, std::optional<double>(7.0)) == 7.0 );
    model.spectrum = std::make_shared<core::Spectrum<double>>(std::vector<double>{1.0, 2.0, 3.0}, std::vector<double>{2.0, 3.0});
    REQUIRE( solver::spectrum_total_of(model) == 5.0 );
    REQUIRE( solver::spectrum_total_of(model, std::optional<double>(0.5)) == 0.5 );
}

TEST_CASE( "compute_steps: the message of a failed step with a flux", "[solver]" ) {
    core::BasicModel<double> model;
    model.nuclides = {{"Co60", 1.0}};
    model.steps = {{10.0, 2e14}};
    model.dt = 10.0;
    const Matrix decay = full_matrix({{index("Co60"), index("Co60"), -1e-9}, {index("Co60"), index("Ni60"), 1e-9}});
    const solver::solver_func<double> throwing = [](const Matrix&, const Vector&, double) -> Vector {
        throw std::runtime_error("no solve");
    };
    std::string message;
    const solver::failure_callback<double> record = [&message](const solver::StepFailure<double>& failure){
        message = failure.message;
        return solver::FailureAction::Throw;
    };
    try{
        solver::compute_steps<double>(model, decay, decay, 1e10, throwing, record);
        FAIL( "no StepError" );
    }
    catch(const solver::StepError& ex){
        REQUIRE( ex.step() == 1 );
        REQUIRE_THAT( ex.what(), Equals(message) );
    }
    REQUIRE_THAT( message, Equals("Step 1 of 1 (dt 10 s, flux 2e+14 n/m^2/s): the solver failed: no solve") );
}

TEST_CASE( "StepError keeps the number of the step", "[solver]" ) {
    const solver::StepError error(3, "step 3 failed");
    REQUIRE( error.step() == 3 );
    REQUIRE_THAT( error.what(), Equals("step 3 failed") );
}

TEST_CASE( "cram48::solve: the matrix must be square, with the size of the inventory", "[cram]" ) {
    const Vector n0 = vec({1.0, 0.0, 0.0});
    REQUIRE_THROWS_WITH( core::cram48::solve<double>(Matrix(3, 2), n0, 1.0),
                         Equals("CRAM48: the matrix must be square, with the same size as the inventory.\n") );
    REQUIRE_THROWS_AS( core::cram48::solve<double>(chain_decay(), vec({1.0}), 1.0), std::invalid_argument );
}

TEST_CASE( "CRAM48 gradient: the pole factors need a square matrix that can be factorised", "[cram_adjoint]" ) {
    REQUIRE_THROWS_WITH( core::cram48::detail::PoleFactors(Matrix(2, 3), 1.0),
                         Equals("CRAM48 gradient: the matrix must be square.\n") );
    // nan in the matrix gives no pivot
    const Matrix with_nan = make_matrix(2, {{0, 0, std::numeric_limits<double>::quiet_NaN()}, {0, 1, 1.0}});
    REQUIRE_THROWS_WITH( core::cram48::detail::PoleFactors(with_nan, 1.0),
                         ContainsSubstring("CRAM48 gradient: the sparse LU decomposition failed") );
}

TEST_CASE( "CRAM48 StepAdjoint: nothing kept is 0 bytes, and solves again", "[cram_adjoint]" ) {
    const core::cram48::StepAdjoint::Kept nothing;
    REQUIRE( nothing.bytes() == 0 );

    const Matrix mat = chain_decay();
    const Vector n0 = vec({1e3, 2e2, 0.0});
    const Vector w = vec({0.5, 1.0, 2.0});
    const double dt = 600.0;

    core::cram48::StepAdjoint::Kept kept;
    const Vector nt = core::cram48::StepAdjoint::forward<double>(mat, n0, dt, kept);
    REQUIRE( kept.bytes() > 0 );
    const auto with_kept = core::cram48::StepAdjoint::gradient<double>(mat, n0, dt, w, std::move(kept));
    const auto solved_again = core::cram48::StepAdjoint::gradient<double>(mat, n0, dt, w, {});
    const auto direct = core::cram48::solve_with_gradient<double>(mat, n0, dt, w);
    for(Eigen::Index i = 0; i < 3; ++i){
        REQUIRE_THAT( nt(i), WithinRel(direct.nt(i), 1e-14) );
        REQUIRE_THAT( with_kept.d_n0(i), WithinRel(direct.d_n0(i), 1e-14) );
        REQUIRE_THAT( solved_again.d_n0(i), WithinRel(direct.d_n0(i), 1e-14) );
    }
    REQUIRE_THAT( with_kept.d_dt, WithinRel(direct.d_dt, 1e-14) );
    REQUIRE_THAT( solved_again.d_dt, WithinRel(direct.d_dt, 1e-14) );
    REQUIRE( Eigen::MatrixXd(with_kept.d_mat - direct.d_mat).norm() <= 1e-14*Eigen::MatrixXd(direct.d_mat).norm() );
}

TEST_CASE( "compute_activities: the inventory must have the size of the data", "[decayheat]" ) {
    const core::DecayEnergyData<double> data;
    REQUIRE_THROWS_WITH( core::compute_activities<double>(data, vec({1.0, 2.0})),
                         Equals("The inventory must have " + std::to_string(data::ZAI_SIZE) +
                                " items (see vector_from_inventory), it has 2.\n") );
    REQUIRE_THROWS_AS( core::compute_decay_heat<double>(data, vec({1.0})), std::invalid_argument );
}

TEST_CASE( "DecayHeat total and output", "[decayheat]" ) {
    core::DecayHeat<double> heat;
    heat.light_particle = 1.0;
    heat.electromagnetic = 2.0;
    heat.heavy_particle = 0.5;
    REQUIRE( heat.total() == 3.5 );
    std::ostringstream os;
    os << heat;
    REQUIRE( os.str() == "\ndecay_heat\n    total 3.5\n    light_particle 1\n    electromagnetic 2\n    heavy_particle 0.5\n" );
}

TEST_CASE( "StepMatrices: the matrix of each step, and the split of its gradient", "[steps_gradient]" ) {
    const Matrix decay = chain_decay();
    const Matrix reaction = chain_reaction();
    const std::vector<core::TimeStep<double>> steps = {{1.0, std::nullopt}, {1.0, 0.0}, {1.0, 2e14}};
    const double total = 1e10;

    SECTION( "with reactions" ){
        const solver::detail::StepMatrices<double> matrices(decay, reaction, steps, total);
        // scales 1, 0 and 2e14 1e-4 / 1e10 = 2
        for(const auto& [step, scale]: std::vector<std::pair<std::size_t, double>>{{0, 1.0}, {1, 0.0}, {2, 2.0}}){
            const Matrix expected = decay + reaction*scale;
            matrices.with_matrix(step, [&](const Matrix& mat){
                REQUIRE( Eigen::MatrixXd(mat - expected).norm() == 0.0 );
                // a cooling step keeps the entries of the reactions
                REQUIRE( mat.nonZeros() == 6 );
                return 0;
            });
        }
        Matrix d_decay = matrices.zero_decay_gradient();
        Matrix d_reaction = matrices.zero_reaction_gradient();
        REQUIRE( d_decay.nonZeros() == 4 );
        REQUIRE( d_reaction.nonZeros() == 2 );
        REQUIRE( d_decay.cwiseAbs().sum() == 0.0 );

        // a gradient of 1 on all the entries of a 3 x 3 matrix
        const Matrix d_mat = Eigen::MatrixXd::Ones(3, 3).sparseView();
        const double d_scale = matrices.add_gradient(2, d_mat, d_decay, d_reaction);
        // only the entries of each pattern; the reactions times the scale
        REQUIRE( d_decay.cwiseAbs().sum() == 4.0 );
        REQUIRE( d_reaction.coeff(2, 2) == 2.0 );
        REQUIRE( d_reaction.coeff(2, 0) == 2.0 );
        REQUIRE( d_reaction.coeff(0, 1) == 0.0 );
        // dJ/dscale is the sum of the reaction entries times their gradient
        REQUIRE_THAT( d_scale, WithinAbs(0.0, 1e-20) );
        const Matrix d_mat_2_0 = make_matrix(3, {{2, 0, 5.0}});
        REQUIRE_THAT( matrices.add_gradient(0, d_mat_2_0, d_decay, d_reaction), WithinRel(5e-4, 1e-15) );
        REQUIRE( d_reaction.coeff(2, 0) == 7.0 );
    }
    SECTION( "with no reactions" ){
        const Matrix none;
        const solver::detail::StepMatrices<double> matrices(decay, none, steps, total);
        // the decay matrix itself, not a copy
        const bool same = matrices.with_matrix(2, [&](const Matrix& mat){ return &mat == &decay; });
        REQUIRE( same );
        Matrix d_decay = matrices.zero_decay_gradient();
        Matrix d_reaction = matrices.zero_reaction_gradient();
        REQUIRE( d_reaction.size() == 0 );
        const Matrix d_mat = Eigen::MatrixXd::Ones(3, 3).sparseView();
        REQUIRE( matrices.add_gradient(2, d_mat, d_decay, d_reaction) == 0.0 );
        REQUIRE( d_decay.cwiseAbs().sum() == 4.0 );
    }
}

TEST_CASE( "flux_gradient is dJ/dscale times 1e-4 over the spectrum total", "[steps_gradient]" ) {
    REQUIRE_THAT( solver::detail::flux_gradient<double>({1.0, 2e14}, 3.0, 1e10), WithinRel(3e-14, 1e-15) );
    // a cooling step has a gradient too
    REQUIRE_THAT( solver::detail::flux_gradient<double>({1.0, 0.0}, 3.0, 1e10), WithinRel(3e-14, 1e-15) );
    // the spectrum as it is given, or no spectrum total: 0
    REQUIRE( solver::detail::flux_gradient<double>({1.0, std::nullopt}, 3.0, 1e10) == 0.0 );
    REQUIRE( solver::detail::flux_gradient<double>({1.0, 2e14}, 3.0, 0.0) == 0.0 );
}

TEST_CASE( "clean_adjoint sets the sink to 0", "[steps_gradient]" ) {
    Vector full = Vector::Ones(data::ZAI_SIZE);
    const Vector cleaned = solver::detail::clean_adjoint<double>(full);
    REQUIRE( cleaned(data::SINK_INDEX) == 0.0 );
    REQUIRE( cleaned.sum() == data::ZAI_SIZE - 1 );
    // a part of the nuclides has no sink
    REQUIRE( solver::detail::clean_adjoint<double>(vec({1.0, 2.0})) == vec({1.0, 2.0}) );
}

TEST_CASE( "detail::steps_gradient: one step is solve_with_gradient", "[steps_gradient]" ) {
    const Matrix decay = chain_decay();
    const Matrix none;
    const std::vector<core::TimeStep<double>> steps = {{600.0, std::nullopt}};
    const solver::detail::StepMatrices<double> matrices(decay, none, steps, 0.0);
    const Vector n0 = vec({1e3, 0.0, 0.0});
    const Vector w = vec({0.0, 1.0, 0.5});
    const auto g = solver::detail::steps_gradient<double>(steps, matrices, 0.0, n0, w, identity_clean,
                                                          identity_clean_adjoint);
    const auto direct = core::cram48::solve_with_gradient<double>(decay, n0, 600.0, w);
    REQUIRE_THAT( g.value, WithinRel(direct.value, 1e-14) );
    REQUIRE( g.nt.size() == 1 );
    REQUIRE_THAT( g.d_dt[0], WithinRel(direct.d_dt, 1e-14) );
    REQUIRE( g.d_scale[0] == 0.0 );
    REQUIRE( g.d_flux[0] == 0.0 );
    REQUIRE( g.d_reaction_mat.size() == 0 );
    for(Eigen::Index i = 0; i < 3; ++i){
        REQUIRE_THAT( g.d_n0(i), WithinRel(direct.d_n0(i), 1e-14) );
    }
}

TEST_CASE( "detail::forward_steps keeps the solves up to the memory, and cleans between the steps", "[steps_gradient]" ) {
    const Matrix decay = chain_decay();
    const Matrix reaction = chain_reaction();
    const std::vector<core::TimeStep<double>> steps = {{600.0, std::nullopt}, {60.0, 0.0}, {60.0, 0.0}};
    const solver::detail::StepMatrices<double> matrices(decay, reaction, steps, 1e10);
    int cleans = 0;
    const auto counting_clean = [&cleans](const Vector& n){ ++cleans; return Vector(n*2.0); };
    const Vector n0 = vec({1e3, 0.0, 0.0});

    const auto all = solver::detail::forward_steps<double, core::cram48::StepAdjoint>(steps, matrices, n0, counting_clean,
                                                                                      solver::detail::MAX_KEPT_BYTES);
    REQUIRE( cleans == 2 );
    REQUIRE( all.starts.size() == 3 );
    REQUIRE( all.ends.size() == 3 );
    REQUIRE( all.starts[1] == Vector(all.ends[0]*2.0) );
    for(const auto& kept: all.kept){
        REQUIRE( kept.bytes() > 0 );
    }
    // the memory of one solve: only the first is kept
    const std::size_t one = all.kept[0].bytes();
    const auto first_only = solver::detail::forward_steps<double, core::cram48::StepAdjoint>(steps, matrices, n0,
                                                                                             identity_clean, one);
    REQUIRE( first_only.kept[0].bytes() == one );
    REQUIRE( first_only.kept[1].bytes() == 0 );
    REQUIRE( first_only.kept[2].bytes() == 0 );
    const auto none_kept = solver::detail::forward_steps<double, core::cram48::StepAdjoint>(steps, matrices, n0,
                                                                                            identity_clean, 0);
    for(const auto& kept: none_kept.kept){
        REQUIRE( kept.bytes() == 0 );
    }
}

TEST_CASE( "needed_nuclides: the reached nuclides and the daughters of their entries", "[steps_gradient]" ) {
    // 0 -> 1, 3 -> 4, and a reaction 1 -> 2 with no rate
    const Matrix decay = make_matrix(5, {{0, 0, -1.0}, {0, 1, 1.0}, {3, 3, -1.0}, {3, 4, 1.0}});
    Matrix reaction = make_matrix(5, {{1, 1, 0.0}, {1, 2, 0.0}});
    const Vector n0 = vec({1.0, 0.0, 0.0, 0.0, 0.0});
    REQUIRE( solver::detail::needed_nuclides<double>(decay, reaction, n0) == std::vector<int>{0, 1, 2} );
    REQUIRE( solver::detail::needed_nuclides<double>(decay, Matrix(), n0) == std::vector<int>{0, 1} );
    REQUIRE( solver::detail::needed_nuclides<double>(decay, Matrix(), Vector::Zero(5)).empty() );
    REQUIRE( solver::detail::needed_nuclides<double>(decay, Matrix(), vec({0.0, 0.0, 0.0, 1.0, 0.0})) == std::vector<int>{3, 4} );
}

TEST_CASE( "NuclideSubset takes vectors and matrices to the part and back", "[steps_gradient]" ) {
    const solver::detail::NuclideSubset<double> part(4, {1, 3});
    const Vector full = vec({1.0, 2.0, 3.0, 4.0});
    REQUIRE( part.reduce(full) == vec({2.0, 4.0}) );
    REQUIRE( part.expand(vec({5.0, 6.0})) == vec({0.0, 5.0, 0.0, 6.0}) );

    const Matrix mat = make_matrix(4, {{1, 1, -1.0}, {1, 3, 1.0}, {0, 1, 7.0}, {3, 3, 0.0}});
    const Matrix reduced = part.reduce(mat);
    REQUIRE( reduced.rows() == 2 );
    REQUIRE( Eigen::MatrixXd(reduced) == (Eigen::MatrixXd(2, 2) << -1.0, 1.0, 0.0, 0.0).finished() );
    // the explicit zero is kept
    REQUIRE( reduced.nonZeros() == 3 );
    REQUIRE( part.reduce(Matrix()).size() == 0 );

    // back to the pattern of mat: 0 for the entry outside the part
    const Matrix part_gradient = make_matrix(2, {{0, 0, 10.0}, {0, 1, 20.0}, {1, 1, 30.0}});
    const Matrix expanded = part.expand(part_gradient, mat);
    REQUIRE( expanded.nonZeros() == mat.nonZeros() );
    REQUIRE( expanded.coeff(1, 1) == 10.0 );
    REQUIRE( expanded.coeff(1, 3) == 20.0 );
    REQUIRE( expanded.coeff(3, 3) == 30.0 );
    REQUIRE( expanded.coeff(0, 1) == 0.0 );
    // an empty part: all 0, in the pattern of mat
    const Matrix from_empty = part.expand(Matrix(), mat);
    REQUIRE( from_empty.nonZeros() == mat.nonZeros() );
    REQUIRE( from_empty.cwiseAbs().sum() == 0.0 );

    solver::StepsGradient<double> g;
    g.nt = {vec({1.0, 2.0})};
    g.d_n0 = vec({3.0, 4.0});
    g.d_decay_mat = part_gradient;
    g.d_reaction_mat = Matrix();
    const auto back = part.expand(g, mat, Matrix());
    REQUIRE( back.nt[0] == vec({0.0, 1.0, 0.0, 2.0}) );
    REQUIRE( back.d_n0 == vec({0.0, 3.0, 0.0, 4.0}) );
    REQUIRE( back.d_decay_mat.coeff(1, 3) == 20.0 );
    REQUIRE( back.d_reaction_mat.size() == 0 );
}

TEST_CASE( "compute_steps_gradient: the sizes of the matrices and the weights", "[steps_gradient]" ) {
    core::BasicModel<double> model;
    model.nuclides = {{"Co60", 1.0}};
    model.dt = 1.0;
    const Matrix decay = full_matrix({{index("Co60"), index("Co60"), -1e-9}, {index("Co60"), index("Ni60"), 1e-9}});
    const Vector w = Vector::Zero(data::ZAI_SIZE);
    REQUIRE_THROWS_WITH( solver::compute_steps_gradient<double>(model, decay, Matrix(3, 3), 0.0, w),
                         Equals("The reaction and decay matrices must have the same size.\n") );
    REQUIRE_THROWS_WITH( solver::compute_steps_gradient<double>(model, chain_decay(), Matrix(), 0.0, w),
                         Equals("The decay matrix must have the size of the inventory.\n") );
    REQUIRE_THROWS_WITH( solver::compute_steps_gradient<double>(model, decay, Matrix(), 0.0, vec({1.0})),
                         Equals("The weights must have the size of the inventory.\n") );
}

TEST_CASE( "compute_steps_gradient: reachable_only with no reactions is the same as all the nuclides", "[steps_gradient]" ) {
    // Co60 -> Ni60, two steps (the cleaning between them), J = Ni60 at the end
    core::BasicModel<double> model;
    model.nuclides = {{"Co60", 1e10}};
    model.steps = {{1e8, std::nullopt}, {1e8, std::nullopt}};
    model.dt = 1e8;
    const double lambda = std::log(2.0)/1.663e8;
    const Matrix decay = full_matrix({{index("Co60"), index("Co60"), -lambda}, {index("Co60"), index("Ni60"), lambda}});
    Vector w = Vector::Zero(data::ZAI_SIZE);
    w(index("Ni60")) = 1.0;
    const auto part = solver::compute_steps_gradient<double>(model, decay, Matrix(), 0.0, w, true);
    REQUIRE_THAT( part.value, WithinRel(1e10*(1.0 - std::exp(-2e8*lambda)), 1e-12) );
    REQUIRE( part.d_reaction_mat.size() == 0 );
    REQUIRE( part.nt.size() == 2 );
    REQUIRE( part.nt[0].size() == data::ZAI_SIZE );
    // dJ/dn0 of Co60 is the fraction that decays, and dJ/ddt of each step is lambda Co60(end)
    REQUIRE_THAT( part.d_n0(index("Co60")), WithinRel(1.0 - std::exp(-2e8*lambda), 1e-12) );
    REQUIRE_THAT( part.d_n0(index("Ni60")), WithinRel(1.0, 1e-12) );
    REQUIRE_THAT( part.d_dt[1], WithinRel(lambda*1e10*std::exp(-2e8*lambda), 1e-10) );
    REQUIRE_THAT( part.d_dt[0], WithinRel(part.d_dt[1], 1e-10) );
}

TEST_CASE( "spectrum_total_gradient: only the steps with a flux are normalised to the total", "[gradient]" ) {
    const std::vector<core::TimeStep<double>> steps = {{1.0, 2e14}, {1.0, 0.0}, {1.0, std::nullopt}, {1.0, 4e14}};
    const std::vector<double> d_scale = {3.0, 5.0, 7.0, 11.0};
    const double total = 1e10;
    // scale = flux 1e-4 / total: 2 and 4, and d(scale)/d(total) = -scale/total
    REQUIRE_THAT( solver::detail::spectrum_total_gradient(steps, d_scale, total),
                  WithinRel(-(3.0*2.0 + 11.0*4.0)/total, 1e-14) );
    REQUIRE( solver::detail::spectrum_total_gradient({}, {}, total) == 0.0 );
}

TEST_CASE( "reaction_matrix_with_all_entries: the rates and the 0 entries of the pattern", "[gradient]" ) {
    // Co59 (n,g) with no rate in this spectrum (all the flux is below its first energy)
    const data::ReactionData reaction_data = {{270590, 102, {10.0, 20.0}, {1.0, 1.0}}};
    const core::Spectrum<double> spectrum({1.0, 5.0}, {1e10});
    const Matrix mat = solver::detail::reaction_matrix_with_all_entries(reaction_data, spectrum, nullptr, nullptr);
    REQUIRE( mat.nonZeros() == 2 );
    REQUIRE( mat.cwiseAbs().sum() == 0.0 );
    // the same with the pattern given
    const Matrix pattern = data::reaction_matrix_pattern(reaction_data);
    REQUIRE( solver::detail::reaction_matrix_with_all_entries(reaction_data, spectrum, nullptr, &pattern).nonZeros() == 2 );
    const Matrix small(3, 3);
    REQUIRE_THROWS_WITH( solver::detail::reaction_matrix_with_all_entries(reaction_data, spectrum, nullptr, &small),
                         Equals("The reaction pattern must have the size of the reaction matrix.\n") );
}
