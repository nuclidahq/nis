// The gradient of the CRAM48 result by the adjoint method (nis/cram_adjoint.hpp).
// Each gradient is compared with a central finite difference of cram48::solve or compute_steps,
// and with analytic results. No nuclear data is needed.
//
// The matrices are (parent, daughter), the same as the decay and reaction matrices of NIS.

#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <unsupported/Eigen/MatrixFunctions>

#include "nis/cram.hpp"
#include "nis/cram_adjoint.hpp"
#include "nis/step_adjoint.hpp"
#include "nis/steps_gradient.hpp"
#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/zai.hpp"
#include "nis/io/helpers.hpp"

using namespace nis;

using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {

    using Triplets = std::vector<Eigen::Triplet<double>>;

    const solver::solver_func<double> cram = &core::cram48::solve<double>;

    Eigen::SparseMatrix<double> make_matrix(int size, const Triplets& triplets){
        Eigen::SparseMatrix<double> mat(size, size);
        mat.setFromTriplets(triplets.begin(), triplets.end());
        mat.makeCompressed();
        return mat;
    }

    // Another solver for the adjoint of the steps (the interface of nis/step_adjoint.hpp), to test that interface:
    // the exact matrix exponential, dense, so only for a few nuclides. Nothing is kept, and the gradient is exact:
    // with X = dt mat^T and J = w . exp(X) n0, dJ/dX = L(X^T, w n0^T), the Frechet derivative of exp, which is the
    // upper right block of exp([[X^T, w n0^T], [0, X^T]]).
    struct DenseExponential {
        struct Kept {
            std::size_t bytes() const { return 0; }
        };

        static Eigen::MatrixXd exponential(const Eigen::SparseMatrix<double>& mat, double dt){
            const Eigen::MatrixXd X = Eigen::MatrixXd(mat.transpose())*dt;
            return X.exp();
        }

        template<typename T>
        static Eigen::VectorX<T> forward(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0, double dt, Kept&){
            return exponential(mat, dt)*n0;
        }

        template<typename T>
        static core::StepGradient<T> gradient(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0, double dt,
                                              const Eigen::VectorX<T>& w, Kept){
            const Eigen::Index n = n0.size();
            const Eigen::MatrixXd Xt = Eigen::MatrixXd(mat)*dt;
            Eigen::MatrixXd block = Eigen::MatrixXd::Zero(2*n, 2*n);
            block.topLeftCorner(n, n) = Xt;
            block.bottomRightCorner(n, n) = Xt;
            // L is linear in w n0^T: a scale of 1 for the block, so that its norm (e.g. 1e20 atoms) does not change
            // the scaling and squaring of exp()
            const Eigen::MatrixXd outer = w*n0.transpose();
            const double size = std::max(outer.cwiseAbs().maxCoeff(), 1e-300);
            block.topRightCorner(n, n) = outer/size;
            // dJ/dX(d, p)
            const Eigen::MatrixXd d_X = Eigen::MatrixXd(block.exp()).topRightCorner(n, n)*size;
            core::StepGradient<T> g;
            g.nt = exponential(mat, dt)*n0;
            g.value = w.dot(g.nt);
            g.d_n0 = exponential(mat, dt).transpose()*w;
            // X(d, p) = dt mat(p, d), in the pattern of mat
            g.d_mat = core::cram48::detail::with_values<T>(mat, T(0));
            for(Eigen::Index col=0; col<g.d_mat.outerSize(); ++col){
                for(typename Eigen::SparseMatrix<T>::InnerIterator it(g.d_mat, col); it; ++it){
                    it.valueRef() = dt*d_X(it.col(), it.row());
                }
            }
            // the matrix enters only as dt mat: dJ/ddt = sum dJ/dX(d, p) mat(p, d) (also at dt = 0)
            g.d_dt = Eigen::MatrixXd(mat).cwiseProduct(d_X.transpose()).sum();
            return g;
        }
    };
    static_assert(core::is_step_adjoint_v<DenseExponential>);
    // a type that is not a step adjoint is false, not a compile error in the check
    struct NoKept {};
    struct NoBytes { struct Kept {}; };
    static_assert(!core::is_step_adjoint_v<NoKept>);
    static_assert(!core::is_step_adjoint_v<NoBytes>);

    // central finite difference of f at x, with a relative step
    double central_difference(const std::function<double(double)>& f, double x, double relative_step=1e-6){
        const double h = (x != 0.0) ? std::abs(x)*relative_step : relative_step;
        return (f(x + h) - f(x - h)) / (2.0*h);
    }

    // A small network with the features of an activation problem: a branching decay, a reaction
    // to a heavier nuclide (an "upward" path), a loop (0 -> 1 -> 3 -> 0), a short-lived nuclide
    // (lambda dt ~ 1e5, stiff) and a stable end.
    //   0 -> 1 (0.7), 0 -> 2 (0.3)      lambda_0 = 1e-3
    //   1 -> 3                          lambda_1 = 2e-4
    //   2 -> 3                          lambda_2 = 50     (short-lived)
    //   3 -> 4 (0.9), 3 -> 0 (0.1)      lambda_3 = 5e-5   (a reaction back to 0)
    //   4 stable
    constexpr int NET = 5;
    Eigen::SparseMatrix<double> network(){
        return make_matrix(NET, {
            {0, 0, -1e-3}, {0, 1, 0.7e-3}, {0, 2, 0.3e-3},
            {1, 1, -2e-4}, {1, 3, 2e-4},
            {2, 2, -50.0}, {2, 3, 50.0},
            {3, 3, -5e-5}, {3, 4, 4.5e-5}, {3, 0, 0.5e-5},
        });
    }

    Eigen::VectorX<double> network_n0(){
        Eigen::VectorX<double> n0(NET);
        n0 << 1e20, 3e18, 0.0, 5e17, 0.0;
        return n0;
    }

    // a result that uses all the nuclides
    Eigen::VectorX<double> network_weights(){
        Eigen::VectorX<double> w(NET);
        w << 0.2, 1.0, 3.0, 0.5, 2.0;
        return w;
    }

    double weighted(const Eigen::SparseMatrix<double>& mat, const Eigen::VectorX<double>& n0, double dt,
                    const Eigen::VectorX<double>& w){
        return w.dot(core::cram48::solve<double>(mat, n0, dt));
    }

    int index(const std::string& name){
        return data::ZAI_MAP.at(zai::get_from_name(name));
    }

    Eigen::SparseMatrix<double> zai_matrix(const Triplets& triplets){
        return make_matrix(data::ZAI_SIZE, triplets);
    }

    // Co59 (n,g) Co60 -> Ni60, the same as test_steps.cpp
    const double co60_lambda = std::log(2.0) / (5.2714 * 365.25 * 86400.0);
    const double co59_rate = 1e-9;

    Eigen::SparseMatrix<double> co_decay(){
        return zai_matrix({{index("Co60"), index("Co60"), -co60_lambda},
                           {index("Co60"), index("Ni60"), co60_lambda}});
    }

    Eigen::SparseMatrix<double> co_reaction(){
        return zai_matrix({{index("Co59"), index("Co59"), -co59_rate},
                           {index("Co59"), index("Co60"), co59_rate}});
    }

    Eigen::VectorX<double> unit(const std::string& name){
        Eigen::VectorX<double> w = Eigen::VectorX<double>::Zero(data::ZAI_SIZE);
        w(index(name)) = 1.0;
        return w;
    }

    double final_atoms(const std::vector<core::ModelResult<double>>& results, const std::string& name){
        const auto it = results.back().nuclides.find(name);
        return it == results.back().nuclides.end() ? 0.0 : it->second;
    }
}

TEST_CASE( "CRAM48 gradient: the result is the same as cram48::solve" ) {
    const auto mat = network();
    const auto n0 = network_n0();
    const auto w = network_weights();
    const double dt = 3600.0;
    const auto g = core::cram48::solve_with_gradient<double>(mat, n0, dt, w);
    const auto nt = core::cram48::solve<double>(mat, n0, dt);
    // the same steps, but the LU factors have another order of the nuclides, so the rounding is not the same
    for(int i=0; i<NET; ++i){
        REQUIRE_THAT( g.nt(i), WithinRel(nt(i), 1e-13) );
    }
    REQUIRE_THAT( g.value, WithinRel(w.dot(nt), 1e-13) );
}

TEST_CASE( "CRAM48 gradient: one nuclide that decays, analytic" ) {
    // J = atoms of the parent = N0 exp(-lambda t)
    const double lambda = 1e-4;
    const double N0 = 1e20;
    const double t = 5000.0;
    const auto mat = make_matrix(2, {{0, 0, -lambda}, {0, 1, lambda}});
    Eigen::VectorX<double> n0(2);
    n0 << N0, 0.0;
    Eigen::VectorX<double> w(2);
    w << 1.0, 0.0;

    const auto g = core::cram48::solve_with_gradient<double>(mat, n0, t, w);
    const double parent = N0*std::exp(-lambda*t);
    REQUIRE_THAT( g.value, WithinRel(parent, 1e-12) );
    // dJ/dN0 = exp(-lambda t); the daughter at the start does not make the parent
    REQUIRE_THAT( g.d_n0(0), WithinRel(std::exp(-lambda*t), 1e-12) );
    REQUIRE_THAT( g.d_n0(1), WithinAbs(0.0, 1e-30) );
    // mat(0,0) = -lambda: dJ/dmat(0,0) = t N0 exp(-lambda t)
    REQUIRE_THAT( g.d_mat.coeff(0, 0), WithinRel(t*parent, 1e-10) );
    // the daughter entry does not change the parent
    REQUIRE_THAT( g.d_mat.coeff(0, 1), WithinAbs(0.0, 1e-20*t*parent) );
    // dJ/dt = -lambda N0 exp(-lambda t)
    REQUIRE_THAT( g.d_dt, WithinRel(-lambda*parent, 1e-10) );
}

TEST_CASE( "CRAM48 gradient: dJ/dn0 is the adjoint of the solve" ) {
    // the solve is linear in n0, so dJ/dn0(j) = w . CRAM(mat, e_j, dt)
    const auto mat = network();
    const auto w = network_weights();
    const double dt = 7200.0;
    const auto g = core::cram48::solve_with_gradient<double>(mat, network_n0(), dt, w);
    for(int j=0; j<NET; ++j){
        Eigen::VectorX<double> e = Eigen::VectorX<double>::Zero(NET);
        e(j) = 1.0;
        REQUIRE_THAT( g.d_n0(j), WithinRel(weighted(mat, e, dt, w), 1e-12) );
    }
}

TEST_CASE( "CRAM48 gradient: dJ/dmat agrees with a finite difference" ) {
    const auto mat = network();
    const auto n0 = network_n0();
    const auto w = network_weights();
    // short and long times: the short-lived nuclide is stiff for both (lambda dt from 50 to 5e6)
    for(const double dt: {1.0, 3600.0, 1e5}){
        const auto g = core::cram48::solve_with_gradient<double>(mat, n0, dt, w);
        // the gradient has the pattern of the matrix
        REQUIRE( g.d_mat.nonZeros() == mat.nonZeros() );
        for(int col=0; col<mat.outerSize(); ++col){
            for(Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it){
                const int p = static_cast<int>(it.row());
                const int d = static_cast<int>(it.col());
                const auto f = [&](double value){
                    Eigen::SparseMatrix<double> m = mat;
                    m.coeffRef(p, d) = value;
                    return weighted(m, n0, dt, w);
                };
                const double fd = central_difference(f, it.value());
                const double scale = std::abs(g.value) / std::abs(it.value());
                INFO( "dt " << dt << ", entry (" << p << ", " << d << ")" );
                REQUIRE_THAT( g.d_mat.coeff(p, d), WithinAbs(fd, 1e-6*std::abs(fd) + 1e-9*scale) );
            }
        }
    }
}

TEST_CASE( "CRAM48 gradient: dJ/ddt agrees with the equation and a finite difference" ) {
    // dn/dt = mat^T n, so dJ/dt = w . (mat^T n(t))
    const auto mat = network();
    const auto n0 = network_n0();
    const auto w = network_weights();
    const double dt = 3600.0;
    const auto g = core::cram48::solve_with_gradient<double>(mat, n0, dt, w);
    const double equation = w.dot(Eigen::VectorX<double>(mat.transpose()*g.nt));
    REQUIRE_THAT( g.d_dt, WithinRel(equation, 1e-9) );
    const double fd = central_difference([&](double t){ return weighted(mat, n0, t, w); }, dt);
    REQUIRE_THAT( g.d_dt, WithinRel(fd, 1e-6) );
}

TEST_CASE( "CRAM48 gradient: a decay constant is the sum of the entries of its row" ) {
    // A change of lambda_0 changes the diagonal and the daughter entries (branching ratios fixed).
    // The chain rule on the gradient of the entries gives the same as a finite difference of lambda_0.
    const auto n0 = network_n0();
    const auto w = network_weights();
    const double dt = 3600.0;
    const auto with_lambda0 = [](double lambda0){
        Eigen::SparseMatrix<double> m = network();
        m.coeffRef(0, 0) = -lambda0;
        m.coeffRef(0, 1) = 0.7*lambda0;
        m.coeffRef(0, 2) = 0.3*lambda0;
        return m;
    };
    const auto g = core::cram48::solve_with_gradient<double>(network(), n0, dt, w);
    const double chain = -g.d_mat.coeff(0, 0) + 0.7*g.d_mat.coeff(0, 1) + 0.3*g.d_mat.coeff(0, 2);
    const double fd = central_difference([&](double l){ return weighted(with_lambda0(l), n0, dt, w); }, 1e-3);
    REQUIRE_THAT( chain, WithinRel(fd, 1e-6) );
}

TEST_CASE( "CRAM48 gradient: bad input" ) {
    const auto mat = network();
    REQUIRE_THROWS_AS( core::cram48::solve_with_gradient<double>(mat, network_n0(), 1.0, Eigen::VectorX<double>::Ones(2)),
                       std::invalid_argument );
    REQUIRE_THROWS_AS( core::cram48::solve_with_gradient<double>(mat, Eigen::VectorX<double>::Ones(2), 1.0, Eigen::VectorX<double>::Ones(2)),
                       std::invalid_argument );
}

TEST_CASE( "CRAM48 gradient: a solve of length 0" ) {
    // n(0) = n0, so dJ/dn0 = w and dJ/dmat = 0, and dJ/ddt = w . (mat^T n0) (the limit of the equation)
    const auto mat = network();
    const auto n0 = network_n0();
    const auto w = network_weights();
    const auto g = core::cram48::solve_with_gradient<double>(mat, n0, 0.0, w);
    for(int i=0; i<NET; ++i){
        REQUIRE_THAT( g.nt(i), WithinRel(n0(i), 1e-12) );
        REQUIRE_THAT( g.d_n0(i), WithinRel(w(i), 1e-12) );
    }
    REQUIRE( g.d_mat.cwiseAbs().sum() == 0.0 );
    const double equation = w.dot(Eigen::VectorX<double>(mat.transpose()*n0));
    REQUIRE_THAT( g.d_dt, WithinRel(equation, 1e-12) );
    // and the same as a one-sided finite difference from 0 (the largest decay constant is ~1e3/s, so a small step)
    const double h = 1e-9;
    REQUIRE_THAT( g.d_dt, WithinRel((weighted(mat, n0, h, w) - weighted(mat, n0, 0.0, w))/h, 1e-3) );
}

TEST_CASE( "compute_steps_gradient: cooling steps with no spectrum total, and a step of length 0" ) {
    // compute_steps needs no spectrum total for steps with a flux of 0, and takes steps of length 0
    core::BasicModel<double> model;
    model.nuclides = {{"Co59", 1e20}, {"Co60", 1e15}};
    model.steps = {{86400.0, 0.0}, {0.0, 0.0}, {3600.0, 0.0}};
    model.dt = 86400.0;
    const auto results = solver::compute_steps<double>(model, co_decay(), co_reaction(), 0.0, cram);
    const auto g = solver::compute_steps_gradient<double>(model, co_decay(), co_reaction(), 0.0, unit("Ni60"));
    REQUIRE_THAT( g.value, WithinRel(final_atoms(results, "Ni60"), 1e-12) );
    // no spectrum total, so no dJ/dflux; d_scale still tells what a flux would do (Co59 makes more Co60, so more Ni60)
    for(int s=0; s<3; ++s){
        REQUIRE( g.d_flux[s] == 0.0 );
    }
    REQUIRE( g.d_scale[0] > 0.0 );
    REQUIRE( g.d_scale[1] == 0.0 );
    // the step of length 0: dJ/ddt = nbar . (mat^T n), against a one-sided finite difference
    const auto J = [&](double dt1){
        core::BasicModel<double> m = model;
        m.steps[1].dt = dt1;
        return final_atoms(solver::compute_steps<double>(m, co_decay(), co_reaction(), 0.0, cram), "Ni60");
    };
    // (1 h: the change of J must be large against the rounding of the 1e20 Co59 atoms, and lambda h of Co60 is small)
    const double h = 3600.0;
    REQUIRE_THAT( g.d_dt[1], WithinRel((J(h) - J(0.0))/h, 1e-4) );
    // J depends only on the total decay time, so a longer step 1 or step 2 is the same, lambda Co60 at the end
    REQUIRE_THAT( g.d_dt[1], WithinRel(g.d_dt[2], 1e-9) );
    REQUIRE_THAT( g.d_dt[1], WithinRel(co60_lambda*final_atoms(results, "Co60"), 1e-9) );
}

TEST_CASE( "compute_steps_gradient: the result is the same as compute_steps" ) {
    const double spectrum_total = 1e10;
    const double flux = 2.0*spectrum_total*1e4;
    core::BasicModel<double> model;
    model.nuclides = {{"Co59", 1e20}};
    model.steps = {{3600.0, flux}, {86400.0, 0.0}, {600.0, std::nullopt}};
    model.dt = 3600.0;

    const auto results = solver::compute_steps<double>(model, co_decay(), co_reaction(), spectrum_total, cram);
    const auto g = solver::compute_steps_gradient<double>(model, co_decay(), co_reaction(), spectrum_total, unit("Co60"));
    REQUIRE( g.nt.size() == 3 );
    REQUIRE_THAT( g.value, WithinRel(final_atoms(results, "Co60"), 1e-12) );
}

TEST_CASE( "compute_steps_gradient: the kept forward solves give the same result as solving again" ) {
    const double spectrum_total = 1e10;
    const std::vector<core::TimeStep<double>> steps = {{3600.0, 2e14}, {86400.0, 0.0}, {600.0, 5e14}};
    core::BasicModel<double> model;
    model.nuclides = {{"Co59", 1e20}};
    const Eigen::VectorX<double> n0 = io::helpers::vector_from_inventory<double>(model.nuclides);
    const Eigen::SparseMatrix<double> decay = co_decay();
    const Eigen::SparseMatrix<double> reaction = co_reaction();
    const solver::detail::StepMatrices<double> matrices(decay, reaction, steps, spectrum_total);
    const auto clean = [](const Eigen::VectorX<double>& n){ return io::helpers::clean_between_steps<double>(n); };
    const auto clean_adjoint = [](Eigen::VectorX<double> nbar){ return solver::detail::clean_adjoint<double>(std::move(nbar)); };
    const auto gradient = [&](std::size_t max_kept_bytes){
        return solver::detail::steps_gradient<double>(steps, matrices, spectrum_total, n0, unit("Co60"), clean,
                                                      clean_adjoint, max_kept_bytes);
    };
    const auto kept = gradient(solver::detail::MAX_KEPT_BYTES);
    const auto solved_again = gradient(0);
    REQUIRE( kept.value == solved_again.value );
    REQUIRE( kept.d_n0 == solved_again.d_n0 );
    REQUIRE( kept.d_dt == solved_again.d_dt );
    REQUIRE( kept.d_scale == solved_again.d_scale );
    REQUIRE( Eigen::MatrixXd(kept.d_decay_mat - solved_again.d_decay_mat).norm() == 0.0 );
    REQUIRE( Eigen::MatrixXd(kept.d_reaction_mat - solved_again.d_reaction_mat).norm() == 0.0 );
}

TEST_CASE( "compute_steps_gradient: another solver through the step adjoint interface" ) {
    // the exact exponential (DenseExponential) and CRAM48 must agree: CRAM48 is accurate to about 1e-14
    const double spectrum_total = 1e10;
    core::BasicModel<double> model;
    model.nuclides = {{"Co59", 1e20}, {"Co60", 1e15}};
    model.steps = {{3600.0, 2e14}, {86400.0, 0.0}, {0.0, 0.0}, {600.0, 5e14}};
    model.dt = 3600.0;
    const auto w = unit("Ni60");
    // reachable_only, so only the few nuclides of the Co chain are in the dense solves
    const auto cram48 = solver::compute_steps_gradient<double>(model, co_decay(), co_reaction(), spectrum_total, w, true);
    const auto exact = solver::compute_steps_gradient<double, DenseExponential>(model, co_decay(), co_reaction(),
                                                                                spectrum_total, w, true);
    REQUIRE_THAT( exact.value, WithinRel(cram48.value, 1e-10) );
    const double d_n0_scale = cram48.d_n0.cwiseAbs().maxCoeff();
    for(Eigen::Index i=0; i<cram48.d_n0.size(); ++i){
        REQUIRE_THAT( exact.d_n0(i), WithinAbs(cram48.d_n0(i), 1e-10*d_n0_scale) );
    }
    for(std::size_t s=0; s<model.steps.size(); ++s){
        INFO( "step " << s );
        REQUIRE_THAT( exact.d_dt[s], WithinAbs(cram48.d_dt[s], 1e-9*std::abs(cram48.d_dt[0])) );
        REQUIRE_THAT( exact.d_scale[s], WithinAbs(cram48.d_scale[s], 1e-9*std::abs(cram48.d_scale[0])) );
    }
    const Eigen::MatrixXd d_decay = Eigen::MatrixXd(exact.d_decay_mat - cram48.d_decay_mat);
    const Eigen::MatrixXd d_reaction = Eigen::MatrixXd(exact.d_reaction_mat - cram48.d_reaction_mat);
    REQUIRE( d_decay.norm() <= 1e-9*Eigen::MatrixXd(cram48.d_decay_mat).norm() );
    REQUIRE( d_reaction.norm() <= 1e-9*Eigen::MatrixXd(cram48.d_reaction_mat).norm() );
}

TEST_CASE( "compute_steps_gradient: one step is the same as solve_with_gradient" ) {
    const double spectrum_total = 1e10;
    core::BasicModel<double> model;
    model.nuclides = {{"Co59", 1e20}, {"Co60", 1e15}};
    model.steps = {{3600.0, std::nullopt}};
    model.dt = 3600.0;
    const auto w = unit("Ni60");

    const auto g = solver::compute_steps_gradient<double>(model, co_decay(), co_reaction(), spectrum_total, w);
    const Eigen::SparseMatrix<double> mat = co_decay() + co_reaction();
    const auto single = core::cram48::solve_with_gradient<double>(
        mat, io::helpers::vector_from_inventory<double>(model.nuclides), 3600.0, w);
    REQUIRE_THAT( g.value, WithinRel(single.value, 1e-14) );
    REQUIRE_THAT( g.d_dt[0], WithinRel(single.d_dt, 1e-12) );
    for(const auto& name: {"Co59", "Co60", "Ni60"}){
        REQUIRE_THAT( g.d_n0(index(name)), WithinRel(single.d_n0(index(name)), 1e-12) );
    }
}

TEST_CASE( "compute_steps_gradient agrees with a finite difference of compute_steps" ) {
    // J = Co60 at the end of: irradiation, cooling, a second irradiation, cooling
    const double spectrum_total = 1e10;
    const std::vector<double> dts = {7200.0, 86400.0, 3600.0, 3.0e7};
    const std::vector<double> fluxes = {2e14, 0.0, 5e14, 0.0};
    const std::string target = "Co60";

    const auto make_model = [&](const std::vector<double>& d, const std::vector<double>& f, double co59){
        core::BasicModel<double> model;
        model.nuclides = {{"Co59", co59}};
        for(size_t s=0; s<d.size(); ++s){
            model.steps.push_back({d[s], f[s]});
        }
        model.dt = d.front();
        return model;
    };
    const auto J = [&](const core::BasicModel<double>& model, const Eigen::SparseMatrix<double>& decay,
                       const Eigen::SparseMatrix<double>& reaction){
        return final_atoms(solver::compute_steps<double>(model, decay, reaction, spectrum_total, cram), target);
    };

    const auto g = solver::compute_steps_gradient<double>(make_model(dts, fluxes, 1e20), co_decay(), co_reaction(),
                                                          spectrum_total, unit(target));
    REQUIRE_THAT( g.value, WithinRel(J(make_model(dts, fluxes, 1e20), co_decay(), co_reaction()), 1e-12) );

    SECTION( "the atoms at the start" ) {
        const double fd = central_difference([&](double x){ return J(make_model(dts, fluxes, x), co_decay(), co_reaction()); }, 1e20);
        REQUIRE_THAT( g.d_n0(index("Co59")), WithinRel(fd, 1e-6) );
        // Co60 at the start: it only decays, and there is no reaction from it
        const double decay_all = std::exp(-co60_lambda*(dts[0] + dts[1] + dts[2] + dts[3]));
        REQUIRE_THAT( g.d_n0(index("Co60")), WithinRel(decay_all, 1e-10) );
        REQUIRE_THAT( g.d_n0(index("Ni60")), WithinAbs(0.0, 1e-30) );
    }

    SECTION( "the flux and the length of each step, the cooling steps too" ) {
        for(size_t s=0; s<dts.size(); ++s){
            INFO( "step " << s );
            const auto f_flux = [&](double x){
                auto f = fluxes;
                f[s] = x;
                return J(make_model(dts, f, 1e20), co_decay(), co_reaction());
            };
            // a flux of 0 is a cooling step: a one-sided difference from 0
            const double fd_flux = (fluxes[s] > 0.0)
                ? central_difference(f_flux, fluxes[s])
                : (f_flux(1e10) - f_flux(0.0)) / 1e10;
            REQUIRE_THAT( g.d_flux[s], WithinRel(fd_flux, 1e-5) );

            const auto f_dt = [&](double x){
                auto d = dts;
                d[s] = x;
                return J(make_model(d, fluxes, 1e20), co_decay(), co_reaction());
            };
            // a larger step: the rounding of J (~1e-16 J) over h = 1e-6 dt is ~1e-6 of the result
            REQUIRE_THAT( g.d_dt[s], WithinRel(central_difference(f_dt, dts[s], 1e-4), 1e-6) );
        }
    }

    SECTION( "the cross section and the half life" ) {
        // the Co59 (n,g) rate: the diagonal and the daughter entry change together
        const auto reaction_with_rate = [&](double rate){
            return zai_matrix({{index("Co59"), index("Co59"), -rate}, {index("Co59"), index("Co60"), rate}});
        };
        const double chain_rate = -g.d_reaction_mat.coeff(index("Co59"), index("Co59"))
                                  + g.d_reaction_mat.coeff(index("Co59"), index("Co60"));
        const double fd_rate = central_difference([&](double r){ return J(make_model(dts, fluxes, 1e20), co_decay(), reaction_with_rate(r)); }, co59_rate);
        REQUIRE_THAT( chain_rate, WithinRel(fd_rate, 1e-6) );

        // the Co60 decay constant
        const auto decay_with_lambda = [&](double lambda){
            return zai_matrix({{index("Co60"), index("Co60"), -lambda}, {index("Co60"), index("Ni60"), lambda}});
        };
        const double chain_lambda = -g.d_decay_mat.coeff(index("Co60"), index("Co60"))
                                    + g.d_decay_mat.coeff(index("Co60"), index("Ni60"));
        const double fd_lambda = central_difference([&](double l){ return J(make_model(dts, fluxes, 1e20), decay_with_lambda(l), co_reaction()); }, co60_lambda);
        REQUIRE_THAT( chain_lambda, WithinRel(fd_lambda, 1e-6) );
    }
}

TEST_CASE( "compute_steps_gradient: the best irradiation time, analytic" ) {
    // Co59 -> Co60 with a constant rate r: Co60(t) = N0 r/(lambda - r) (exp(-r t) - exp(-lambda t)).
    // dCo60/dt is 0 at t* = ln(lambda/r)/(lambda - r). A design problem: the step length where the
    // gradient is 0 is the irradiation time that makes the most Co60.
    const double spectrum_total = 1e10;
    // a large flux, so that t* is short: r = 1e-9 * 5e4 = 5e-5 /s
    const double flux = 5e4*spectrum_total*1e4;
    const double r = co59_rate*5e4;
    const double t_best = std::log(co60_lambda/r)/(co60_lambda - r);

    const auto d_dt = [&](double t){
        core::BasicModel<double> model;
        model.nuclides = {{"Co59", 1e20}};
        model.steps = {{t, flux}};
        model.dt = t;
        return solver::compute_steps_gradient<double>(model, co_decay(), co_reaction(), spectrum_total, unit("Co60")).d_dt[0];
    };
    REQUIRE( d_dt(0.5*t_best) > 0.0 );
    REQUIRE( d_dt(2.0*t_best) < 0.0 );
    // dJ/dt at t* is 0, to the rounding error of the terms
    const double scale = 1e20*r;
    REQUIRE_THAT( d_dt(t_best), WithinAbs(0.0, 1e-8*scale) );
}
