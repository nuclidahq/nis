// Each test here keeps a simple (slower) reference version of an algorithm of NIS, and checks that
// NIS gives exactly the same result (bit for bit) on many random or exhaustive inputs. The one exception is
// CRAM48: there the compiler can round the two versions in a different way, so it allows rounding noise.
// The references are the versions of the code before they were made faster. If you change one of
// the algorithms on purpose, change its reference too, and say why in the commit.
// No nuclear data is needed.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Sparse>

#include "nis/cram.hpp"
#include "nis/model.hpp"
#include "nis/nuclides.hpp"
#include "nis/solver.hpp"
#include "nis/spectrum.hpp"
#include "nis/util.hpp"
#include "nis/zai.hpp"
#include "nis/data/decay.hpp"
#include "nis/io/helpers.hpp"

using namespace nis;

namespace reference {

    // CRAM48 with a full LU decomposition (analyzePattern and factorize) for each pole
    Eigen::VectorXd cram48(const Eigen::SparseMatrix<double>& mat, const Eigen::VectorXd& n0, double dt){
        using C = core::cram48::Coeff_t;
        const Eigen::SparseMatrix<C> A_complex = (mat.transpose()*dt).cast<C>();
        Eigen::SparseMatrix<C> I(mat.rows(), mat.cols());
        I.setIdentity();
        Eigen::SparseLU<Eigen::SparseMatrix<C>, Eigen::COLAMDOrdering<int>> lu;
        lu.setPivotThreshold(core::cram48::DIAGONAL_PIVOT_THRESHOLD);
        Eigen::VectorXd nt = n0*core::cram48::ALPHA_0;
        Eigen::VectorX<C> nt_c = nt*C(1, 0);
        for(int i=0; i<core::cram48::N_COEFF; ++i){
            Eigen::SparseMatrix<C> A_prime = A_complex - I*core::cram48::THETA[i];
            A_prime.makeCompressed();
            lu.compute(A_prime);
            REQUIRE( lu.info() == Eigen::ComputationInfo::Success );
            const Eigen::VectorX<C> x = lu.solve(nt_c);
            nt += 2.0*(core::cram48::ALPHA[i]*x).real();
            nt_c = nt*C(1, 0);
        }
        return nt;
    }

    // the inventory of a vector: the name of each index from the inverted ZAI_MAP
    std::map<std::string, double> inventory_from_vector(const Eigen::VectorXd& vec, double threshold=0.0){
        std::map<std::string, double> inv;
        const auto reversed = util::invert_map<int, int>(data::ZAI_MAP);
        for(int i=0; i<vec.size(); ++i){
            // the index with no ZAI is the sink
            const std::string name = (reversed.count(i) == 0) ? "SINK" : zai::get_name_from(reversed.at(i));
            if(vec(i) > threshold){
                inv.insert(std::make_pair(name, vec(i)));
            }
        }
        return inv;
    }

    // the steps, with the inventory made a map of names and then a vector again between the steps
    std::vector<core::ModelResult<double>> compute_steps(const core::BasicModel<double>& model,
                                                         const Eigen::SparseMatrix<double>& decay_mat,
                                                         const Eigen::SparseMatrix<double>& reaction_mat,
                                                         double spectrum_total,
                                                         const solver::solver_func<double>& solver){
        std::vector<core::ModelResult<double>> results;
        std::map<std::string, double> nuclides = model.nuclides;
        for(const auto& step: solver::time_steps(model)){
            const double scale = solver::flux_scale(step, spectrum_total);
            const Eigen::SparseMatrix<double> mat = ((reaction_mat.size() > 0) && (scale > 0.0))
                ? Eigen::SparseMatrix<double>(decay_mat + reaction_mat*scale) : decay_mat;
            const Eigen::VectorXd n0 = io::helpers::vector_from_inventory<double>(nuclides);
            const Eigen::VectorXd nt = solver::solve_reachable<double>(mat, n0, step.dt, solver);
            results.push_back(core::ModelResult<double>{inventory_from_vector(nt)});
            nuclides = results.back().nuclides;
        }
        return results;
    }

    // the overlap of two edges from the sorted list of their 4 points
    std::tuple<bool, double, double> overlap(const core::Edge<double>& e1, const core::Edge<double>& e2){
        std::vector<std::pair<double, bool>> points = {
            {e1.lower(), true}, {e1.upper(), false}, {e2.lower(), true}, {e2.upper(), false}};
        std::sort(points.begin(), points.end(), [](const auto& a, const auto& b){ return a.first < b.first; });
        const bool has = points[1].second && !points[2].second && (points[1].first != points[2].first);
        return {has, points[1].first, points[2].first};
    }

    // the decay modes of an RTYP written as text: the integer part, then each digit of the
    // fraction until the first 0 (all of 1 to 9 are decay modes)
    std::vector<int> rtypes(const std::string& text){
        const auto dot = text.find('.');
        std::vector<int> modes{std::stoi(text.substr(0, dot))};
        for(std::size_t i = dot + 1; i < text.size() && text[i] != '0'; ++i){
            modes.push_back(text[i] - '0');
        }
        return modes;
    }
}

namespace {

    // a random parent -> daughter matrix of size n, like a decay matrix:
    // mat(p, p) = -lambda, mat(p, d) = br*lambda. A fraction 'unstable' of the nuclides decay.
    Eigen::SparseMatrix<double> random_matrix(std::mt19937_64& rng, int n, double unstable,
                                              double log_lmin, double log_lmax, int sink=-1){
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::uniform_int_distribution<int> pick(0, n-1);
        std::vector<Eigen::Triplet<double>> t;
        for(int p=0; p<n; ++p){
            if((p == sink) || (u(rng) > unstable)){
                continue;
            }
            const double lambda = std::pow(10.0, log_lmin + (log_lmax - log_lmin)*u(rng));
            t.emplace_back(p, p, -lambda);
            const int nd = 1 + pick(rng) % 3;
            double left = 1.0;
            for(int k=0; k<nd; ++k){
                const int d = ((sink >= 0) && (u(rng) < 0.05)) ? sink : pick(rng);
                if(d == p){
                    continue;
                }
                const double br = (k == nd-1) ? left : left*u(rng);
                left -= br;
                t.emplace_back(p, d, br*lambda);
            }
        }
        Eigen::SparseMatrix<double> m(n, n);
        m.setFromTriplets(t.begin(), t.end());
        return m;
    }

    const solver::solver_func<double> cram = &core::cram48::solve<double>;
}

TEST_CASE( "CRAM48 is the same as with a full LU decomposition for each pole", "[reference][cram]" ) {
    std::mt19937_64 rng(20261201);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for(int trial=0; trial<30; ++trial){
        const int n = 2 + static_cast<int>(u(rng)*150);
        const auto mat = random_matrix(rng, n, 0.7, -20, 8);
        Eigen::VectorXd n0 = Eigen::VectorXd::Zero(n);
        for(int i=0; i<n; ++i){
            if(u(rng) < 0.3){
                n0(i) = std::pow(10.0, 30*u(rng));
            }
        }
        n0(0) = 1e24;
        for(double dt: {1e-6, 1.0, 3600.0, 3.15e7, 3.15e12}){
            const Eigen::VectorXd expected = reference::cram48(mat, n0, dt);
            const Eigen::VectorXd result = core::cram48::solve<double>(mat, n0, dt);
            REQUIRE( result.size() == expected.size() );
            // the same algebra, but the compiler can order the floating point operations of the two versions
            // in a different way (seen on CI), so allow rounding noise: a relative 1e-12, or 1e-14 of the
            // largest value (CRAM48 puts noise of ~1e-16 of the largest value into the small ones)
            const double floor = 1e-14*expected.cwiseAbs().maxCoeff();
            for(int i=0; i<n; ++i){
                INFO( "trial " << trial << ", dt " << dt << ", index " << i );
                REQUIRE( std::abs(result(i) - expected(i)) <= std::max(1e-12*std::abs(expected(i)), floor) );
            }
        }
    }
}

TEST_CASE( "inventory_from_vector is the same as with the inverted ZAI map", "[reference][inventory]" ) {
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for(int trial=0; trial<5; ++trial){
        Eigen::VectorXd vec(data::ZAI_SIZE);
        for(int i=0; i<vec.size(); ++i){
            const double r = u(rng);
            vec(i) = (r < 0.3) ? 0.0 : (r < 0.5 ? -u(rng) : (r < 0.51 ? std::nan("") : std::pow(10.0, 30*u(rng) - 5)));
        }
        for(double threshold: {0.0, 1.0, 1e10}){
            REQUIRE( io::helpers::inventory_from_vector<double>(vec, threshold) == reference::inventory_from_vector(vec, threshold) );
        }
    }
}

TEST_CASE( "compute_steps is the same as with the inventory made a map between the steps", "[reference][steps]" ) {
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for(int trial=0; trial<4; ++trial){
        // few unstable nuclides, so the chains (and the solves) are small
        const auto decay = random_matrix(rng, data::ZAI_SIZE, 0.03, -15, 2, data::SINK_INDEX);
        const auto reactions = random_matrix(rng, data::ZAI_SIZE, 0.03, -12, -7, data::SINK_INDEX);
        core::BasicModel<double> model;
        for(int k=0; k<10; ++k){
            const int index = static_cast<int>(u(rng)*data::MAX_SIZE);
            model.nuclides[zai::get_name_from(data::ALL_ZAIS[index])] = std::pow(10.0, 25*u(rng));
        }
        model.dt = 100.0;
        model.steps = {
            core::TimeStep<double>{1000.0, std::nullopt},
            core::TimeStep<double>{3600.0, 1e14},
            core::TimeStep<double>{3600.0, 1e14},
            core::TimeStep<double>{86400.0, 0.0},
            core::TimeStep<double>{1e7, 0.0},
            core::TimeStep<double>{60.0, 5e13},
        };
        // CRAM can give small negative values, this solver makes some on purpose (and a NaN),
        // so the test checks what is done with them between the steps
        const solver::solver_func<double> noisy = [](const Eigen::SparseMatrix<double>& m, const Eigen::VectorXd& n0, double dt){
            Eigen::VectorXd nt = core::cram48::solve<double>(m, n0, dt);
            for(int i=0; i<nt.size(); i+=3){
                nt(i) = -1e-3*std::abs(nt(i)) - 1.0;
            }
            if(nt.size() > 1){
                nt(1) = std::nan("");
            }
            return nt;
        };
        const Eigen::SparseMatrix<double> none;
        for(const auto* mat: {&reactions, &none}){
            for(const auto& solve: {cram, noisy}){
                const auto results = solver::compute_steps<double>(model, decay, *mat, 2.0e10, solve);
                const auto expected = reference::compute_steps(model, decay, *mat, 2.0e10, solve);
                REQUIRE( results.size() == expected.size() );
                for(std::size_t s=0; s<results.size(); ++s){
                    REQUIRE( results[s].nuclides == expected[s].nuclides );
                }
            }
        }
    }
}

TEST_CASE( "get_overlap is the same as with the sorted points, for all the edges on a grid", "[reference][spectrum]" ) {
    // all the edges with bounds on a grid, with zero width edges and edges that touch
    std::vector<core::Edge<double>> edges;
    for(int a=0; a<=8; ++a){
        for(int b=a; b<=8; ++b){
            edges.emplace_back(0.5*a, 0.5*b);
        }
    }
    for(const auto& e1: edges){
        for(const auto& e2: edges){
            const auto result = core::get_overlap<double>(e1, e2);
            const auto expected = reference::overlap(e1, e2);
            REQUIRE( std::get<0>(result) == std::get<0>(expected) );
            REQUIRE( std::get<1>(result).lower() == std::get<1>(expected) );
            REQUIRE( std::get<1>(result).upper() == std::get<2>(expected) );
        }
    }
}

TEST_CASE( "expand_rtypes is the same as the digits of the RTYP as text", "[reference][decay]" ) {
    // all the RTYP of up to 5 decimals with no 0 in the fraction, as in the ENDF files (1.5, 1.55, 4.1, ...)
    std::vector<std::string> fractions{""};
    for(int length=1; length<=5; ++length){
        std::vector<std::string> longer;
        for(const auto& f: fractions){
            if(static_cast<int>(f.size()) == length-1){
                for(char d='1'; d<='9'; ++d){
                    longer.push_back(f + d);
                }
            }
        }
        fractions.insert(fractions.end(), longer.begin(), longer.end());
    }
    REQUIRE( fractions.size() == 1 + 9 + 81 + 729 + 6561 + 59049 );
    for(int initial=1; initial<=9; ++initial){
        for(const auto& f: fractions){
            const std::string text = std::to_string(initial) + "." + f;
            const auto result = data::expand_rtypes(std::stod(text));
            if(result != reference::rtypes(text)){
                FAIL( "expand_rtypes(" << text << ")" );
            }
        }
    }
}
