#ifndef CRAM_HPP
#define CRAM_HPP

#include <array>
#include <complex>
#include <stdexcept>

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Sparse>

namespace nis{
    namespace core {
        namespace cram48 {

            using Prec_t = double;
            using Coeff_t = std::complex<Prec_t>;

            constexpr int N_COEFF = 24;

            // Coefficients for the 48th order
            // Can be found here: https://www.tandfonline.com/doi/epdf/10.13182/NSE15-26?needAccess=true
            // on page 317 - table A.XII
            constexpr std::array<Coeff_t, N_COEFF> THETA = {
                Coeff_t(-4.465731934165702e+1, 6.233225190695437e+1),
                Coeff_t(-5.284616241568964e+0, 4.057499381311059e+1),
                Coeff_t(-8.867715667624458e+0, 4.325515754166724e+1),
                Coeff_t(+3.493013124279215e+0, 3.281615453173585e+1),
                Coeff_t(+1.564102508858634e+1, 1.558061616372237e+1),
                Coeff_t(+1.742097597385893e+1, 1.076629305714420e+1),
                Coeff_t(-2.834466755180654e+1, 5.492841024648724e+1),
                Coeff_t(+1.661569367939544e+1, 1.316994930024688e+1),
                Coeff_t(+8.011836167974721e+0, 2.780232111309410e+1),
                Coeff_t(-2.056267541998229e+0, 3.794824788914354e+1),
                Coeff_t(+1.449208170441839e+1, 1.799988210051809e+1),
                Coeff_t(+1.853807176907916e+1, 5.974332563100539e+0),
                Coeff_t(+9.932562704505182e+0, 2.532823409972962e+1),
                Coeff_t(-2.244223871767187e+1, 5.179633600312162e+1),
                Coeff_t(+8.590014121680897e-1, 3.536456194294350e+1),
                Coeff_t(-1.286192925744479e+1, 4.600304902833652e+1),
                Coeff_t(+1.164596909542055e+1, 2.287153304140217e+1),
                Coeff_t(+1.806076684783089e+1, 8.368200580099821e+0),
                Coeff_t(+5.870672154659249e+0, 3.029700159040121e+1),
                Coeff_t(-3.542938819659747e+1, 5.834381701800013e+1),
                Coeff_t(+1.901323489060250e+1, 1.194282058271408e+0),
                Coeff_t(+1.885508331552577e+1, 3.583428564427879e+0),
                Coeff_t(-1.734689708174982e+1, 4.883941101108207e+1),
                Coeff_t(+1.316284237125190e+1, 2.042951874827759e+1)
            };

            constexpr std::array<Coeff_t, N_COEFF> ALPHA = {
                Coeff_t(+6.387380733878774e+2, -6.743912502859256e+2),
                Coeff_t(+1.909896179065730e+2, -3.973203432721332e+2),
                Coeff_t(+4.236195226571914e+2, -2.041233768918671e+3),
                Coeff_t(+4.645770595258726e+2, -1.652917287299683e+3),
                Coeff_t(+7.765163276752433e+2, -1.783617639907328e+4),
                Coeff_t(+1.907115136768522e+3, -5.887068595142284e+4),
                Coeff_t(+2.909892685603256e+3, -9.953255345514560e+3),
                Coeff_t(+1.944772206620450e+2, -1.427131226068449e+3),
                Coeff_t(+1.382799786972332e+5, -3.256885197214938e+6),
                Coeff_t(+5.628442079602433e+3, -2.924284515884309e+4),
                Coeff_t(+2.151681283794220e+2, -1.121774011188224e+3),
                Coeff_t(+1.324720240514420e+3, -6.370088443140973e+4),
                Coeff_t(+1.617548476343347e+4, -1.008798413156542e+6),
                Coeff_t(+1.112729040439685e+2, -8.837109731680418e+1),
                Coeff_t(+1.074624783191125e+2, -1.457246116408180e+2),
                Coeff_t(+8.835727765158191e+1, -6.388286188419360e+1),
                Coeff_t(+9.354078136054179e+1, -2.195424319460237e+2),
                Coeff_t(+9.418142823531573e+1, -6.719055740098035e+2),
                Coeff_t(+1.040012390717851e+2, -1.693747595553868e+2),
                Coeff_t(+6.861882624343235e+1, -1.177598523430493e+1),
                Coeff_t(+8.766654491283722e+1, -4.596464999363902e+3),
                Coeff_t(+1.056007619389650e+2, -1.738294585524067e+3),
                Coeff_t(+7.738987569039419e+1, -4.311715386228984e+1),
                Coeff_t(+1.041366366475571e+2, -2.777743732451969e+2)
            };

            constexpr Prec_t ALPHA_0 = 2.258038182743983e-47;

            // a diagonal entry is the pivot if it is at least this fraction of the largest entry in its column
            constexpr Prec_t DIAGONAL_PIVOT_THRESHOLD = 1e-3;

            using Matrix = Eigen::SparseMatrix<Coeff_t>;
            using LU = Eigen::SparseLU<Matrix, Eigen::COLAMDOrdering<int>>;

            // Solves n(t) = exp(M^T dt) n0 and calls visit(i, lu, x) for each pole i after its solve, with the LU
            // factorisation of (A - theta_i I) and x = (A - theta_i I)^-1 n_{i-1}. The factorisation is only valid
            // during the call. The derivatives of the solution (uncertainty/linear_forward.cpp) use this, so they use exactly
            // the same factorisations as the solution.
            template<typename T, typename Visitor>
            Eigen::VectorX<T> solve_visiting(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0, double dt,
                                             Visitor&& visit){
                if((mat.rows() != mat.cols()) || (mat.rows() != n0.size())){
                    throw std::invalid_argument("CRAM48: the matrix must be square, with the same size as the inventory.\n");
                }
                // the matrix is (parent, daughter), the solver needs (daughter, parent)
                const Matrix A_complex = (mat.transpose()*dt).template cast<Coeff_t>();
                Matrix I(mat.rows(), mat.cols());
                I.setIdentity();

                LU lu_solver;
                // Use the diagonal as the pivot. Atoms only go from a parent to its daughters, so in the
                // column of a nuclide (A - theta*I) the diagonal is |lambda*dt + theta| and each other
                // entry is at most lambda*dt. The diagonal is always at least ~0.8 of the largest entry,
                // so it is a stable pivot. With the default partial pivoting a row of a very short-lived
                // nuclide (lambda*dt up to ~1e17) can be swapped in, which mixes chains that are not
                // connected, and the rounding noise of a large inventory then goes into a small one
                // (for example As75m, a few atoms, next to 6e21 atoms of As75). That made the result
                // change with the order of the nuclides and with small changes of dt.
                lu_solver.setPivotThreshold(DIAGONAL_PIVOT_THRESHOLD);

                Eigen::VectorX<T> nt = n0*ALPHA_0;
                // See page 4 of https://www.osti.gov/servlets/purl/1362192
                // for implementation
                for(int i=0;i<N_COEFF;++i){
                    Matrix A_prime = A_complex - I*THETA[i];
                    A_prime.makeCompressed();
                    // A - theta*I has the same pattern for all the poles, so the
                    // ordering (analyzePattern) is done one time only
                    if(i == 0){
                        lu_solver.analyzePattern(A_prime);
                    }
                    lu_solver.factorize(A_prime);
                    if(lu_solver.info() != Eigen::ComputationInfo::Success) {
                        throw std::runtime_error("CRAM48: the sparse LU decomposition failed: " + lu_solver.lastErrorMessage());
                    }
                    const Eigen::VectorX<Coeff_t> x = lu_solver.solve(nt.template cast<Coeff_t>().eval());
                    nt += 2.0*(ALPHA[i]*x).real();
                    visit(i, static_cast<const LU&>(lu_solver), x);
                }

                return nt;
            }

            template<typename T=double>
            Eigen::VectorX<T> solve(const Eigen::SparseMatrix<T>& mat, const Eigen::VectorX<T>& n0, double dt){
                return solve_visiting(mat, n0, dt, [](int, const LU&, const Eigen::VectorX<Coeff_t>&){});
            }

        }
    }
}

#endif //CRAM_HPP