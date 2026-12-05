#include <vector>
#include "bayes.h"
#include <RcppParallel.h>

// [[Rcpp::depends(RcppParallel)]]

// [[Rcpp::export(rng=false)]]
NumericMatrix calc_bayes_bisg(const IntegerVector S, const IntegerVector GX,
                              const NumericMatrix p_sr, const NumericMatrix p_gxr,
                              const NumericVector p_r) {
    int n_r = p_r.size();
    int n = S.size();
    NumericMatrix out(n, n_r);
    NumericVector sums(n);
    // do Bayes
    for (int j = 0; j < n_r; j++) {
        for (int i = 0; i < n; i++) {
            out(i, j) = p_sr(S[i] - 1, j) *  p_gxr(GX[i] - 1, j) * p_r[j];
            if (j == 0) {
                sums[i] = out(i, j);
            } else {
                sums[i] += out(i, j);
            }
        }
    }
    // normalize
    for (int i = 0; i < n_r; i++) {
        out(_, i) = out(_, i) / sums;
    }

    return out;
}

// Bayes' rule for a range of rows. The rows are independent of one another,
// and each entry is computed with the same operations as in a serial loop.
struct BayesWorker : public RcppParallel::Worker {
    const int *Y, *X;
    const double *lik, *prior;
    double *out, *sums;
    std::size_t N;
    int n_r, n_y;

    BayesWorker(const int *Y, const int *X, const double *lik, const double *prior,
                double *out, double *sums, std::size_t N, int n_r, int n_y)
        : Y(Y), X(X), lik(lik), prior(prior), out(out), sums(sums), N(N), n_r(n_r), n_y(n_y) {}

    void operator()(std::size_t begin, std::size_t end) {
        // do Bayes
        for (int j = 0; j < n_r; j++) {
            for (std::size_t i = begin; i < end; i++) {
                double v = lik[est_idx(j, Y[i] - 1, X[i] - 1, n_r, n_y)] * prior[i + N * (std::size_t) j];
                out[i + N * (std::size_t) j] = v;
                if (j == 0) {
                    sums[i] = v;
                } else {
                    sums[i] += v;
                }
            }
        }
        // normalize
        for (int j = 0; j < n_r; j++) {
            for (std::size_t i = begin; i < end; i++) {
                out[i + N * (std::size_t) j] = out[i + N * (std::size_t) j] / sums[i];
            }
        }
    }
};

// [[Rcpp::export(rng=false)]]
NumericMatrix calc_bayes(const Eigen::VectorXi Y, const Eigen::VectorXi X,
                         const Eigen::VectorXd lik,
                         const Eigen::Map<Eigen::MatrixXd> prior, int n_x, int n_y,
                         int threads=1) {
    int n_r = prior.cols();
    std::size_t N = Y.size();
    NumericMatrix out(N, n_r);
    std::vector<double> sums(N);
    BayesWorker w(Y.data(), X.data(), lik.data(), prior.data(), out.begin(), sums.data(),
                  N, n_r, n_y);
    if (threads > 1) {
        RcppParallel::parallelFor(0, N, w, 65536, threads);
    } else {
        w(0, N);
    }
    return out;
}
