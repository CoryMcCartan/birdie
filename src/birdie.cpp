#include <algorithm>
#include <cmath>
#include <vector>
#include "birdie.h"
#include <RcppParallel.h>

// [[Rcpp::depends(RcppParallel)]]

// In the EM and MAP routines below, the matrix of race probabilities is
// accessed in place through an Eigen::Map rather than copied on each call.
// With `threads` greater than 1, the routines are run in parallel with
// RcppParallel; with the default of 1, they are run serially.
//
// The results are identical to those of a serial loop over the rows for any
// number of threads. Row i adds pr_i = curr[idx + k] * p_rxs(i, k) / s_i,
// where s_i is the sum over k, to entry (k, Y[i], X[i]) of `post` and to
// entry (k, X[i]) of `sums`. Each entry therefore receives terms from a single
// column k. The rows are processed in blocks. Within a block, the normalizer
// s_i of each row is first computed with the same Eigen sum as in the serial
// code, in parallel over rows. The terms are then added in parallel over
// columns, with the rows of each column added in row order. Each entry is
// thus computed with the same operations, in the same order, as in the
// serial loop.

// Only the N x n_r matrix is mapped. The other inputs are small and are passed
// by value as before, which also converts doubles passed as integer vectors.
typedef Eigen::Map<Eigen::MatrixXd> MapMat;

static const std::size_t EM_BLOCK = 65536;

// accumulators for each column k: the n_y * n_x entries of `post` (at index
// y + n_y * x), followed by the n_x entries of `sums`
typedef std::vector<std::vector<double>> ColAcc;

static ColAcc acc_init(const VectorXd &post, const MatrixXd &sums,
                       int n_r, int n_y, int n_x) {
    ColAcc acc(n_r, std::vector<double>((std::size_t) n_y * n_x + n_x));
    for (int k = 0; k < n_r; k++) {
        for (int x = 0; x < n_x; x++) {
            for (int y = 0; y < n_y; y++) {
                acc[k][y + n_y * x] = post[est_idx(k, y, x, n_r, n_y)];
            }
            acc[k][(std::size_t) n_y * n_x + x] = sums(k, x);
        }
    }
    return acc;
}

static void acc_store(const ColAcc &acc, VectorXd &post, MatrixXd &sums,
                      int n_r, int n_y, int n_x) {
    for (int k = 0; k < n_r; k++) {
        for (int x = 0; x < n_x; x++) {
            for (int y = 0; y < n_y; y++) {
                post[est_idx(k, y, x, n_r, n_y)] = acc[k][y + n_y * x];
            }
            sums(k, x) = acc[k][(std::size_t) n_y * n_x + x];
        }
    }
}

static void init_prior(const MatrixXd &prior_yr, int n_r, int n_y, int n_x,
                       VectorXd &post, MatrixXd &sums) {
    VectorXd prior_sum = prior_yr.colwise().sum().array() - n_y;
    for (int i = 0; i < n_x; i++) {
        sums.col(i) = prior_sum;
        for (int j = 0; j < n_y; j++) {
            for (int k = 0; k < n_r; k++) {
                post[est_idx(k, j, i, n_r, n_y)] = prior_yr(j, k) - 1.0; // -1 to help with the mode later
            }
        }
    }
}

static void normalize_post(VectorXd &post, const MatrixXd &sums,
                           int n_r, int n_y, int n_x) {
    for (int i = 0; i < n_x; i++) {
        for (int j = 0; j < n_y; j++) {
            post.segment(est_col(j, i, n_r, n_y), n_r).array() /= sums.col(i).array();
        }
    }
}

// normalizers of the rows in one block (with curr == nullptr, as in the MAP
// estimate, there is no Bayes step and s is not used)
struct EmRowWorker : public RcppParallel::Worker {
    const double *curr, *P;
    const int *Y, *X;
    std::size_t N, off;
    int n_r, n_y;
    double *s;
    int *q;

    EmRowWorker(const double *curr, const double *P, const int *Y, const int *X,
                std::size_t N, std::size_t off, int n_r, int n_y, double *s, int *q)
        : curr(curr), P(P), Y(Y), X(X), N(N), off(off), n_r(n_r), n_y(n_y), s(s), q(q) {}

    void operator()(std::size_t begin, std::size_t end) {
        VectorXd pr_i(n_r);
        for (std::size_t t = begin; t < end; t++) {
            std::size_t i = off + t;
            int idx = est_col(Y[i] - 1, X[i] - 1, n_r, n_y);
            q[t] = idx;
            if (curr != nullptr) {
                for (int k = 0; k < n_r; k++) {
                    pr_i[k] = curr[idx + k] * P[i + N * (std::size_t) k];
                }
                s[t] = pr_i.sum();
            }
        }
    }
};

// terms of the rows in one block, added column by column
struct EmColWorker : public RcppParallel::Worker {
    const double *curr, *P, *wt;
    const int *X;
    std::size_t N, off, len;
    int n_r, n_y, n_x;
    const double *s;
    const int *q;
    ColAcc &acc;

    EmColWorker(const double *curr, const double *P, const double *wt, const int *X,
                std::size_t N, std::size_t off, std::size_t len, int n_r, int n_y, int n_x,
                const double *s, const int *q, ColAcc &acc)
        : curr(curr), P(P), wt(wt), X(X), N(N), off(off), len(len),
          n_r(n_r), n_y(n_y), n_x(n_x), s(s), q(q), acc(acc) {}

    void operator()(std::size_t begin, std::size_t end) {
        for (std::size_t k = begin; k < end; k++) {
            double *a = acc[k].data();
            double *sm = a + (std::size_t) n_y * n_x;
            const double *pk = P + N * k + off;
            for (std::size_t t = 0; t < len; t++) {
                int idx = q[t];
                double v;
                if (curr != nullptr) {
                    v = curr[idx + k] * pk[t];
                    v = v / s[t];
                    if (wt != nullptr) v = v * wt[off + t];
                } else {
                    v = pk[t];
                }
                a[idx / n_r] += v;
                sm[X[off + t] - 1] += v;
            }
        }
    }
};

// run a worker over [begin, end), in parallel when threads > 1
template <class W>
static void run_rows(std::size_t begin, std::size_t end, W &worker,
                     std::size_t grain, int threads) {
    if (threads > 1) {
        RcppParallel::parallelFor(begin, end, worker, grain, threads);
    } else {
        worker(begin, end);
    }
}

// add the terms of all rows to post and sums
static void em_accumulate(const double *curr, const double *wt,
                          const VectorXi &Y, const VectorXi &X, const MapMat &p_rxs,
                          int n_y, int n_x, VectorXd &post, MatrixXd &sums,
                          int threads) {
    const std::size_t N = Y.size();
    const int n_r = p_rxs.cols();
    ColAcc acc = acc_init(post, sums, n_r, n_y, n_x);
    const std::size_t B = std::min(EM_BLOCK, N);
    std::vector<double> s(B);
    std::vector<int> q(B);
    for (std::size_t off = 0; off < N; off += B) {
        std::size_t len = std::min(B, N - off);
        EmRowWorker rows(curr, p_rxs.data(), Y.data(), X.data(), N, off, n_r, n_y,
                         s.data(), q.data());
        run_rows(0, len, rows, 4096, threads);
        EmColWorker cols(curr, p_rxs.data(), wt, X.data(), N, off, len, n_r, n_y, n_x,
                         s.data(), q.data(), acc);
        run_rows(0, n_r, cols, 1, threads);
    }
    acc_store(acc, post, sums, n_r, n_y, n_x);
}

// MAP estimate of Dirichlet-Multinomial posterior by X
// Works on a 3D array represented as a long vector (see `birdie_types.h` for indexing fns)
// [[Rcpp::export(rng=false)]]
Eigen::VectorXd dirichlet_map(
        const Eigen::VectorXi Y, const Eigen::VectorXi X,
        const Eigen::Map<Eigen::MatrixXd> p_rxs, const Eigen::MatrixXd prior_yr,
        int n_x, int threads=1) {
    const int n_y = prior_yr.rows();
    const int n_r = p_rxs.cols();

    VectorXd post(n_x * n_y * n_r);
    MatrixXd sums(n_r, n_x);
    init_prior(prior_yr, n_r, n_y, n_x, post, sums);
    em_accumulate(nullptr, nullptr, Y, X, p_rxs, n_y, n_x, post, sums, threads);
    normalize_post(post, sums, n_r, n_y, n_x);

    return post;
}

// combined calc_bayes + dirichlet_map (doesn't store intermediate p_ryxs matrix)
// input (Y|R) tables in `curr`
// if `sum_only` is true, returns aggregated data rather than Dirichlet mode
// [[Rcpp::export(rng=false)]]
Eigen::VectorXd em_dirichlet(
        const Eigen::VectorXd curr,
        const Eigen::VectorXi Y, const Eigen::VectorXi X,
        const Eigen::Map<Eigen::MatrixXd> p_rxs, const Eigen::MatrixXd prior_yr,
        int n_x, bool sum_only=false, int threads=1) {
    const int n_y = prior_yr.rows();
    const int n_r = p_rxs.cols();

    // initialize output with prior
    VectorXd post(n_x * n_y * n_r);
    MatrixXd sums(n_r, n_x);
    if (sum_only) {
        post = VectorXd::Zero(n_x * n_y * n_r);
        sums = MatrixXd::Zero(n_r, n_x);
    } else {
        init_prior(prior_yr, n_r, n_y, n_x, post, sums);
    }

    // do Bayes and sum
    em_accumulate(curr.data(), nullptr, Y, X, p_rxs, n_y, n_x, post, sums, threads);

    // convert to MLE
    if (!sum_only) {
        normalize_post(post, sums, n_r, n_y, n_x);
    }

    return post;
}

// weighted version
// [[Rcpp::export(rng=false)]]
Eigen::VectorXd em_dirichlet_wt(
        const Eigen::VectorXd curr,
        const Eigen::VectorXi Y, const Eigen::VectorXi X,
        const Eigen::VectorXd wt,
        const Eigen::Map<Eigen::MatrixXd> p_rxs, const Eigen::MatrixXd prior_yr,
        int n_x, int threads=1) {
    const int n_y = prior_yr.rows();
    const int n_r = p_rxs.cols();

    // initialize output with prior
    VectorXd post(n_x * n_y * n_r);
    MatrixXd sums(n_r, n_x);
    init_prior(prior_yr, n_r, n_y, n_x, post, sums);

    // do Bayes and sum
    em_accumulate(curr.data(), wt.data(), Y, X, p_rxs, n_y, n_x, post, sums, threads);

    normalize_post(post, sums, n_r, n_y, n_x);

    return post;
}

// Gibbs helper
// [[Rcpp::export(rng=false)]]
Eigen::VectorXd gibbs_dir_step(
        const Eigen::VectorXi Y, const Eigen::VectorXi X,
        const Eigen::VectorXd wt,
        const Eigen::MatrixXd p_ryxs, const Eigen::MatrixXd prior_yr, int n_x) {
    const int N = Y.size();
    const int n_y = prior_yr.rows();
    const int n_r = p_ryxs.cols();

    // initialize output with prior
    VectorXd post(n_x * n_y * n_r);
    VectorXd prior_sum = prior_yr.colwise().sum().array() - n_y;
    for (int i = 0; i < n_x; i++) {
        for (int j = 0; j < n_y; j++) {
            for (int k = 0; k < n_r; k++) {
                post[est_idx(k, j, i, n_r, n_y)] = prior_yr(j, k);
            }
        }
    }

    // do Bayes, sample race
    VectorXd pr_i(n_r);
    VectorXd u = as<VectorXd>(runif(N));
    for (int i = 0; i < N; i++) {
        int R_i = rcatp(p_ryxs.row(i), u[i]) - 1;

        int idx = est_idx(R_i, Y[i] - 1, X[i] - 1, n_r, n_y);
        post[idx] += wt[i];
    }

    // sample posterior
    MatrixXd sums(n_r, n_x);
    for (int i = 0; i < n_x; i++) {
        sums.col(i).setZero();
        for (int j = 0; j < n_y; j++) {
            for (int k = 0; k < n_r; k++) {
                double shape = post[est_idx(k, j, i, n_r, n_y)];
                double draw = R::rgamma(shape, 1);
                post[est_idx(k, j, i, n_r, n_y)] = draw;
                sums(k, i) += draw;
            }
        }
    }

    // normalize
    for (int i = 0; i < n_x; i++) {
        for (int j = 0; j < n_y; j++) {
            post.segment(est_col(j, i, n_r, n_y), n_r).array() /= sums.col(i).array();
        }
    }

    return post;
}

// multiplication helper
// [[Rcpp::export(rng=false)]]
Eigen::VectorXd resid_mult(const Eigen::VectorXd m_coef, const Eigen::VectorXi idxs,
                           const Eigen::MatrixXd r_probs, int k, int n_k) {
    int N = r_probs.rows();
    int n_r = r_probs.cols();
    Eigen::VectorXd out(N);

    k--; // to zero-index
    for (int i = 0; i < N; i++) {
        out[i] = 0;
        for (int j = 0; j < n_r; j++) {
            int idx = k + n_k * (j + n_r * (idxs[i] - 1));
            out[i] += m_coef[idx] * r_probs(i, j);
        }
    }

    return out;
}

// [[Rcpp::export(rng=false)]]
Eigen::MatrixXd safeexpoffset(const Eigen::MatrixXd Y) {
    int N = Y.rows();
    int nc = Y.cols();
    Eigen::MatrixXd out(N, nc);

    for (int i = 0; i < N; i++) {
        double max = Y(i, 0);
        for (int j = 1; j < nc; j++) {
            if (Y(i, j) > max) max = Y(i, j);
        }
        for (int j = 0; j < nc; j++) {
            out(i, j) = Y(i, j) - max;
        }
    }

    return out;
}
