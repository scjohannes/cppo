#ifndef CPPO_LINALG_H
#define CPPO_LINALG_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

namespace cppo {

// Scale-invariant correlation-matrix spectral floor (continuous trigger)
inline constexpr double kCorrEvFloor = 1e-12;

// Symmetric eigendecomposition A = Q * diag(evals) * Q^T
// Input A is n x n symmetric stored column-major: A[i + n * j].
// Output evals has length n (sorted ascending); evecs is n x n column-major
// whose k-th column is the unit eigenvector for evals[k].
inline void sym_eigen(const std::vector<double>& A,
                      int n,
                      std::vector<double>& evals,
                      std::vector<double>& evecs) {
  evals.assign(static_cast<std::size_t>(n), 0.0);
  evecs.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
  if (n <= 0) {
    return;
  }
  if (n == 1) {
    evals[0] = A[0];
    evecs[0] = 1.0;
    return;
  }

  const std::size_t N = static_cast<std::size_t>(n);
  // Symmetrize into evecs (working array z)
  for (int j = 0; j < n; ++j) {
    for (int i = j; i < n; ++i) {
      const double v =
          0.5 * (A[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] +
                 A[static_cast<std::size_t>(j) + N * static_cast<std::size_t>(i)]);
      evecs[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] = v;
      evecs[static_cast<std::size_t>(j) + N * static_cast<std::size_t>(i)] = v;
    }
  }

  std::vector<double>& d = evals;
  std::vector<double> e(N, 0.0);
  auto Z = [&](int r, int c) -> double& {
    return evecs[static_cast<std::size_t>(r) + N * static_cast<std::size_t>(c)];
  };

  // Householder tridiagonalization (EISPACK tred2)
  for (int i = n - 1; i >= 1; --i) {
    const int l = i - 1;
    double h = 0.0;
    double scale = 0.0;
    if (l > 0) {
      for (int k = 0; k <= l; ++k) {
        scale += std::abs(Z(i, k));
      }
      if (scale == 0.0) {
        e[static_cast<std::size_t>(i)] = Z(i, l);
      } else {
        for (int k = 0; k <= l; ++k) {
          Z(i, k) /= scale;
          h += Z(i, k) * Z(i, k);
        }
        double f = Z(i, l);
        double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
        e[static_cast<std::size_t>(i)] = scale * g;
        h -= f * g;
        Z(i, l) = f - g;
        f = 0.0;
        for (int j = 0; j <= l; ++j) {
          Z(j, i) = Z(i, j) / h;
          g = 0.0;
          for (int k = 0; k <= j; ++k) {
            g += Z(j, k) * Z(i, k);
          }
          for (int k = j + 1; k <= l; ++k) {
            g += Z(k, j) * Z(i, k);
          }
          e[static_cast<std::size_t>(j)] = g / h;
          f += e[static_cast<std::size_t>(j)] * Z(i, j);
        }
        const double hh = f / (h + h);
        for (int j = 0; j <= l; ++j) {
          f = Z(i, j);
          g = e[static_cast<std::size_t>(j)] - hh * f;
          e[static_cast<std::size_t>(j)] = g;
          for (int k = 0; k <= j; ++k) {
            Z(j, k) -= (f * e[static_cast<std::size_t>(k)] + g * Z(i, k));
          }
        }
      }
    } else {
      e[static_cast<std::size_t>(i)] = Z(i, l);
    }
    d[static_cast<std::size_t>(i)] = h;
  }

  d[0] = 0.0;
  e[0] = 0.0;

  // Accumulate orthogonal transformation matrix Q
  for (int i = 0; i < n; ++i) {
    const int l = i - 1;
    if (d[static_cast<std::size_t>(i)] != 0.0) {
      for (int j = 0; j <= l; ++j) {
        double g = 0.0;
        for (int k = 0; k <= l; ++k) {
          g += Z(i, k) * Z(k, j);
        }
        for (int k = 0; k <= l; ++k) {
          Z(k, j) -= g * Z(k, i);
        }
      }
    }
    d[static_cast<std::size_t>(i)] = Z(i, i);
    Z(i, i) = 1.0;
    for (int j = 0; j <= l; ++j) {
      Z(j, i) = 0.0;
      Z(i, j) = 0.0;
    }
  }

  // Implicit QL algorithm with Wilkinson shifts (EISPACK tql2)
  for (int i = 1; i < n; ++i) {
    e[static_cast<std::size_t>(i - 1)] = e[static_cast<std::size_t>(i)];
  }
  e[N - 1] = 0.0;

  const double eps = std::numeric_limits<double>::epsilon();
  for (int l = 0; l < n; ++l) {
    int iter = 0;
    while (true) {
      int m = l;
      for (; m < n - 1; ++m) {
        const double dd =
            std::abs(d[static_cast<std::size_t>(m)]) +
            std::abs(d[static_cast<std::size_t>(m + 1)]);
        if (std::abs(e[static_cast<std::size_t>(m)]) <= eps * dd) {
          break;
        }
      }
      if (m == l) {
        break;
      }
      if (++iter > 80) {
        break;
      }

      double g = (d[static_cast<std::size_t>(l + 1)] - d[static_cast<std::size_t>(l)]) /
                 (2.0 * e[static_cast<std::size_t>(l)]);
      double r = std::hypot(g, 1.0);
      g = d[static_cast<std::size_t>(m)] - d[static_cast<std::size_t>(l)] +
          e[static_cast<std::size_t>(l)] / (g + std::copysign(r, g));
      double s = 1.0;
      double c = 1.0;
      double p = 0.0;
      bool broke_zero = false;

      for (int i = m - 1; i >= l; --i) {
        const double f = s * e[static_cast<std::size_t>(i)];
        const double b = c * e[static_cast<std::size_t>(i)];
        r = std::hypot(f, g);
        e[static_cast<std::size_t>(i + 1)] = r;
        if (r == 0.0) {
          d[static_cast<std::size_t>(i + 1)] -= p;
          e[static_cast<std::size_t>(m)] = 0.0;
          broke_zero = true;
          break;
        }
        s = f / r;
        c = g / r;
        g = d[static_cast<std::size_t>(i + 1)] - p;
        r = (d[static_cast<std::size_t>(i)] - g) * s + 2.0 * c * b;
        p = s * r;
        d[static_cast<std::size_t>(i + 1)] = g + p;
        g = c * r - b;
        for (int k = 0; k < n; ++k) {
          const double zk1 = Z(k, i + 1);
          const double zki = Z(k, i);
          Z(k, i + 1) = s * zki + c * zk1;
          Z(k, i) = c * zki - s * zk1;
        }
      }
      if (broke_zero) {
        continue;
      }
      d[static_cast<std::size_t>(l)] -= p;
      e[static_cast<std::size_t>(l)] = g;
      e[static_cast<std::size_t>(m)] = 0.0;
    }
  }

  // Sort eigenvalues ascending and permute eigenvectors
  std::vector<int> perm(N);
  std::iota(perm.begin(), perm.end(), 0);
  std::sort(perm.begin(), perm.end(), [&](int a, int b) {
    return d[static_cast<std::size_t>(a)] < d[static_cast<std::size_t>(b)];
  });

  std::vector<double> d_sorted(N);
  std::vector<double> z_sorted(N * N);
  for (int j = 0; j < n; ++j) {
    const int src = perm[static_cast<std::size_t>(j)];
    d_sorted[static_cast<std::size_t>(j)] = d[static_cast<std::size_t>(src)];
    for (int i = 0; i < n; ++i) {
      z_sorted[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] =
          Z(i, src);
    }
  }
  d.swap(d_sorted);
  evecs.swap(z_sorted);
}

// Correlation-equilibrated spectral decomposition of symmetric Hessian H.
// H = D * C * D, with C = Q * diag(corr_evals) * Q^T.
// Uses continuous floor kCorrEvFloor = 1e-12 on correlation eigenvalues for
// log_det and inverse, avoiding arbitrary Cholesky pivot thresholds.
struct CorrEigenDecomp {
  int n = 0;
  std::vector<double> raw_diag;   // raw H(i, i)
  std::vector<double> scale;      // D_i > 0 (1.0 when raw_diag < ev_floor)
  std::vector<double> corr_evals; // raw eigenvalues of C = D^{-1} H D^{-1}
  std::vector<double> corr_evecs; // Q (n x n column-major)
  double log_det = 0.0;           // log|H_eff|
  double min_corr_eval = 0.0;
  bool floored = false;
};

inline CorrEigenDecomp decompose_hessian_corr(const std::vector<double>& H,
                                              int n,
                                              double ev_floor = kCorrEvFloor) {
  CorrEigenDecomp out;
  out.n = n;
  if (n <= 0) {
    return out;
  }
  const std::size_t N = static_cast<std::size_t>(n);
  out.raw_diag.assign(N, 0.0);
  out.scale.assign(N, 1.0);

  // Signed threshold: scale coordinate i by sqrt(H(i,i)) ONLY when
  // H(i,i) >= ev_floor. Boundary/degenerate coordinates with H(i,i) < ev_floor
  // keep scale[i] = 1.0, preventing negative-diagonal sign flips (-1.0) and
  // double-flooring of log|H| and H^{-1}.
  double log_det_D2 = 0.0;
  for (int i = 0; i < n; ++i) {
    const double hii =
        H[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(i)];
    out.raw_diag[static_cast<std::size_t>(i)] = hii;
    if (hii >= ev_floor) {
      out.scale[static_cast<std::size_t>(i)] = std::sqrt(hii);
      log_det_D2 += std::log(hii);
    } else {
      out.scale[static_cast<std::size_t>(i)] = 1.0;
    }
  }

  std::vector<double> C(N * N, 0.0);
  for (int j = 0; j < n; ++j) {
    const double inv_sj = 1.0 / out.scale[static_cast<std::size_t>(j)];
    for (int i = j; i < n; ++i) {
      const double inv_si = 1.0 / out.scale[static_cast<std::size_t>(i)];
      const double hij =
          0.5 * (H[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] +
                 H[static_cast<std::size_t>(j) + N * static_cast<std::size_t>(i)]);
      const double cij = hij * inv_si * inv_sj;
      C[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] = cij;
      C[static_cast<std::size_t>(j) + N * static_cast<std::size_t>(i)] = cij;
    }
  }

  sym_eigen(C, n, out.corr_evals, out.corr_evecs);
  out.min_corr_eval = out.corr_evals[0];
  out.floored = (out.min_corr_eval < ev_floor);

  double log_det_C = 0.0;
  for (int k = 0; k < n; ++k) {
    const double lam = std::max(out.corr_evals[static_cast<std::size_t>(k)], ev_floor);
    log_det_C += std::log(lam);
  }
  out.log_det = log_det_D2 + log_det_C;
  return out;
}

// Compute H_eff^{-1} from CorrEigenDecomp using continuous spectral floor.
inline std::vector<double> invert_from_corr_decomp(const CorrEigenDecomp& dec,
                                                   double ev_floor = kCorrEvFloor) {
  const int n = dec.n;
  const std::size_t N = static_cast<std::size_t>(n);
  std::vector<double> invH(N * N, 0.0);
  if (n <= 0) {
    return invH;
  }

  // Scaled eigenvectors: W(i, k) = Q(i, k) / scale[i]
  std::vector<double> W(N * N, 0.0);
  std::vector<double> inv_lam(N, 0.0);
  for (int k = 0; k < n; ++k) {
    const double lam = std::max(dec.corr_evals[static_cast<std::size_t>(k)], ev_floor);
    inv_lam[static_cast<std::size_t>(k)] = 1.0 / lam;
    for (int i = 0; i < n; ++i) {
      W[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(k)] =
          dec.corr_evecs[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(k)] /
          dec.scale[static_cast<std::size_t>(i)];
    }
  }

  for (int j = 0; j < n; ++j) {
    for (int i = j; i < n; ++i) {
      double s = 0.0;
      for (int k = 0; k < n; ++k) {
        s += inv_lam[static_cast<std::size_t>(k)] *
             W[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(k)] *
             W[static_cast<std::size_t>(j) + N * static_cast<std::size_t>(k)];
      }
      invH[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] = s;
      invH[static_cast<std::size_t>(j) + N * static_cast<std::size_t>(i)] = s;
    }
  }
  return invH;
}

// Compute active-subspace pseudoinverse V_act of H for REML derivatives and
// Wood (2016) unconditional covariance. Drops boundary-collapsed eta_j modes
// (H(j,j) < active_ev_tol * max(1, max_eta_diag)) and near-singular coordinates/
// eigenmodes (H(i,i) < ev_floor or corr_eval < active_ev_tol) so degenerate
// zero-weight boundary splines cannot leak 1e12-1e18 noise into active SEs.
// Identical to H^{-1} on all well-conditioned interior fits.
inline std::vector<double> invert_active_subspace(const std::vector<double>& H,
                                                  const CorrEigenDecomp& dec,
                                                  int P_lp,
                                                  int J,
                                                  double active_ev_tol = 1e-8,
                                                  double ev_floor = kCorrEvFloor) {
  const int n = dec.n;
  const std::size_t N = static_cast<std::size_t>(n);
  if (n <= 0) {
    return {};
  }

  double max_eta_diag = 1.0;
  for (int j = 0; j < J; ++j) {
    const int idx = P_lp + j;
    if (idx >= 0 && idx < n) {
      max_eta_diag = std::max(max_eta_diag,
                              dec.raw_diag[static_cast<std::size_t>(idx)]);
    }
  }
  const double eta_diag_thresh = active_ev_tol * max_eta_diag;
  // Drop only genuinely floored/singular eigenmodes (<= 10 * ev_floor = 1e-11)
  // so healthy unpenalized nullspace modes of rank-deficient smooths at
  // lambda = 1e8 (whose corr_eval ~ 1e-8) are preserved intact.
  const double sub_ev_tol = 10.0 * ev_floor;

  std::vector<int> act_idx;
  act_idx.reserve(N);
  for (int i = 0; i < n; ++i) {
    const double hii = dec.raw_diag[static_cast<std::size_t>(i)];
    if (hii < ev_floor) {
      continue;
    }
    if (i >= P_lp && i < P_lp + J && hii < eta_diag_thresh) {
      continue;
    }
    act_idx.push_back(i);
  }

  const int na = static_cast<int>(act_idx.size());
  if (na == n && dec.min_corr_eval >= sub_ev_tol) {
    return invert_from_corr_decomp(dec, ev_floor);
  }

  std::vector<double> V_act(N * N, 0.0);
  if (na == 0) {
    return V_act;
  }

  const std::size_t NA = static_cast<std::size_t>(na);
  std::vector<double> H_sub(NA * NA, 0.0);
  for (int c = 0; c < na; ++c) {
    const std::size_t jc = static_cast<std::size_t>(act_idx[static_cast<std::size_t>(c)]);
    for (int r = 0; r < na; ++r) {
      const std::size_t ir = static_cast<std::size_t>(act_idx[static_cast<std::size_t>(r)]);
      H_sub[static_cast<std::size_t>(r) + NA * static_cast<std::size_t>(c)] =
          H[ir + N * jc];
    }
  }

  CorrEigenDecomp dec_sub = decompose_hessian_corr(H_sub, na, ev_floor);
  std::vector<double> W(NA * NA, 0.0);
  std::vector<double> inv_lam(NA, 0.0);
  for (int k = 0; k < na; ++k) {
    const double lam = dec_sub.corr_evals[static_cast<std::size_t>(k)];
    if (lam >= sub_ev_tol) {
      inv_lam[static_cast<std::size_t>(k)] = 1.0 / lam;
      for (int i = 0; i < na; ++i) {
        W[static_cast<std::size_t>(i) + NA * static_cast<std::size_t>(k)] =
            dec_sub.corr_evecs[static_cast<std::size_t>(i) +
                               NA * static_cast<std::size_t>(k)] /
            dec_sub.scale[static_cast<std::size_t>(i)];
      }
    }
  }

  for (int c = 0; c < na; ++c) {
    const std::size_t jc = static_cast<std::size_t>(act_idx[static_cast<std::size_t>(c)]);
    for (int r = c; r < na; ++r) {
      const std::size_t ir = static_cast<std::size_t>(act_idx[static_cast<std::size_t>(r)]);
      double s = 0.0;
      for (int k = 0; k < na; ++k) {
        if (inv_lam[static_cast<std::size_t>(k)] > 0.0) {
          s += inv_lam[static_cast<std::size_t>(k)] *
               W[static_cast<std::size_t>(r) + NA * static_cast<std::size_t>(k)] *
               W[static_cast<std::size_t>(c) + NA * static_cast<std::size_t>(k)];
        }
      }
      V_act[ir + N * jc] = s;
      V_act[jc + N * ir] = s;
    }
  }
  return V_act;
}

// Solve H_mod * x = b for Newton direction using CorrEigenDecomp.
// When H is genuinely indefinite (min_corr_eval < -1e-8), applies Greenstadt
// spectral modification. When H is strictly PD and ill-conditioned
// (ev_floor <= min_corr_eval < 1e-3, e.g. rank-deficient smooth at lambda=1e8),
// runs up to 2 steps of O(P^2) iterative refinement using exact H*x so the
// stiff-subspace component of x achieves full machine precision.
inline std::vector<double> solve_newton_step(const CorrEigenDecomp& dec,
                                             const std::vector<double>& rhs,
                                             double ev_floor = kCorrEvFloor,
                                             const std::vector<double>* H_ptr = nullptr) {
  const int n = dec.n;
  const std::size_t N = static_cast<std::size_t>(n);
  std::vector<double> x(N, 0.0);
  if (n <= 0) {
    return x;
  }

  const bool genuinely_indefinite = (dec.min_corr_eval < -1e-8);

  auto apply_inv = [&](const std::vector<double>& b, std::vector<double>& sol) {
    std::vector<double> bs(N, 0.0);
    for (int i = 0; i < n; ++i) {
      bs[static_cast<std::size_t>(i)] =
          b[static_cast<std::size_t>(i)] / dec.scale[static_cast<std::size_t>(i)];
    }
    std::vector<double> y(N, 0.0);
    for (int k = 0; k < n; ++k) {
      double dot = 0.0;
      for (int i = 0; i < n; ++i) {
        dot += dec.corr_evecs[static_cast<std::size_t>(i) +
                              N * static_cast<std::size_t>(k)] *
               bs[static_cast<std::size_t>(i)];
      }
      const double lam_k = dec.corr_evals[static_cast<std::size_t>(k)];
      const double lam_eff =
          genuinely_indefinite
              ? ((lam_k >= 1e-3) ? lam_k : std::max(std::abs(lam_k), 1e-3))
              : std::max(lam_k, ev_floor);
      y[static_cast<std::size_t>(k)] = dot / lam_eff;
    }
    sol.assign(N, 0.0);
    for (int i = 0; i < n; ++i) {
      double s = 0.0;
      for (int k = 0; k < n; ++k) {
        s += dec.corr_evecs[static_cast<std::size_t>(i) +
                            N * static_cast<std::size_t>(k)] *
             y[static_cast<std::size_t>(k)];
      }
      sol[static_cast<std::size_t>(i)] = s / dec.scale[static_cast<std::size_t>(i)];
    }
  };

  apply_inv(rhs, x);

  if (H_ptr != nullptr && !genuinely_indefinite &&
      dec.min_corr_eval >= ev_floor && dec.min_corr_eval < 1e-3) {
    const std::vector<double>& H = *H_ptr;
    std::vector<double> res(N, 0.0);
    std::vector<double> dx(N, 0.0);
    auto compute_res = [&](const std::vector<double>& v,
                           std::vector<double>& r_out) -> double {
      double rmax = 0.0;
      for (int i = 0; i < n; ++i) {
        double hv = 0.0;
        for (int j = 0; j < n; ++j) {
          hv += H[static_cast<std::size_t>(i) +
                  N * static_cast<std::size_t>(j)] *
                v[static_cast<std::size_t>(j)];
        }
        const double ri = rhs[static_cast<std::size_t>(i)] - hv;
        r_out[static_cast<std::size_t>(i)] = ri;
        rmax = std::max(rmax, std::abs(ri));
      }
      return rmax;
    };

    double r_norm = compute_res(x, res);
    for (int ref = 0; ref < 2; ++ref) {
      if (r_norm <= 1e-13) {
        break;
      }
      apply_inv(res, dx);
      std::vector<double> x_cand(N, 0.0);
      for (std::size_t i = 0; i < N; ++i) {
        x_cand[i] = x[i] + dx[i];
      }
      std::vector<double> res_cand(N, 0.0);
      const double r_cand = compute_res(x_cand, res_cand);
      if (r_cand < r_norm) {
        x.swap(x_cand);
        res.swap(res_cand);
        r_norm = r_cand;
      } else {
        break;
      }
    }
  }

  return x;
}

// Matrix-vector product y = A * x (A is n x n column-major)
inline std::vector<double> matvec(const std::vector<double>& A,
                                  int n,
                                  const std::vector<double>& x) {
  const std::size_t N = static_cast<std::size_t>(n);
  std::vector<double> y(N, 0.0);
  for (int j = 0; j < n; ++j) {
    const double xj = x[static_cast<std::size_t>(j)];
    if (xj == 0.0) {
      continue;
    }
    for (int i = 0; i < n; ++i) {
      y[static_cast<std::size_t>(i)] +=
          A[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] * xj;
    }
  }
  return y;
}

// Matrix-matrix product C = A * B (all n x n column-major)
inline std::vector<double> matmul(const std::vector<double>& A,
                                  const std::vector<double>& B,
                                  int n) {
  const std::size_t N = static_cast<std::size_t>(n);
  std::vector<double> C(N * N, 0.0);
  for (int j = 0; j < n; ++j) {
    for (int k = 0; k < n; ++k) {
      const double bkj = B[static_cast<std::size_t>(k) + N * static_cast<std::size_t>(j)];
      if (bkj == 0.0) {
        continue;
      }
      for (int i = 0; i < n; ++i) {
        C[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(j)] +=
            A[static_cast<std::size_t>(i) + N * static_cast<std::size_t>(k)] * bkj;
      }
    }
  }
  return C;
}

// Trace of A * B for two symmetric n x n column-major matrices: sum_{i,j} A(i,j)*B(i,j)
inline double trace_sym_prod(const std::vector<double>& A,
                             const std::vector<double>& B,
                             int n) {
  const std::size_t N = static_cast<std::size_t>(n);
  double tr = 0.0;
  for (std::size_t idx = 0; idx < N * N; ++idx) {
    tr += A[idx] * B[idx];
  }
  return tr;
}

// Compute log pseudo-determinant of a symmetric PSD matrix S (dim x dim)
// of known rank `rank` (taking the top `rank` positive eigenvalues).
inline double log_pseudodet_psd(const std::vector<double>& S, int dim, int rank) {
  if (dim <= 0 || rank <= 0) {
    return 0.0;
  }
  std::vector<double> ev;
  std::vector<double> evec;
  sym_eigen(S, dim, ev, evec);
  // ev is sorted ascending; take the largest `rank` eigenvalues
  const int r = std::min(rank, dim);
  const double max_ev = ev[static_cast<std::size_t>(dim - 1)];
  if (max_ev <= 0.0) {
    return 0.0;
  }
  const double pos_floor = std::max(1e-30, max_ev * 1e-14);
  double logdet = 0.0;
  for (int idx = dim - r; idx < dim; ++idx) {
    const double lam = std::max(ev[static_cast<std::size_t>(idx)], pos_floor);
    logdet += std::log(lam);
  }
  return logdet;
}

} // namespace cppo

#endif // CPPO_LINALG_H
