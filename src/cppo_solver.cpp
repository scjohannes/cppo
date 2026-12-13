#include <cpp11.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "cppo_linalg.h"

namespace cppo {

namespace {

inline constexpr double kExpClamp = 50.0;
inline constexpr double kDefaultRhoMax = 18.420680743952367; // log(1e8)
inline constexpr double kRhoEvFloor = 0.04; // Wood (2016, Sec. 2.1): Var(rho) <= 25

inline double expit(double h) {
  if (h >= 0.0) {
    const double e = std::exp(-h);
    return 1.0 / (1.0 + e);
  }
  const double e = std::exp(h);
  return e / (1.0 + e);
}

inline double log_F(double h) {
  if (h >= 0.0) {
    return -std::log1p(std::exp(-h));
  }
  return h - std::log1p(std::exp(h));
}

inline double log_1mF(double h) {
  if (h >= 0.0) {
    return -h - std::log1p(std::exp(-h));
  }
  return -std::log1p(std::exp(h));
}

inline double expit_deriv(double h) {
  const double e = std::exp(-std::abs(h));
  const double op = 1.0 + e;
  return e / (op * op);
}

inline double log1mexp_pos(double delta) {
  constexpr double kLog2 = 0.693147180559945309417232121458176568;
  if (delta < kLog2) {
    return std::log(-std::expm1(-delta));
  }
  return std::log1p(-std::exp(-delta));
}

struct PenaltyTerm {
  int start = 0;
  int dim = 0;
  int rank = 0;
  std::vector<double> S;
  double log_det_const = 0.0;
};

struct PenaltyBlock {
  int start_min = 0;
  int end_max = 0;
  int block_dim = 0;
  std::vector<int> members;
};

struct ModelData {
  int n = 0;
  int P_lp = 0;
  int J = 0;
  int K_npo = 0;
  int P = 0;
  int M = 0;

  std::vector<double> X_lp;   // n x P_lp column-major
  std::vector<double> Z;      // n x K_npo column-major
  std::vector<double> It_a;   // n x J column-major
  std::vector<double> M_a;    // n x J column-major
  std::vector<double> It_b;   // n x J column-major
  std::vector<int> obs_type;  // length n
  std::vector<double> weights;// length n

  std::vector<PenaltyTerm> penalties;
  std::vector<PenaltyBlock> blocks;
};

inline std::vector<double> extract_matrix(const cpp11::doubles_matrix<>& mat) {
  const int nr = static_cast<int>(mat.nrow());
  const int nc = static_cast<int>(mat.ncol());
  const std::size_t NR = static_cast<std::size_t>(nr);
  std::vector<double> out(NR * static_cast<std::size_t>(nc), 0.0);
  for (int j = 0; j < nc; ++j) {
    for (int i = 0; i < nr; ++i) {
      out[static_cast<std::size_t>(i) + NR * static_cast<std::size_t>(j)] = mat(i, j);
    }
  }
  return out;
}

inline void build_penalty_blocks(ModelData& data) {
  data.blocks.clear();
  const int M = data.M;
  if (M <= 0) {
    return;
  }

  // Group penalties into connected components whose slices [start, start+dim) overlap
  std::vector<int> parent(static_cast<std::size_t>(M));
  std::iota(parent.begin(), parent.end(), 0);
  auto find_root = [&](int x) {
    while (parent[static_cast<std::size_t>(x)] != x) {
      parent[static_cast<std::size_t>(x)] =
          parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
      x = parent[static_cast<std::size_t>(x)];
    }
    return x;
  };
  auto unite = [&](int a, int b) {
    int ra = find_root(a);
    int rb = find_root(b);
    if (ra != rb) {
      parent[static_cast<std::size_t>(rb)] = ra;
    }
  };

  for (int i = 0; i < M; ++i) {
    const int si = data.penalties[static_cast<std::size_t>(i)].start;
    const int ei = si + data.penalties[static_cast<std::size_t>(i)].dim;
    for (int j = i + 1; j < M; ++j) {
      const int sj = data.penalties[static_cast<std::size_t>(j)].start;
      const int ej = sj + data.penalties[static_cast<std::size_t>(j)].dim;
      if (si < ej && sj < ei) {
        unite(i, j);
      }
    }
  }

  std::vector<int> root_to_blk(static_cast<std::size_t>(M), -1);
  for (int i = 0; i < M; ++i) {
    const int r = find_root(i);
    if (root_to_blk[static_cast<std::size_t>(r)] < 0) {
      root_to_blk[static_cast<std::size_t>(r)] =
          static_cast<int>(data.blocks.size());
      PenaltyBlock blk;
      blk.start_min = data.penalties[static_cast<std::size_t>(i)].start;
      blk.end_max = data.penalties[static_cast<std::size_t>(i)].start +
                    data.penalties[static_cast<std::size_t>(i)].dim;
      data.blocks.push_back(blk);
    }
    PenaltyBlock& blk =
        data.blocks[static_cast<std::size_t>(root_to_blk[static_cast<std::size_t>(r)])];
    const int si = data.penalties[static_cast<std::size_t>(i)].start;
    const int ei = si + data.penalties[static_cast<std::size_t>(i)].dim;
    blk.start_min = std::min(blk.start_min, si);
    blk.end_max = std::max(blk.end_max, ei);
    blk.block_dim = blk.end_max - blk.start_min;
    blk.members.push_back(i);
  }
}

inline ModelData extract_model_data(const cpp11::doubles_matrix<>& X_lp,
                                    const cpp11::doubles_matrix<>& Z,
                                    const cpp11::doubles_matrix<>& It_a,
                                    const cpp11::doubles_matrix<>& M_a,
                                    const cpp11::doubles_matrix<>& It_b,
                                    const cpp11::integers& obs_type,
                                    const cpp11::doubles& weights,
                                    const cpp11::list& S_list,
                                    const cpp11::integers& S_starts,
                                    const cpp11::integers& S_dims,
                                    const cpp11::integers* S_ranks_ptr) {
  ModelData d;
  d.n = static_cast<int>(X_lp.nrow());
  d.P_lp = static_cast<int>(X_lp.ncol());
  d.J = static_cast<int>(It_a.ncol());
  d.K_npo = static_cast<int>(Z.ncol());
  d.P = d.P_lp + d.J + d.K_npo * d.J;
  d.M = static_cast<int>(S_list.size());

  if (static_cast<int>(Z.nrow()) != d.n ||
      static_cast<int>(It_a.nrow()) != d.n ||
      static_cast<int>(M_a.nrow()) != d.n ||
      static_cast<int>(It_b.nrow()) != d.n ||
      static_cast<int>(M_a.ncol()) != d.J ||
      static_cast<int>(It_b.ncol()) != d.J ||
      static_cast<int>(obs_type.size()) != d.n ||
      static_cast<int>(weights.size()) != d.n) {
    cpp11::stop("Dimension mismatch in CPPO design/basis inputs.");
  }
  if (static_cast<int>(S_starts.size()) != d.M ||
      static_cast<int>(S_dims.size()) != d.M) {
    cpp11::stop("Penalty metadata lengths must match length(S_list).");
  }
  if (S_ranks_ptr != nullptr && static_cast<int>(S_ranks_ptr->size()) != d.M) {
    cpp11::stop("Length of S_ranks must match length(S_list).");
  }

  d.X_lp = extract_matrix(X_lp);
  d.Z = extract_matrix(Z);
  d.It_a = extract_matrix(It_a);
  d.M_a = extract_matrix(M_a);
  d.It_b = extract_matrix(It_b);

  d.obs_type.resize(static_cast<std::size_t>(d.n));
  d.weights.resize(static_cast<std::size_t>(d.n));
  for (int i = 0; i < d.n; ++i) {
    d.obs_type[static_cast<std::size_t>(i)] = obs_type[i];
    d.weights[static_cast<std::size_t>(i)] = weights[i];
  }

  d.penalties.resize(static_cast<std::size_t>(d.M));
  for (int m = 0; m < d.M; ++m) {
    PenaltyTerm& pt = d.penalties[static_cast<std::size_t>(m)];
    pt.start = S_starts[m];
    pt.dim = S_dims[m];
    if (pt.start < 0 || pt.dim < 0 || pt.start + pt.dim > d.P) {
      cpp11::stop("Penalty slice out of range of parameter vector theta.");
    }
    cpp11::doubles_matrix<> Sm(S_list[m]);
    if (static_cast<int>(Sm.nrow()) != pt.dim ||
        static_cast<int>(Sm.ncol()) != pt.dim) {
      cpp11::stop("Penalty matrix S_list[[m]] dimension mismatch with S_dims[m].");
    }
    pt.S = extract_matrix(Sm);

    // Precompute eigen-based log|S_m|_+ and positive eigenvalue count
    if (pt.dim > 0) {
      std::vector<double> ev;
      std::vector<double> Q;
      sym_eigen(pt.S, pt.dim, ev, Q);
      const double max_ev = ev[static_cast<std::size_t>(pt.dim - 1)];
      int pos_count = 0;
      double logdet_pos = 0.0;
      if (max_ev > 0.0) {
        const double tol_ev = 1e-12 * max_ev;
        for (int k = 0; k < pt.dim; ++k) {
          if (ev[static_cast<std::size_t>(k)] > tol_ev) {
            ++pos_count;
            logdet_pos += std::log(ev[static_cast<std::size_t>(k)]);
          }
        }
      }
      pt.rank = (S_ranks_ptr != nullptr) ? (*S_ranks_ptr)[m] : pos_count;
      if (pt.rank == pos_count) {
        pt.log_det_const = logdet_pos;
      } else {
        pt.log_det_const = log_pseudodet_psd(pt.S, pt.dim, pt.rank);
      }
    }
  }

  build_penalty_blocks(d);
  return d;
}

// Compute connected-block log|S_total(rho)|_+ and exact d(log|S_total|_+)/d(rho_m)
inline double eval_penalty_logdet(const ModelData& data,
                                  const std::vector<double>& lambdas,
                                  std::vector<double>& dlogdet_drho) {
  dlogdet_drho.assign(static_cast<std::size_t>(data.M), 0.0);
  double total_logdet = 0.0;

  for (const PenaltyBlock& blk : data.blocks) {
    int active_count = 0;
    int last_active = -1;
    for (int m : blk.members) {
      if (lambdas[static_cast<std::size_t>(m)] > 0.0) {
        ++active_count;
        last_active = m;
      }
    }
    if (active_count == 0) {
      continue;
    }
    if (active_count == 1) {
      const PenaltyTerm& pt =
          data.penalties[static_cast<std::size_t>(last_active)];
      const double lam = lambdas[static_cast<std::size_t>(last_active)];
      if (pt.rank > 0) {
        total_logdet +=
            static_cast<double>(pt.rank) * std::log(lam) + pt.log_det_const;
        dlogdet_drho[static_cast<std::size_t>(last_active)] =
            static_cast<double>(pt.rank);
      }
      continue;
    }

    // Multi-penalty overlapping block (e.g. 2D tensor-product non_po = ~ s(x0))
    const int bd = blk.block_dim;
    const std::size_t BD = static_cast<std::size_t>(bd);
    std::vector<double> S_blk(BD * BD, 0.0);
    for (int m : blk.members) {
      const double lam = lambdas[static_cast<std::size_t>(m)];
      if (lam <= 0.0) {
        continue;
      }
      const PenaltyTerm& pt = data.penalties[static_cast<std::size_t>(m)];
      const int off = pt.start - blk.start_min;
      const std::size_t DM = static_cast<std::size_t>(pt.dim);
      for (int c = 0; c < pt.dim; ++c) {
        for (int r = 0; r < pt.dim; ++r) {
          S_blk[static_cast<std::size_t>(off + r) +
                BD * static_cast<std::size_t>(off + c)] +=
              lam * pt.S[static_cast<std::size_t>(r) +
                         DM * static_cast<std::size_t>(c)];
        }
      }
    }

    std::vector<double> ev;
    std::vector<double> Q;
    sym_eigen(S_blk, bd, ev, Q);
    const double max_ev = ev[BD - 1];
    if (max_ev <= 0.0) {
      continue;
    }
    const double tol_ev = 1e-12 * max_ev;

    // Build Moore-Penrose pseudoinverse S_blk^+ for exact d(log|S_blk|_+)/d(rho_m)
    std::vector<double> S_pinv(BD * BD, 0.0);
    for (int k = 0; k < bd; ++k) {
      const double ek = ev[static_cast<std::size_t>(k)];
      if (ek > tol_ev) {
        total_logdet += std::log(ek);
        const double inv_ek = 1.0 / ek;
        for (int c = 0; c < bd; ++c) {
          const double qck =
              inv_ek * Q[static_cast<std::size_t>(c) +
                         BD * static_cast<std::size_t>(k)];
          for (int r = c; r < bd; ++r) {
            const double v =
                Q[static_cast<std::size_t>(r) +
                  BD * static_cast<std::size_t>(k)] * qck;
            S_pinv[static_cast<std::size_t>(r) +
                   BD * static_cast<std::size_t>(c)] += v;
          }
        }
      }
    }
    for (int c = 0; c < bd; ++c) {
      for (int r = c + 1; r < bd; ++r) {
        S_pinv[static_cast<std::size_t>(c) + BD * static_cast<std::size_t>(r)] =
            S_pinv[static_cast<std::size_t>(r) + BD * static_cast<std::size_t>(c)];
      }
    }

    for (int m : blk.members) {
      const double lam = lambdas[static_cast<std::size_t>(m)];
      if (lam <= 0.0) {
        continue;
      }
      const PenaltyTerm& pt = data.penalties[static_cast<std::size_t>(m)];
      const int off = pt.start - blk.start_min;
      const std::size_t DM = static_cast<std::size_t>(pt.dim);
      double tr = 0.0;
      for (int c = 0; c < pt.dim; ++c) {
        for (int r = 0; r < pt.dim; ++r) {
          tr += S_pinv[static_cast<std::size_t>(off + r) +
                       BD * static_cast<std::size_t>(off + c)] *
                pt.S[static_cast<std::size_t>(r) +
                     DM * static_cast<std::size_t>(c)];
        }
      }
      dlogdet_drho[static_cast<std::size_t>(m)] = lam * tr;
    }
  }

  return total_logdet;
}

struct EvalResult {
  double nll = 0.0;
  double loglik = 0.0;
  bool valid = true;
  std::vector<double> grad;
  std::vector<double> hess;
  std::vector<double> score_mat; // n x P column-major
};

inline EvalResult eval_objective(const ModelData& data,
                                 const std::vector<double>& theta,
                                 const std::vector<double>& lambdas,
                                 bool need_grad,
                                 bool need_hess,
                                 bool need_score,
                                 bool include_penalty,
                                 int n_threads) {
  const int n = data.n;
  const int P_lp = data.P_lp;
  const int J = data.J;
  const int K_npo = data.K_npo;
  const int P = data.P;
  const std::size_t N = static_cast<std::size_t>(n);
  const std::size_t PS = static_cast<std::size_t>(P);
  const std::size_t JS = static_cast<std::size_t>(J);

  EvalResult res;
  if (need_grad) {
    res.grad.assign(PS, 0.0);
  }
  if (need_hess) {
    res.hess.assign(PS * PS, 0.0);
  }
  if (need_score) {
    res.score_mat.assign(N * PS, 0.0);
  }

  int n_thr = 1;
#ifdef _OPENMP
  if (n_threads > 1 && n >= 256) {
    n_thr = std::min(n_threads, omp_get_max_threads());
  }
#else
  (void)n_threads;
#endif

  std::vector<double> thr_ll(static_cast<std::size_t>(n_thr), 0.0);
  std::vector<int> thr_invalid(static_cast<std::size_t>(n_thr), 0);
  std::vector<std::vector<double>> thr_grad;
  std::vector<std::vector<double>> thr_hess;
  if (need_grad && n_thr > 1) {
    thr_grad.assign(static_cast<std::size_t>(n_thr), std::vector<double>(PS, 0.0));
  }
  if (need_hess && n_thr > 1) {
    thr_hess.assign(static_cast<std::size_t>(n_thr),
                    std::vector<double>(PS * PS, 0.0));
  }

  auto process_obs = [&](int i,
                         double& acc_ll,
                         int& acc_invalid,
                         std::vector<double>* acc_grad,
                         std::vector<double>* acc_hess,
                         std::vector<double>& z_tilde,
                         std::vector<double>& w_vec,
                         std::vector<double>& a_vec,
                         std::vector<double>& m_vec,
                         std::vector<double>& b_vec,
                         std::vector<double>& diff_vec,
                         std::vector<double>& g_gam,
                         std::vector<double>& H_lg,
                         std::vector<double>& H_gg,
                         std::vector<double>& aux_vec) {
    const int otype = data.obs_type[static_cast<std::size_t>(i)];
    const double wi = data.weights[static_cast<std::size_t>(i)];
    if (otype == 4 || wi == 0.0) {
      return;
    }

    const std::size_t ii = static_cast<std::size_t>(i);

    // Linear predictor lp_i
    double lp = 0.0;
    for (int p = 0; p < P_lp; ++p) {
      lp += data.X_lp[ii + N * static_cast<std::size_t>(p)] *
            theta[static_cast<std::size_t>(p)];
    }

    z_tilde[0] = 1.0;
    for (int k = 0; k < K_npo; ++k) {
      z_tilde[static_cast<std::size_t>(k + 1)] =
          data.Z[ii + N * static_cast<std::size_t>(k)];
    }

    // Basis weights w_j = exp(clamp(eta_j + sum_k Z_ik d_{k,j}, -kExpClamp, kExpClamp))
    // Reverse-coded PO (rms::orm): g(y) = lp - sum w_j It_j(y), h(y) = -g(y) = -lp + sum w_j It_j(y)
    double h_a = -lp;
    double hp_a = 0.0;
    double h_b = -lp;
    double delta_h = 0.0;

    for (int j = 0; j < J; ++j) {
      const std::size_t jj = static_cast<std::size_t>(j);
      double gam = theta[static_cast<std::size_t>(P_lp + j)];
      for (int k = 0; k < K_npo; ++k) {
        gam += z_tilde[static_cast<std::size_t>(k + 1)] *
               theta[static_cast<std::size_t>(P_lp + J + k * J + j)];
      }
      gam = std::clamp(gam, -kExpClamp, kExpClamp);
      const double wj = std::exp(gam);
      w_vec[jj] = wj;

      if (otype == 0 || otype == 2 || otype == 3) {
        const double aj = wj * data.It_a[ii + N * jj];
        a_vec[jj] = aj;
        h_a += aj;
      }
      if (otype == 0) {
        const double mj = wj * data.M_a[ii + N * jj];
        m_vec[jj] = mj;
        hp_a += mj;
      }
      if (otype == 1 || otype == 3) {
        const double bj = wj * data.It_b[ii + N * jj];
        b_vec[jj] = bj;
        h_b += bj;
      }
      if (otype == 3) {
        const double dj =
            wj * (data.It_b[ii + N * jj] - data.It_a[ii + N * jj]);
        diff_vec[jj] = dj;
        delta_h += dj;
      }
    }

    double ll_i = 0.0;
    double g_lp = 0.0;
    double H_ll = 0.0;

    if (otype == 0) {
      if (hp_a <= 0.0 || !std::isfinite(hp_a)) {
        acc_invalid = 1;
        return;
      }
      ll_i = log_F(h_a) + log_1mF(h_a) + std::log(hp_a);
      if (need_grad || need_score || need_hess) {
        const double d1 = std::tanh(0.5 * h_a);
        const double d2 = 2.0 * expit_deriv(h_a);
        const double inv_hp = 1.0 / hp_a;
        g_lp = -d1;
        H_ll = d2;
        for (int j = 0; j < J; ++j) {
          const std::size_t jj = static_cast<std::size_t>(j);
          const double qj = m_vec[jj] * inv_hp;
          aux_vec[jj] = qj;
          g_gam[jj] = d1 * a_vec[jj] - qj;
          if (need_hess) {
            H_lg[jj] = -d2 * a_vec[jj];
          }
        }
        if (need_hess) {
          for (int l = 0; l < J; ++l) {
            const std::size_t ll_idx = static_cast<std::size_t>(l);
            const double d2_al = d2 * a_vec[ll_idx];
            const double ql = aux_vec[ll_idx];
            for (int j = 0; j <= l; ++j) {
              const std::size_t jj = static_cast<std::size_t>(j);
              double v = d2_al * a_vec[jj] + ql * aux_vec[jj];
              if (j == l) {
                v += g_gam[jj];
              }
              H_gg[jj + JS * ll_idx] = v;
              H_gg[ll_idx + JS * jj] = v;
            }
          }
        }
      }
    } else if (otype == 1) {
      ll_i = log_F(h_b);
      if (need_grad || need_score || need_hess) {
        const double d1 = -expit(-h_b);
        const double d2 = expit_deriv(h_b);
        g_lp = -d1;
        H_ll = d2;
        for (int j = 0; j < J; ++j) {
          const std::size_t jj = static_cast<std::size_t>(j);
          g_gam[jj] = d1 * b_vec[jj];
          if (need_hess) {
            H_lg[jj] = -d2 * b_vec[jj];
          }
        }
        if (need_hess) {
          for (int l = 0; l < J; ++l) {
            const std::size_t ll_idx = static_cast<std::size_t>(l);
            const double d2_bl = d2 * b_vec[ll_idx];
            for (int j = 0; j <= l; ++j) {
              const std::size_t jj = static_cast<std::size_t>(j);
              double v = d2_bl * b_vec[jj];
              if (j == l) {
                v += g_gam[jj];
              }
              H_gg[jj + JS * ll_idx] = v;
              H_gg[ll_idx + JS * jj] = v;
            }
          }
        }
      }
    } else if (otype == 2) {
      ll_i = log_1mF(h_a);
      if (need_grad || need_score || need_hess) {
        const double d1 = expit(h_a);
        const double d2 = expit_deriv(h_a);
        g_lp = -d1;
        H_ll = d2;
        for (int j = 0; j < J; ++j) {
          const std::size_t jj = static_cast<std::size_t>(j);
          g_gam[jj] = d1 * a_vec[jj];
          if (need_hess) {
            H_lg[jj] = -d2 * a_vec[jj];
          }
        }
        if (need_hess) {
          for (int l = 0; l < J; ++l) {
            const std::size_t ll_idx = static_cast<std::size_t>(l);
            const double d2_al = d2 * a_vec[ll_idx];
            for (int j = 0; j <= l; ++j) {
              const std::size_t jj = static_cast<std::size_t>(j);
              double v = d2_al * a_vec[jj];
              if (j == l) {
                v += g_gam[jj];
              }
              H_gg[jj + JS * ll_idx] = v;
              H_gg[ll_idx + JS * jj] = v;
            }
          }
        }
      }
    } else if (otype == 3) {
      if (delta_h <= 0.0 || !std::isfinite(delta_h)) {
        acc_invalid = 1;
        return;
      }
      // Exact cancellation-free identity:
      // log(F(h_b) - F(h_a)) = log F(h_b) + log(1 - F(h_a)) + log(1 - exp(-delta_h))
      ll_i = log_F(h_b) + log_1mF(h_a) + log1mexp_pos(delta_h);
      if (need_grad || need_score || need_hess) {
        const double d1_b = -expit(-h_b);
        const double d2_b = expit_deriv(h_b);
        const double d1_a = expit(h_a);
        const double d2_a = expit_deriv(h_a);
        g_lp = -(d1_b + d1_a);
        H_ll = d2_b + d2_a;

        // Compute t_j = (exp(-delta_h) / (1 - exp(-delta_h))) * diff_j safely
        double u_factor = 0.0;
        if (delta_h < 1e-6) {
          u_factor = 1.0 - 0.5 * delta_h + (delta_h * delta_h) / 12.0;
        } else if (delta_h < 700.0) {
          u_factor = delta_h * std::exp(-delta_h) / (-std::expm1(-delta_h));
        } else {
          u_factor = 0.0;
        }
        const double inv_delta = (u_factor > 0.0) ? (u_factor / delta_h) : 0.0;

        for (int j = 0; j < J; ++j) {
          const std::size_t jj = static_cast<std::size_t>(j);
          const double tj = inv_delta * diff_vec[jj];
          aux_vec[jj] = tj;
          g_gam[jj] = d1_b * b_vec[jj] + d1_a * a_vec[jj] - tj;
          if (need_hess) {
            H_lg[jj] = -(d2_b * b_vec[jj] + d2_a * a_vec[jj]);
          }
        }
        if (need_hess) {
          for (int l = 0; l < J; ++l) {
            const std::size_t ll_idx = static_cast<std::size_t>(l);
            const double d2b_bl = d2_b * b_vec[ll_idx];
            const double d2a_al = d2_a * a_vec[ll_idx];
            const double tl = aux_vec[ll_idx];
            const double diffl = diff_vec[ll_idx];
            for (int j = 0; j <= l; ++j) {
              const std::size_t jj = static_cast<std::size_t>(j);
              double v = d2b_bl * b_vec[jj] + d2a_al * a_vec[jj] +
                         aux_vec[jj] * (tl + diffl);
              if (j == l) {
                v += g_gam[jj];
              }
              H_gg[jj + JS * ll_idx] = v;
              H_gg[ll_idx + JS * jj] = v;
            }
          }
        }
      }
    } else {
      acc_invalid = 1;
      return;
    }

    if (!std::isfinite(ll_i)) {
      acc_invalid = 1;
      return;
    }
    acc_ll += wi * ll_i;

    if (need_grad || need_score) {
      for (int p = 0; p < P_lp; ++p) {
        const std::size_t pp = static_cast<std::size_t>(p);
        const double g_val = wi * g_lp * data.X_lp[ii + N * pp];
        if (need_grad) {
          (*acc_grad)[pp] += g_val;
        }
        if (need_score) {
          res.score_mat[ii + N * pp] = -g_val;
        }
      }
      for (int r = 0; r <= K_npo; ++r) {
        const double wzr = wi * z_tilde[static_cast<std::size_t>(r)];
        const int base = P_lp + r * J;
        for (int j = 0; j < J; ++j) {
          const std::size_t idx = static_cast<std::size_t>(base + j);
          const double g_val = wzr * g_gam[static_cast<std::size_t>(j)];
          if (need_grad) {
            (*acc_grad)[idx] += g_val;
          }
          if (need_score) {
            res.score_mat[ii + N * idx] = -g_val;
          }
        }
      }
    }

    if (need_hess) {
      std::vector<double>& H = *acc_hess;
      // (beta, beta) upper triangle
      for (int q = 0; q < P_lp; ++q) {
        const std::size_t qq = static_cast<std::size_t>(q);
        const double w_h_xq = wi * H_ll * data.X_lp[ii + N * qq];
        for (int p = 0; p <= q; ++p) {
          const std::size_t pp = static_cast<std::size_t>(p);
          H[pp + PS * qq] += w_h_xq * data.X_lp[ii + N * pp];
        }
      }
      // (beta, (eta, d)) upper triangle
      for (int r = 0; r <= K_npo; ++r) {
        const double wzr = wi * z_tilde[static_cast<std::size_t>(r)];
        const int base = P_lp + r * J;
        for (int j = 0; j < J; ++j) {
          const std::size_t col = static_cast<std::size_t>(base + j);
          const double v = wzr * H_lg[static_cast<std::size_t>(j)];
          for (int p = 0; p < P_lp; ++p) {
            const std::size_t pp = static_cast<std::size_t>(p);
            H[pp + PS * col] += v * data.X_lp[ii + N * pp];
          }
        }
      }
      // ((eta, d), (eta, d)) upper triangle
      for (int r2 = 0; r2 <= K_npo; ++r2) {
        const double zr2 = z_tilde[static_cast<std::size_t>(r2)];
        const int base2 = P_lp + r2 * J;
        for (int r1 = 0; r1 <= r2; ++r1) {
          const double wzz = wi * z_tilde[static_cast<std::size_t>(r1)] * zr2;
          const int base1 = P_lp + r1 * J;
          for (int l = 0; l < J; ++l) {
            const std::size_t col = static_cast<std::size_t>(base2 + l);
            const int j_max = (r1 == r2) ? l : (J - 1);
            for (int j = 0; j <= j_max; ++j) {
              const std::size_t row = static_cast<std::size_t>(base1 + j);
              H[row + PS * col] +=
                  wzz * H_gg[static_cast<std::size_t>(j) +
                             JS * static_cast<std::size_t>(l)];
            }
          }
        }
      }
    }
  };

  if (n_thr == 1) {
    std::vector<double> z_tilde(static_cast<std::size_t>(K_npo + 1), 0.0);
    std::vector<double> w_vec(JS, 0.0);
    std::vector<double> a_vec(JS, 0.0);
    std::vector<double> m_vec(JS, 0.0);
    std::vector<double> b_vec(JS, 0.0);
    std::vector<double> diff_vec(JS, 0.0);
    std::vector<double> g_gam(JS, 0.0);
    std::vector<double> H_lg(JS, 0.0);
    std::vector<double> H_gg(JS * JS, 0.0);
    std::vector<double> aux_vec(JS, 0.0);

    double acc_ll = 0.0;
    int acc_invalid = 0;
    for (int i = 0; i < n; ++i) {
      process_obs(i, acc_ll, acc_invalid,
                  need_grad ? &res.grad : nullptr,
                  need_hess ? &res.hess : nullptr,
                  z_tilde, w_vec, a_vec, m_vec, b_vec, diff_vec,
                  g_gam, H_lg, H_gg, aux_vec);
      if (acc_invalid != 0) {
        res.valid = false;
        res.nll = std::numeric_limits<double>::infinity();
        res.loglik = -std::numeric_limits<double>::infinity();
        return res;
      }
    }
    res.loglik = acc_ll;
  } else {
#ifdef _OPENMP
#pragma omp parallel num_threads(n_thr)
    {
      const int tid = omp_get_thread_num();
      std::vector<double> z_tilde(static_cast<std::size_t>(K_npo + 1), 0.0);
      std::vector<double> w_vec(JS, 0.0);
      std::vector<double> a_vec(JS, 0.0);
      std::vector<double> m_vec(JS, 0.0);
      std::vector<double> b_vec(JS, 0.0);
      std::vector<double> diff_vec(JS, 0.0);
      std::vector<double> g_gam(JS, 0.0);
      std::vector<double> H_lg(JS, 0.0);
      std::vector<double> H_gg(JS * JS, 0.0);
      std::vector<double> aux_vec(JS, 0.0);

      double local_ll = 0.0;
      int local_inv = 0;
      std::vector<double>* lg =
          need_grad ? &thr_grad[static_cast<std::size_t>(tid)] : nullptr;
      std::vector<double>* lh =
          need_hess ? &thr_hess[static_cast<std::size_t>(tid)] : nullptr;

#pragma omp for schedule(static)
      for (int i = 0; i < n; ++i) {
        if (local_inv == 0) {
          process_obs(i, local_ll, local_inv, lg, lh,
                      z_tilde, w_vec, a_vec, m_vec, b_vec, diff_vec,
                      g_gam, H_lg, H_gg, aux_vec);
        }
      }
      thr_ll[static_cast<std::size_t>(tid)] = local_ll;
      thr_invalid[static_cast<std::size_t>(tid)] = local_inv;
    }
#endif
    double total_ll = 0.0;
    for (int t = 0; t < n_thr; ++t) {
      if (thr_invalid[static_cast<std::size_t>(t)] != 0) {
        res.valid = false;
        res.nll = std::numeric_limits<double>::infinity();
        res.loglik = -std::numeric_limits<double>::infinity();
        return res;
      }
      total_ll += thr_ll[static_cast<std::size_t>(t)];
      if (need_grad) {
        for (std::size_t p = 0; p < PS; ++p) {
          res.grad[p] += thr_grad[static_cast<std::size_t>(t)][p];
        }
      }
      if (need_hess) {
        for (std::size_t idx = 0; idx < PS * PS; ++idx) {
          res.hess[idx] += thr_hess[static_cast<std::size_t>(t)][idx];
        }
      }
    }
    res.loglik = total_ll;
  }

  // Symmetrize lower triangle of Hessian
  if (need_hess) {
    for (int q = 0; q < P; ++q) {
      for (int p = 0; p < q; ++p) {
        res.hess[static_cast<std::size_t>(q) + PS * static_cast<std::size_t>(p)] =
            res.hess[static_cast<std::size_t>(p) + PS * static_cast<std::size_t>(q)];
      }
    }
  }

  res.nll = -res.loglik;

  // Add quadratic penalties
  if (include_penalty) {
    for (int m = 0; m < data.M; ++m) {
      const double lam = lambdas[static_cast<std::size_t>(m)];
      if (lam == 0.0) {
        continue;
      }
      const PenaltyTerm& pt = data.penalties[static_cast<std::size_t>(m)];
      const int st = pt.start;
      const int dm = pt.dim;
      const std::size_t DM = static_cast<std::size_t>(dm);
      double quad = 0.0;
      for (int a = 0; a < dm; ++a) {
        double sa = 0.0;
        for (int b = 0; b < dm; ++b) {
          const double v = pt.S[static_cast<std::size_t>(a) +
                                DM * static_cast<std::size_t>(b)];
          sa += v * theta[static_cast<std::size_t>(st + b)];
          if (need_hess) {
            res.hess[static_cast<std::size_t>(st + a) +
                     PS * static_cast<std::size_t>(st + b)] += lam * v;
          }
        }
        if (need_grad) {
          res.grad[static_cast<std::size_t>(st + a)] += lam * sa;
        }
        quad += theta[static_cast<std::size_t>(st + a)] * sa;
      }
      res.nll += 0.5 * lam * quad;
    }
  }

  return res;
}

inline double vec_max_abs(const std::vector<double>& v) {
  double m = 0.0;
  for (double x : v) {
    const double ax = std::abs(x);
    if (ax > m) {
      m = ax;
    }
  }
  return m;
}

inline void apply_retracted_step(const std::vector<double>& theta,
                                 const std::vector<double>& delta,
                                 double alpha,
                                 int P_lp,
                                 int J,
                                 std::vector<double>& theta_new) {
  const int P = static_cast<int>(theta.size());
  theta_new.resize(static_cast<std::size_t>(P));
  for (int p = 0; p < P_lp; ++p) {
    theta_new[static_cast<std::size_t>(p)] =
        theta[static_cast<std::size_t>(p)] +
        alpha * delta[static_cast<std::size_t>(p)];
  }
  // Exact linear-spacing retraction on baseline log-slopes eta:
  // u_j + log(1 + alpha * delta_j) when alpha * delta_j > -0.5
  constexpr double kLogHalf = -0.693147180559945309417232121458176568;
  for (int j = 0; j < J; ++j) {
    const std::size_t idx = static_cast<std::size_t>(P_lp + j);
    const double s = alpha * delta[idx];
    if (s > -0.5) {
      theta_new[idx] = std::clamp(theta[idx] + std::log1p(s), -50.0, 50.0);
    } else {
      const double step = std::max(kLogHalf + (s + 0.5), -10.0);
      theta_new[idx] = std::clamp(theta[idx] + step, -50.0, 50.0);
    }
  }
  for (int p = P_lp + J; p < P; ++p) {
    theta_new[static_cast<std::size_t>(p)] =
        theta[static_cast<std::size_t>(p)] +
        alpha * delta[static_cast<std::size_t>(p)];
  }
}

struct InnerResult {
  std::vector<double> theta;
  double loglik = 0.0;
  double nll_pen = 0.0;
  double grad_norm = 0.0;
  std::vector<double> grad;
  std::vector<double> hess_pen;
  std::vector<double> score_mat;
  CorrEigenDecomp dec;
  bool converged = false;
  int iter = 0;
};

inline InnerResult solve_inner_newton(const ModelData& data,
                                      const std::vector<double>& lambdas,
                                      const std::vector<double>& theta_init,
                                      int max_iter,
                                      double tol,
                                      bool compute_score,
                                      int n_threads) {
  const int P = data.P;
  const int P_lp = data.P_lp;
  const int J = data.J;
  const std::size_t PS = static_cast<std::size_t>(P);

  InnerResult out;
  out.theta = theta_init;

  EvalResult cur = eval_objective(
      data, out.theta, lambdas, true, true, false, true, n_threads);
  double grad_norm = vec_max_abs(cur.grad);

  std::vector<double> neg_grad(PS, 0.0);
  std::vector<double> theta_trial(PS, 0.0);
  int it = 0;
  bool conv = (grad_norm < std::min(tol * 1e-2, 1e-12));

  for (it = 0; it < max_iter && !conv; ++it) {
    CorrEigenDecomp dec = decompose_hessian_corr(cur.hess, P, kCorrEvFloor);
    for (std::size_t p = 0; p < PS; ++p) {
      neg_grad[p] = -cur.grad[p];
    }
    std::vector<double> delta =
        solve_newton_step(dec, neg_grad, kCorrEvFloor, &cur.hess);
    const double delta_norm = vec_max_abs(delta);

    double slope = 0.0;
    double rel_grad = 0.0;
    for (std::size_t p = 0; p < PS; ++p) {
      slope += cur.grad[p] * delta[p];
      const double h_scale =
          std::max(1.0, dec.scale[p] * dec.scale[p] *
                            (1.0 + std::abs(out.theta[p])));
      rel_grad = std::max(rel_grad, std::abs(cur.grad[p]) / h_scale);
    }
    const double nll_gap =
        (std::isfinite(slope) && slope < 0.0)
            ? (0.5 * (-slope))
            : std::numeric_limits<double>::infinity();
    const double nll_gap_tol =
        std::max(tol * tol, 1e-12 * (1.0 + std::abs(cur.nll)));

    if ((grad_norm < tol && delta_norm < tol) ||
        (dec.min_corr_eval > -1e-8 &&
         rel_grad < tol && delta_norm < tol && nll_gap <= nll_gap_tol) ||
        (it > 0 && dec.min_corr_eval > -1e-8 &&
         (grad_norm < tol || rel_grad < tol) &&
         delta_norm < tol &&
         nll_gap <= 1e-14 * (1.0 + std::abs(cur.nll)))) {
      conv = true;
      break;
    }

    if (!std::isfinite(slope) || slope >= 0.0) {
      // Fallback to diagonally scaled steepest descent
      slope = 0.0;
      for (std::size_t p = 0; p < PS; ++p) {
        const double sc2 = dec.scale[p] * dec.scale[p];
        delta[p] = -cur.grad[p] / std::max(sc2, 1e-12);
        slope += cur.grad[p] * delta[p];
      }
      if (!std::isfinite(slope) || slope >= 0.0) {
        break;
      }
    }

    // Cap extreme non-eta step magnitude so line search starts reasonably
    double max_non_eta = 0.0;
    for (int p = 0; p < P_lp; ++p) {
      max_non_eta =
          std::max(max_non_eta, std::abs(delta[static_cast<std::size_t>(p)]));
    }
    for (int p = P_lp + J; p < P; ++p) {
      max_non_eta =
          std::max(max_non_eta, std::abs(delta[static_cast<std::size_t>(p)]));
    }
    double alpha = (max_non_eta > 25.0) ? (25.0 / max_non_eta) : 1.0;

    constexpr double kArmijoC1 = 1e-4;
    bool accepted = false;
    bool flat_stalled = false;
    double nll_trial = std::numeric_limits<double>::infinity();
    const double theta_norm = vec_max_abs(out.theta);

    for (int ls = 0; ls < 45; ++ls) {
      apply_retracted_step(out.theta, delta, alpha, P_lp, J, theta_trial);
      EvalResult tr = eval_objective(
          data, theta_trial, lambdas, false, false, false, true, n_threads);
      if (tr.valid && std::isfinite(tr.nll) &&
          tr.nll <= cur.nll + kArmijoC1 * alpha * slope) {
        nll_trial = tr.nll;
        accepted = true;
        break;
      }
      // Fallback at same alpha: plain additive step (clamping eta safely)
      std::vector<double> theta_plain(PS, 0.0);
      for (int p = 0; p < P; ++p) {
        double v = out.theta[static_cast<std::size_t>(p)] +
                   alpha * delta[static_cast<std::size_t>(p)];
        if (p >= P_lp && p < P_lp + J) {
          v = std::clamp(v, -50.0, 50.0);
        }
        theta_plain[static_cast<std::size_t>(p)] = v;
      }
      EvalResult tr_p = eval_objective(
          data, theta_plain, lambdas, false, false, false, true, n_threads);
      if (tr_p.valid && std::isfinite(tr_p.nll) &&
          tr_p.nll <= cur.nll + kArmijoC1 * alpha * slope) {
        theta_trial.swap(theta_plain);
        nll_trial = tr_p.nll;
        accepted = true;
        break;
      }
      if (tr.valid && std::isfinite(tr.nll)) {
        // Tightened flat-step guard when step is near machine epsilon
        double step_inf = 0.0;
        for (std::size_t p = 0; p < PS; ++p) {
          step_inf = std::max(step_inf, std::abs(theta_trial[p] - out.theta[p]));
        }
        if (step_inf <= 1e-13 * (1.0 + theta_norm) &&
            tr.nll <= cur.nll + 1e-13 * (1.0 + std::abs(cur.nll))) {
          nll_trial = tr.nll;
          accepted = true;
          flat_stalled = true;
          break;
        }
      }
      alpha *= 0.5;
      if (alpha < 1e-14) {
        break;
      }
    }

    if (!accepted) {
      // One scaled steepest-descent retry before terminating
      double sd_slope = 0.0;
      for (std::size_t p = 0; p < PS; ++p) {
        const double sc2 = dec.scale[p] * dec.scale[p];
        delta[p] = -cur.grad[p] / std::max(sc2, 1e-12);
        sd_slope += cur.grad[p] * delta[p];
      }
      double a_sd = 1.0;
      const double sd_max = vec_max_abs(delta);
      if (sd_max > 5.0) {
        a_sd = 5.0 / sd_max;
      }
      for (int ls = 0; ls < 35; ++ls) {
        apply_retracted_step(out.theta, delta, a_sd, P_lp, J, theta_trial);
        EvalResult tr = eval_objective(
            data, theta_trial, lambdas, false, false, false, true, n_threads);
        if (tr.valid && std::isfinite(tr.nll) &&
            tr.nll <= cur.nll + kArmijoC1 * a_sd * sd_slope) {
          nll_trial = tr.nll;
          accepted = true;
          break;
        }
        a_sd *= 0.5;
        if (a_sd < 1e-14) {
          break;
        }
      }
      if (!accepted) {
        if (dec.min_corr_eval > -1e-8 &&
            rel_grad < std::max(100.0 * tol, 1e-6) &&
            delta_norm < std::max(100.0 * tol, 1e-6) &&
            nll_gap <= 1e-10 * (1.0 + std::abs(cur.nll))) {
          conv = true;
        }
        break;
      }
    }

    double step_inf = 0.0;
    for (std::size_t p = 0; p < PS; ++p) {
      step_inf = std::max(step_inf, std::abs(theta_trial[p] - out.theta[p]));
    }
    const double rel_dnll =
        std::abs(cur.nll - nll_trial) / (1.0 + std::abs(nll_trial));
    out.theta.swap(theta_trial);

    cur = eval_objective(
        data, out.theta, lambdas, true, true, false, true, n_threads);
    grad_norm = vec_max_abs(cur.grad);

    if ((grad_norm < tol && step_inf < 10.0 * tol) ||
        (dec.min_corr_eval > -1e-8 &&
         rel_dnll < 1e-14 &&
         nll_gap <= nll_gap_tol &&
         step_inf < 10.0 * tol &&
         (grad_norm < std::max(100.0 * tol, 1e-5) ||
          (rel_grad < std::max(100.0 * tol, 1e-5) &&
           delta_norm < std::max(1000.0 * tol, 1e-4))))) {
      conv = true;
      ++it;
      break;
    }
    if ((flat_stalled ||
         (step_inf < 1e-12 * (1.0 + theta_norm) && rel_dnll < 1e-14)) &&
        (grad_norm < std::max(100.0 * tol, 1e-5) ||
         (dec.min_corr_eval > -1e-8 &&
          rel_grad < std::max(100.0 * tol, 1e-5) &&
          nll_gap <= 1e-10 * (1.0 + std::abs(cur.nll))))) {
      conv = true;
      ++it;
      break;
    }
  }

  if (compute_score) {
    cur = eval_objective(
        data, out.theta, lambdas, true, true, true, true, n_threads);
    grad_norm = vec_max_abs(cur.grad);
  }

  out.loglik = cur.loglik;
  out.nll_pen = cur.nll;
  out.grad_norm = grad_norm;
  out.grad = std::move(cur.grad);
  out.hess_pen = std::move(cur.hess);
  out.score_mat = std::move(cur.score_mat);
  out.dec = decompose_hessian_corr(out.hess_pen, P, kCorrEvFloor);
  out.converged = conv;
  out.iter = it;
  return out;
}

struct RemlEval {
  double reml = std::numeric_limits<double>::infinity();
  std::vector<double> lambdas;
  std::vector<double> dlogdet_drho;
  InnerResult inner;
};

inline std::vector<double> build_lambdas_from_rho(
    const std::vector<double>& rho_free,
    const std::vector<int>& free_idx,
    const std::vector<double>& base_lambdas) {
  std::vector<double> lam = base_lambdas;
  for (std::size_t a = 0; a < free_idx.size(); ++a) {
    lam[static_cast<std::size_t>(free_idx[a])] = std::exp(rho_free[a]);
  }
  return lam;
}

inline RemlEval eval_reml_point(const ModelData& data,
                                const std::vector<double>& rho_free,
                                const std::vector<int>& free_idx,
                                const std::vector<double>& base_lambdas,
                                const std::vector<double>& theta_warm,
                                int max_iter,
                                double inner_tol,
                                bool compute_score,
                                int n_threads) {
  RemlEval out;
  out.lambdas = build_lambdas_from_rho(rho_free, free_idx, base_lambdas);
  out.inner = solve_inner_newton(
      data, out.lambdas, theta_warm, max_iter, inner_tol, compute_score, n_threads);
  const double log_det_S =
      eval_penalty_logdet(data, out.lambdas, out.dlogdet_drho);
  out.reml = out.inner.nll_pen + 0.5 * out.inner.dec.log_det - 0.5 * log_det_S;
  return out;
}

struct RemlDerivs {
  std::vector<double> grad_rho;           // length M_free
  std::vector<double> V_model;            // P x P column-major
  std::vector<double> V_act;              // active-subspace pseudoinverse (P x P)
  std::vector<std::vector<double>> J_cols;// M_free vectors of length P
  std::vector<std::vector<double>> dH_pen;// M_free matrices of P x P
};

// Exact IFT gradient of REML + implicit derivatives d(theta_hat)/d(rho_a) and
// total Hessian derivatives d(H_pen)/d(rho_a).
inline RemlDerivs eval_reml_derivs(const ModelData& data,
                                   const RemlEval& pt,
                                   const std::vector<int>& free_idx,
                                   bool store_dH,
                                   int n_threads) {
  const int P = data.P;
  const std::size_t PS = static_cast<std::size_t>(P);
  const int M_free = static_cast<int>(free_idx.size());

  RemlDerivs drv;
  drv.grad_rho.assign(static_cast<std::size_t>(M_free), 0.0);
  drv.V_model = invert_from_corr_decomp(pt.inner.dec, kCorrEvFloor);
  drv.V_act = invert_active_subspace(
      pt.inner.hess_pen, pt.inner.dec, data.P_lp, data.J, 1e-8, kCorrEvFloor);
  drv.J_cols.resize(static_cast<std::size_t>(M_free));
  if (store_dH) {
    drv.dH_pen.resize(static_cast<std::size_t>(M_free));
  }

  std::vector<double> zero_lam(static_cast<std::size_t>(data.M), 0.0);
  std::vector<double> Sm_theta(PS, 0.0);
  std::vector<double> theta_p(PS, 0.0);
  std::vector<double> theta_m(PS, 0.0);

  for (int a = 0; a < M_free; ++a) {
    const int m = free_idx[static_cast<std::size_t>(a)];
    const double lam_m = pt.lambdas[static_cast<std::size_t>(m)];
    const PenaltyTerm& pen = data.penalties[static_cast<std::size_t>(m)];
    const int st = pen.start;
    const int dm = pen.dim;
    const std::size_t DM = static_cast<std::size_t>(dm);

    std::fill(Sm_theta.begin(), Sm_theta.end(), 0.0);
    double quad_m = 0.0;
    for (int r = 0; r < dm; ++r) {
      double s = 0.0;
      for (int c = 0; c < dm; ++c) {
        s += pen.S[static_cast<std::size_t>(r) + DM * static_cast<std::size_t>(c)] *
             pt.inner.theta[static_cast<std::size_t>(st + c)];
      }
      Sm_theta[static_cast<std::size_t>(st + r)] = lam_m * s;
      quad_m += pt.inner.theta[static_cast<std::size_t>(st + r)] * s;
    }

    // J_a = d(theta_hat)/d(rho_a) = -V_act * (lam_m * S_m * theta_hat)
    std::vector<double> J_a = matvec(drv.V_act, P, Sm_theta);
    for (std::size_t p = 0; p < PS; ++p) {
      J_a[p] = -J_a[p];
    }

    // Total derivative d(H_pen)/d(rho_a) = lam_m * S_m + D_{J_a} H_data
    std::vector<double> dH(PS * PS, 0.0);
    const double j_norm = vec_max_abs(J_a);
    if (j_norm > 1e-15) {
      const double eps = 1e-6 / std::max(1.0, j_norm);
      for (std::size_t p = 0; p < PS; ++p) {
        theta_p[p] = pt.inner.theta[p] + eps * J_a[p];
        theta_m[p] = pt.inner.theta[p] - eps * J_a[p];
      }
      EvalResult hp = eval_objective(
          data, theta_p, zero_lam, false, true, false, false, n_threads);
      EvalResult hm = eval_objective(
          data, theta_m, zero_lam, false, true, false, false, n_threads);
      if (hp.valid && hm.valid) {
        const double inv_2eps = 0.5 / eps;
        for (std::size_t idx = 0; idx < PS * PS; ++idx) {
          dH[idx] = (hp.hess[idx] - hm.hess[idx]) * inv_2eps;
        }
      }
    }
    for (int c = 0; c < dm; ++c) {
      for (int r = 0; r < dm; ++r) {
        dH[static_cast<std::size_t>(st + r) +
           PS * static_cast<std::size_t>(st + c)] +=
            lam_m * pen.S[static_cast<std::size_t>(r) +
                          DM * static_cast<std::size_t>(c)];
      }
    }

    const double tr_term = trace_sym_prod(drv.V_act, dH, P);
    drv.grad_rho[static_cast<std::size_t>(a)] =
        0.5 * lam_m * quad_m + 0.5 * tr_term -
        0.5 * pt.dlogdet_drho[static_cast<std::size_t>(m)];
    drv.J_cols[static_cast<std::size_t>(a)] = std::move(J_a);
    if (store_dH) {
      drv.dH_pen[static_cast<std::size_t>(a)] = std::move(dH);
    }
  }

  return drv;
}

// Compute Wood (2016) unconditional covariance matrix:
// V_uncond = V_model + J_theta * V_rho * J_theta^T + V_R
// where V_R uses symmetric square root R = V_model^{1/2} and exact Sylvester
// derivative (Q^T dR_a Q)_{ij} = (Q^T dV_a Q)_{ij} / (sqrt(mu_i) + sqrt(mu_j)).
inline std::vector<double> compute_wood_vcov_uncond(
    const ModelData& data,
    const RemlEval& best_pt,
    const std::vector<double>& rho_hat,
    const std::vector<int>& free_idx,
    const std::vector<double>& base_lambdas,
    int max_iter,
    double inner_tol,
    int n_threads) {
  const int P = data.P;
  const std::size_t PS = static_cast<std::size_t>(P);
  const int M_free = static_cast<int>(free_idx.size());

  RemlDerivs drv = eval_reml_derivs(data, best_pt, free_idx, false, n_threads);
  if (M_free == 0) {
    return drv.V_model;
  }

  // Compute Hessian H_rho (M_free x M_free) of V_reml(rho) at rho_hat
  // via central finite differences of the exact IFT gradient g_rho(rho)
  // (or central FD of V_reml if H_pen hit the spectral floor).
  const std::size_t MF = static_cast<std::size_t>(M_free);
  std::vector<double> H_rho(MF * MF, 0.0);
  const double h_fd = 1e-3;

  if (!best_pt.inner.dec.floored) {
    for (int a = 0; a < M_free; ++a) {
      std::vector<double> rho_p = rho_hat;
      std::vector<double> rho_m = rho_hat;
      rho_p[static_cast<std::size_t>(a)] += h_fd;
      rho_m[static_cast<std::size_t>(a)] -= h_fd;

      RemlEval pt_p = eval_reml_point(
          data, rho_p, free_idx, base_lambdas, best_pt.inner.theta,
          max_iter, inner_tol, false, n_threads);
      RemlEval pt_m = eval_reml_point(
          data, rho_m, free_idx, base_lambdas, best_pt.inner.theta,
          max_iter, inner_tol, false, n_threads);
      RemlDerivs dp = eval_reml_derivs(data, pt_p, free_idx, false, n_threads);
      RemlDerivs dm = eval_reml_derivs(data, pt_m, free_idx, false, n_threads);

      const double inv_2h = 0.5 / h_fd;
      for (int b = 0; b < M_free; ++b) {
        H_rho[static_cast<std::size_t>(b) + MF * static_cast<std::size_t>(a)] =
            (dp.grad_rho[static_cast<std::size_t>(b)] -
             dm.grad_rho[static_cast<std::size_t>(b)]) * inv_2h;
      }
    }
  } else {
    // Fallback: direct 2nd-order central FD of scalar V_reml(rho)
    const double h2 = 2e-2;
    const double v0 = best_pt.reml;
    std::vector<double> vp(MF, 0.0);
    std::vector<double> vm(MF, 0.0);
    for (int a = 0; a < M_free; ++a) {
      std::vector<double> rp = rho_hat;
      std::vector<double> rm = rho_hat;
      rp[static_cast<std::size_t>(a)] += h2;
      rm[static_cast<std::size_t>(a)] -= h2;
      vp[static_cast<std::size_t>(a)] = eval_reml_point(
          data, rp, free_idx, base_lambdas, best_pt.inner.theta,
          max_iter, inner_tol, false, n_threads).reml;
      vm[static_cast<std::size_t>(a)] = eval_reml_point(
          data, rm, free_idx, base_lambdas, best_pt.inner.theta,
          max_iter, inner_tol, false, n_threads).reml;
      H_rho[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(a)] =
          (vp[static_cast<std::size_t>(a)] - 2.0 * v0 +
           vm[static_cast<std::size_t>(a)]) / (h2 * h2);
    }
    for (int a = 0; a < M_free; ++a) {
      for (int b = a + 1; b < M_free; ++b) {
        std::vector<double> rpp = rho_hat;
        std::vector<double> rpm = rho_hat;
        std::vector<double> rmp = rho_hat;
        std::vector<double> rmm = rho_hat;
        rpp[static_cast<std::size_t>(a)] += h2;
        rpp[static_cast<std::size_t>(b)] += h2;
        rpm[static_cast<std::size_t>(a)] += h2;
        rpm[static_cast<std::size_t>(b)] -= h2;
        rmp[static_cast<std::size_t>(a)] -= h2;
        rmp[static_cast<std::size_t>(b)] += h2;
        rmm[static_cast<std::size_t>(a)] -= h2;
        rmm[static_cast<std::size_t>(b)] -= h2;
        const double vpp = eval_reml_point(
            data, rpp, free_idx, base_lambdas, best_pt.inner.theta,
            max_iter, inner_tol, false, n_threads).reml;
        const double vpm = eval_reml_point(
            data, rpm, free_idx, base_lambdas, best_pt.inner.theta,
            max_iter, inner_tol, false, n_threads).reml;
        const double vmp = eval_reml_point(
            data, rmp, free_idx, base_lambdas, best_pt.inner.theta,
            max_iter, inner_tol, false, n_threads).reml;
        const double vmm = eval_reml_point(
            data, rmm, free_idx, base_lambdas, best_pt.inner.theta,
            max_iter, inner_tol, false, n_threads).reml;
        const double hab = (vpp - vpm - vmp + vmm) / (4.0 * h2 * h2);
        H_rho[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(b)] = hab;
        H_rho[static_cast<std::size_t>(b) + MF * static_cast<std::size_t>(a)] = hab;
      }
    }
  }

  // Symmetrize H_rho and eigendecompose with Wood's PSD floor kRhoEvFloor
  for (int b = 0; b < M_free; ++b) {
    for (int a = b + 1; a < M_free; ++a) {
      const double avg =
          0.5 * (H_rho[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(b)] +
                 H_rho[static_cast<std::size_t>(b) + MF * static_cast<std::size_t>(a)]);
      H_rho[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(b)] = avg;
      H_rho[static_cast<std::size_t>(b) + MF * static_cast<std::size_t>(a)] = avg;
    }
  }
  std::vector<double> ev_r;
  std::vector<double> U_r;
  sym_eigen(H_rho, M_free, ev_r, U_r);

  std::vector<double> inv_sqrt_ev_r(MF, 0.0);
  for (int k = 0; k < M_free; ++k) {
    const double ek = std::max(ev_r[static_cast<std::size_t>(k)], kRhoEvFloor);
    inv_sqrt_ev_r[static_cast<std::size_t>(k)] = 1.0 / std::sqrt(ek);
  }

  std::vector<double> V_uncond = drv.V_model;

  // Term 1 (Kass-Steffey mean-shift): J_theta * V_rho * J_theta^T = sum_k u_k u_k^T
  // where u_k = inv_sqrt_ev_r[k] * sum_a U_r(a, k) * J_a
  std::vector<double> uk(PS, 0.0);
  for (int k = 0; k < M_free; ++k) {
    std::fill(uk.begin(), uk.end(), 0.0);
    const double wk = inv_sqrt_ev_r[static_cast<std::size_t>(k)];
    for (int a = 0; a < M_free; ++a) {
      const double coeff =
          wk * U_r[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(k)];
      const std::vector<double>& Ja = drv.J_cols[static_cast<std::size_t>(a)];
      for (std::size_t p = 0; p < PS; ++p) {
        uk[p] += coeff * Ja[p];
      }
    }
    for (int j = 0; j < P; ++j) {
      const double uj = uk[static_cast<std::size_t>(j)];
      for (int i = j; i < P; ++i) {
        V_uncond[static_cast<std::size_t>(i) + PS * static_cast<std::size_t>(j)] +=
            uk[static_cast<std::size_t>(i)] * uj;
      }
    }
  }

  // Term 2 (Wood 2016 symmetric matrix-square-root derivative V_R):
  // Computed on the active-subspace covariance V_act so zero-weight boundary
  // spline modes (eta_j -> -30) cannot amplify float64 noise into active SEs.
  // Identical to V_model on all well-conditioned interior fits.
  std::vector<double> mu_v;
  std::vector<double> Q_v;
  sym_eigen(drv.V_act, P, mu_v, Q_v);
  std::vector<double> sqrt_mu(PS, 0.0);
  for (int i = 0; i < P; ++i) {
    sqrt_mu[static_cast<std::size_t>(i)] =
        (mu_v[static_cast<std::size_t>(i)] > 1e-24)
            ? std::sqrt(mu_v[static_cast<std::size_t>(i)])
            : 0.0;
  }

  // Compute G_a = Q_v^T dR_a Q_v using Wood (2016) / mgcv Fisher-scoring
  // penalty derivative dH_a = lambda_m * S_m (exact at null d == 0 where J_a == 0,
  // and algebraically satisfies 0 <= V^{1/2} (lambda_m S_m) V^{1/2} <= I so V_R
  // can never blow up at a 3rd-derivative tail-separation fold).
  std::vector<std::vector<double>> G_list(MF);
  for (int a = 0; a < M_free; ++a) {
    const int m = free_idx[static_cast<std::size_t>(a)];
    const double lam_m = best_pt.lambdas[static_cast<std::size_t>(m)];
    const PenaltyTerm& pen = data.penalties[static_cast<std::size_t>(m)];
    const int st = pen.start;
    const int dm = pen.dim;
    const std::size_t DM = static_cast<std::size_t>(dm);

    // T_blk = (lam_m * S_m) * Q_v[st:st+dm, :]  (size dm x P)
    std::vector<double> T_blk(DM * PS, 0.0);
    for (int col = 0; col < P; ++col) {
      if (mu_v[static_cast<std::size_t>(col)] <= 1e-24) {
        continue;
      }
      for (int c = 0; c < dm; ++c) {
        const double qv =
            Q_v[static_cast<std::size_t>(st + c) + PS * static_cast<std::size_t>(col)];
        if (qv == 0.0) {
          continue;
        }
        const double lqv = lam_m * qv;
        for (int r = 0; r < dm; ++r) {
          T_blk[static_cast<std::size_t>(r) + DM * static_cast<std::size_t>(col)] +=
              pen.S[static_cast<std::size_t>(r) + DM * static_cast<std::size_t>(c)] * lqv;
        }
      }
    }

    // M_a = Q_v[st:st+dm, :]^T * T_blk, then Sylvester division
    std::vector<double> Ga(PS * PS, 0.0);
    for (int j = 0; j < P; ++j) {
      const double muj = mu_v[static_cast<std::size_t>(j)];
      if (muj <= 1e-24) {
        continue;
      }
      const double sj = sqrt_mu[static_cast<std::size_t>(j)];
      for (int i = j; i < P; ++i) {
        const double mui = mu_v[static_cast<std::size_t>(i)];
        if (mui <= 1e-24) {
          continue;
        }
        double dot = 0.0;
        for (int r = 0; r < dm; ++r) {
          dot += Q_v[static_cast<std::size_t>(st + r) + PS * static_cast<std::size_t>(i)] *
                 T_blk[static_cast<std::size_t>(r) + DM * static_cast<std::size_t>(j)];
        }
        const double si = sqrt_mu[static_cast<std::size_t>(i)];
        const double val = -(mui * muj / (si + sj)) * dot;
        Ga[static_cast<std::size_t>(i) + PS * static_cast<std::size_t>(j)] = val;
        Ga[static_cast<std::size_t>(j) + PS * static_cast<std::size_t>(i)] = val;
      }
    }
    G_list[static_cast<std::size_t>(a)] = std::move(Ga);
  }

  // Accumulate V_R_eig = sum_{k=0}^{M_free-1} Bk * Bk^T in eigenbasis (PSD!)
  std::vector<double> V_R_eig(PS * PS, 0.0);
  std::vector<double> Bk(PS * PS, 0.0);
  for (int k = 0; k < M_free; ++k) {
    std::fill(Bk.begin(), Bk.end(), 0.0);
    const double wk = inv_sqrt_ev_r[static_cast<std::size_t>(k)];
    for (int a = 0; a < M_free; ++a) {
      const double coeff =
          wk * U_r[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(k)];
      const std::vector<double>& Ga = G_list[static_cast<std::size_t>(a)];
      for (std::size_t idx = 0; idx < PS * PS; ++idx) {
        Bk[idx] += coeff * Ga[idx];
      }
    }
    // Bk is symmetric, so Bk * Bk^T = Bk * Bk
    std::vector<double> Bk2 = matmul(Bk, Bk, P);
    for (std::size_t idx = 0; idx < PS * PS; ++idx) {
      V_R_eig[idx] += Bk2[idx];
    }
  }

  // Transform V_R = Q_v * V_R_eig * Q_v^T and add to V_uncond (lower triangle)
  std::vector<double> tmp = matmul(Q_v, V_R_eig, P);
  for (int j = 0; j < P; ++j) {
    for (int i = j; i < P; ++i) {
      double s = 0.0;
      for (int r = 0; r < P; ++r) {
        s += tmp[static_cast<std::size_t>(i) + PS * static_cast<std::size_t>(r)] *
             Q_v[static_cast<std::size_t>(j) + PS * static_cast<std::size_t>(r)];
      }
      V_uncond[static_cast<std::size_t>(i) + PS * static_cast<std::size_t>(j)] += s;
    }
  }

  // Symmetrize upper triangle from lower triangle
  for (int j = 0; j < P; ++j) {
    for (int i = j + 1; i < P; ++i) {
      V_uncond[static_cast<std::size_t>(j) + PS * static_cast<std::size_t>(i)] =
          V_uncond[static_cast<std::size_t>(i) + PS * static_cast<std::size_t>(j)];
    }
  }

  return V_uncond;
}

inline cpp11::writable::doubles vec_to_dbl(const std::vector<double>& v) {
  cpp11::writable::doubles out(static_cast<R_xlen_t>(v.size()));
  for (std::size_t i = 0; i < v.size(); ++i) {
    out[static_cast<R_xlen_t>(i)] = v[i];
  }
  return out;
}

inline cpp11::writable::doubles_matrix<> vec_to_mat(
    const std::vector<double>& v, int nrow, int ncol) {
  cpp11::writable::doubles_matrix<> M(nrow, ncol);
  const std::size_t NR = static_cast<std::size_t>(nrow);
  for (int j = 0; j < ncol; ++j) {
    for (int i = 0; i < nrow; ++i) {
      M(i, j) = v[static_cast<std::size_t>(i) + NR * static_cast<std::size_t>(j)];
    }
  }
  return M;
}

} // namespace

} // namespace cppo

[[cpp11::register]]
cpp11::writable::list cppo_eval_cpp(cpp11::doubles theta,
                                    cpp11::doubles_matrix<> X_lp,
                                    cpp11::doubles_matrix<> Z,
                                    cpp11::doubles_matrix<> It_a,
                                    cpp11::doubles_matrix<> M_a,
                                    cpp11::doubles_matrix<> It_b,
                                    cpp11::integers obs_type,
                                    cpp11::doubles weights,
                                    cpp11::list S_list,
                                    cpp11::integers S_starts,
                                    cpp11::integers S_dims,
                                    cpp11::doubles lambdas) {
  cppo::ModelData data = cppo::extract_model_data(
      X_lp, Z, It_a, M_a, It_b, obs_type, weights,
      S_list, S_starts, S_dims, nullptr);

  if (static_cast<int>(theta.size()) != data.P) {
    cpp11::stop("Length of theta must equal P_lp + J + K_npo * J.");
  }
  if (static_cast<int>(lambdas.size()) != data.M) {
    cpp11::stop("Length of lambdas must equal length(S_list).");
  }

  std::vector<double> theta_v(static_cast<std::size_t>(data.P));
  for (int p = 0; p < data.P; ++p) {
    theta_v[static_cast<std::size_t>(p)] = theta[p];
  }
  std::vector<double> lam_v(static_cast<std::size_t>(data.M));
  for (int m = 0; m < data.M; ++m) {
    lam_v[static_cast<std::size_t>(m)] = lambdas[m];
  }

  cppo::EvalResult res = cppo::eval_objective(
      data, theta_v, lam_v, true, true, true, true, 1);

  cpp11::writable::list out(static_cast<R_xlen_t>(5));
  cpp11::writable::strings nms(static_cast<R_xlen_t>(5));

  out[0] = cpp11::as_sexp(static_cast<double>(res.nll));
  nms[0] = "nll";

  out[1] = cpp11::as_sexp(static_cast<double>(res.loglik));
  nms[1] = "loglik";

  out[2] = cppo::vec_to_dbl(res.grad);
  nms[2] = "grad";

  out[3] = cppo::vec_to_mat(res.hess, data.P, data.P);
  nms[3] = "hess";

  out[4] = cppo::vec_to_mat(res.score_mat, data.n, data.P);
  nms[4] = "score_mat";

  out.names() = nms;
  return out;
}

[[cpp11::register]]
cpp11::writable::list cppo_fit_cpp(cpp11::doubles theta_init,
                                   cpp11::doubles_matrix<> X_lp,
                                   cpp11::doubles_matrix<> Z,
                                   cpp11::doubles_matrix<> It_a,
                                   cpp11::doubles_matrix<> M_a,
                                   cpp11::doubles_matrix<> It_b,
                                   cpp11::integers obs_type,
                                   cpp11::doubles weights,
                                   cpp11::list S_list,
                                   cpp11::integers S_starts,
                                   cpp11::integers S_dims,
                                   cpp11::integers S_ranks,
                                   cpp11::doubles sp_init,
                                   cpp11::logicals sp_is_fixed,
                                   double sp_min,
                                   double sp_max,
                                   int max_iter,
                                   double tol,
                                   int max_reml_iter,
                                   double reml_tol,
                                   int n_threads) {
  cppo::ModelData data = cppo::extract_model_data(
      X_lp, Z, It_a, M_a, It_b, obs_type, weights,
      S_list, S_starts, S_dims, &S_ranks);

  if (static_cast<int>(theta_init.size()) != data.P) {
    cpp11::stop("Length of theta_init must equal P_lp + J + K_npo * J.");
  }
  if (static_cast<int>(sp_init.size()) != data.M ||
      static_cast<int>(sp_is_fixed.size()) != data.M) {
    cpp11::stop("Lengths of sp_init and sp_is_fixed must equal length(S_list).");
  }

  std::vector<double> theta0(static_cast<std::size_t>(data.P));
  for (int p = 0; p < data.P; ++p) {
    theta0[static_cast<std::size_t>(p)] = theta_init[p];
  }

  const double rho_min = std::log(std::max(sp_min, 1e-12));
  const double rho_max =
      std::max(rho_min, std::isfinite(sp_max) ? std::log(sp_max)
                                              : cppo::kDefaultRhoMax);

  std::vector<double> base_lambdas(static_cast<std::size_t>(data.M), 0.0);
  std::vector<int> free_idx;
  std::vector<double> rho_free;
  for (int m = 0; m < data.M; ++m) {
    const bool fixed = (sp_is_fixed[m] == TRUE);
    const double sp_val = sp_init[m];
    if (fixed) {
      base_lambdas[static_cast<std::size_t>(m)] = std::max(0.0, sp_val);
    } else {
      const double init_v =
          (std::isfinite(sp_val) && sp_val > 0.0) ? sp_val : 1.0;
      const double r0 = std::clamp(std::log(init_v), rho_min, rho_max);
      free_idx.push_back(m);
      rho_free.push_back(r0);
      base_lambdas[static_cast<std::size_t>(m)] = std::exp(r0);
    }
  }

  const int M_free = static_cast<int>(free_idx.size());
  const double inner_tol = std::min(tol, 1e-10);
  const int safe_threads = std::max(1, n_threads);
  int reml_iter = 0;

  cppo::RemlEval best_pt;
  std::vector<double> best_rho = rho_free;

  if (M_free == 0) {
    best_pt = cppo::eval_reml_point(
        data, rho_free, free_idx, base_lambdas, theta0,
        max_iter, tol, true, safe_threads);
  } else if (M_free == 1) {
    // 1D Laplace-REML: warm-started coarse scan + Brent's method on [rho_min, rho_max]
    std::vector<double> grid;
    grid.push_back(rho_min);
    const double lo_scan = std::max(rho_min, -4.0);
    const double hi_scan = std::min(rho_max, 12.0);
    if (hi_scan > lo_scan + 1e-6) {
      constexpr int n_mid = 7;
      for (int k = 0; k < n_mid; ++k) {
        grid.push_back(lo_scan + (hi_scan - lo_scan) *
                                     static_cast<double>(k) /
                                     static_cast<double>(n_mid - 1));
      }
    }
    grid.push_back(rho_free[0]);
    grid.push_back(rho_max);
    std::sort(grid.begin(), grid.end());
    std::vector<double> ugrid;
    for (double g : grid) {
      if (ugrid.empty() || g - ugrid.back() > 1e-6) {
        ugrid.push_back(g);
      }
    }

    std::vector<double> theta_warm = theta0;
    std::vector<double> g_vals(ugrid.size(), std::numeric_limits<double>::infinity());
    std::size_t best_k = 0;
    best_pt.reml = std::numeric_limits<double>::infinity();

    for (std::size_t k = 0; k < ugrid.size(); ++k) {
      std::vector<double> rv(1, ugrid[k]);
      cppo::RemlEval pt = cppo::eval_reml_point(
          data, rv, free_idx, base_lambdas, theta_warm,
          max_iter, inner_tol, false, safe_threads);
      ++reml_iter;
      theta_warm = pt.inner.theta;
      g_vals[k] = pt.reml;
      if (pt.reml < best_pt.reml) {
        best_pt = std::move(pt);
        best_rho[0] = ugrid[k];
        best_k = k;
      }
    }

    // Brent's minimization inside bracket surrounding best grid point
    if (ugrid.size() >= 2 && reml_iter < max_reml_iter) {
      double a = ugrid[(best_k > 0) ? (best_k - 1) : 0];
      double b = ugrid[(best_k + 1 < ugrid.size()) ? (best_k + 1) : (ugrid.size() - 1)];
      double x = best_rho[0];
      double w = x;
      double v = x;
      double fx = best_pt.reml;
      double fw = fx;
      double fv = fx;
      double d_step = 0.0;
      double e_step = 0.0;
      constexpr double kCGold = 0.38196601125010515179541316563436;
      const double brent_tol = std::max(1e-7, reml_tol);
      const int brent_limit = reml_iter + max_reml_iter;

      theta_warm = best_pt.inner.theta;
      while (reml_iter < brent_limit) {
        const double xm = 0.5 * (a + b);
        const double tol1 = brent_tol * std::abs(x) + 1e-7;
        const double tol2 = 2.0 * tol1;
        if (std::abs(x - xm) <= (tol2 - 0.5 * (b - a))) {
          break;
        }
        bool use_golden = true;
        if (std::abs(e_step) > tol1) {
          const double r_p = (x - w) * (fx - fv);
          double q_p = (x - v) * (fx - fw);
          double p_p = (x - v) * q_p - (x - w) * r_p;
          q_p = 2.0 * (q_p - r_p);
          if (q_p > 0.0) {
            p_p = -p_p;
          }
          q_p = std::abs(q_p);
          const double etemp = e_step;
          e_step = d_step;
          if (std::abs(p_p) < std::abs(0.5 * q_p * etemp) &&
              p_p > q_p * (a - x) && p_p < q_p * (b - x)) {
            d_step = p_p / q_p;
            const double u_cand = x + d_step;
            if ((u_cand - a) < tol2 || (b - u_cand) < tol2) {
              d_step = (xm >= x) ? tol1 : -tol1;
            }
            use_golden = false;
          }
        }
        if (use_golden) {
          e_step = (x >= xm) ? (a - x) : (b - x);
          d_step = kCGold * e_step;
        }
        const double u =
            (std::abs(d_step) >= tol1)
                ? (x + d_step)
                : (x + ((d_step >= 0.0) ? tol1 : -tol1));
        const double u_clamped = std::clamp(u, rho_min, rho_max);
        std::vector<double> rv(1, u_clamped);
        cppo::RemlEval pt = cppo::eval_reml_point(
            data, rv, free_idx, base_lambdas, theta_warm,
            max_iter, inner_tol, false, safe_threads);
        ++reml_iter;
        const double fu = pt.reml;
        if (fu < best_pt.reml) {
          best_pt = pt;
          best_rho[0] = u_clamped;
          theta_warm = pt.inner.theta;
        }
        if (fu <= fx) {
          if (u_clamped >= x) {
            a = x;
          } else {
            b = x;
          }
          v = w;
          fv = fw;
          w = x;
          fw = fx;
          x = u_clamped;
          fx = fu;
        } else {
          if (u_clamped < x) {
            a = u_clamped;
          } else {
            b = u_clamped;
          }
          if (fu <= fw || w == x) {
            v = w;
            fv = fw;
            w = u_clamped;
            fw = fu;
          } else if (fu <= fv || v == x || v == w) {
            v = u_clamped;
            fv = fu;
          }
        }
      }
    }

    // Final exact evaluation with score_mat at best_rho
    best_pt = cppo::eval_reml_point(
        data, best_rho, free_idx, base_lambdas, best_pt.inner.theta,
        max_iter, inner_tol, true, safe_threads);
  } else {
    // M_free >= 2: Box-constrained projected BFGS using exact IFT gradient
    const std::size_t MF = static_cast<std::size_t>(M_free);
    std::vector<double> rho = rho_free;
    cppo::RemlEval cur = cppo::eval_reml_point(
        data, rho, free_idx, base_lambdas, theta0,
        max_iter, inner_tol, false, safe_threads);
    ++reml_iter;
    best_pt = cur;
    best_rho = rho;

    auto compute_grad = [&](const cppo::RemlEval& pt,
                            const std::vector<double>& r_vec) {
      if (!pt.inner.dec.floored) {
        return cppo::eval_reml_derivs(data, pt, free_idx, false, safe_threads)
            .grad_rho;
      }
      // Central-FD fallback when Hessian hit spectral floor
      std::vector<double> g(MF, 0.0);
      constexpr double h = 1e-3;
      for (int a = 0; a < M_free; ++a) {
        std::vector<double> rp = r_vec;
        std::vector<double> rm = r_vec;
        rp[static_cast<std::size_t>(a)] += h;
        rm[static_cast<std::size_t>(a)] -= h;
        const double vp = cppo::eval_reml_point(
            data, rp, free_idx, base_lambdas, pt.inner.theta,
            max_iter, inner_tol, false, safe_threads).reml;
        const double vm = cppo::eval_reml_point(
            data, rm, free_idx, base_lambdas, pt.inner.theta,
            max_iter, inner_tol, false, safe_threads).reml;
        g[static_cast<std::size_t>(a)] = (vp - vm) / (2.0 * h);
      }
      return g;
    };

    std::vector<double> g = compute_grad(cur, rho);
    // Inverse Hessian BFGS matrix B (MF x MF), initialized to identity
    std::vector<double> B(MF * MF, 0.0);
    auto reset_B = [&]() {
      std::fill(B.begin(), B.end(), 0.0);
      for (int a = 0; a < M_free; ++a) {
        B[static_cast<std::size_t>(a) + MF * static_cast<std::size_t>(a)] = 1.0;
      }
    };
    reset_B();

    for (int outer = 0; outer < max_reml_iter; ++outer) {
      std::vector<double> pg(MF, 0.0);
      std::vector<int> active(MF, 0);
      for (int a = 0; a < M_free; ++a) {
        const std::size_t aa = static_cast<std::size_t>(a);
        if ((rho[aa] <= rho_min + 1e-12 && g[aa] > 0.0) ||
            (rho[aa] >= rho_max - 1e-12 && g[aa] < 0.0)) {
          active[aa] = 1;
          pg[aa] = 0.0;
        } else {
          pg[aa] = g[aa];
        }
      }
      if (cppo::vec_max_abs(pg) < reml_tol) {
        break;
      }

      // Compute projected BFGS direction p = -B_free * pg
      std::vector<double> p(MF, 0.0);
      for (int a = 0; a < M_free; ++a) {
        const std::size_t aa = static_cast<std::size_t>(a);
        if (active[aa]) {
          continue;
        }
        double s = 0.0;
        for (int b = 0; b < M_free; ++b) {
          const std::size_t bb = static_cast<std::size_t>(b);
          if (!active[bb]) {
            s += B[aa + MF * bb] * pg[bb];
          }
        }
        p[aa] = -s;
      }

      double slope = 0.0;
      for (std::size_t a = 0; a < MF; ++a) {
        slope += pg[a] * p[a];
      }
      if (!std::isfinite(slope) || slope >= -1e-15) {
        reset_B();
        slope = 0.0;
        for (std::size_t a = 0; a < MF; ++a) {
          p[a] = -pg[a];
          slope += pg[a] * p[a];
        }
      }

      const double p_max = cppo::vec_max_abs(p);
      if (p_max > 4.0) {
        const double sc = 4.0 / p_max;
        for (std::size_t a = 0; a < MF; ++a) {
          p[a] *= sc;
        }
      }

      auto run_linesearch = [&](const std::vector<double>& dir,
                                std::vector<double>& rho_out,
                                cppo::RemlEval& pt_out) -> bool {
        double alpha = 1.0;
        for (int ls = 0; ls < 16; ++ls) {
          rho_out.resize(MF);
          double dir_dot_g = 0.0;
          for (std::size_t a = 0; a < MF; ++a) {
            rho_out[a] = std::clamp(rho[a] + alpha * dir[a], rho_min, rho_max);
            dir_dot_g += g[a] * (rho_out[a] - rho[a]);
          }
          if (dir_dot_g >= 0.0) {
            return false;
          }
          pt_out = cppo::eval_reml_point(
              data, rho_out, free_idx, base_lambdas, cur.inner.theta,
              max_iter, inner_tol, false, safe_threads);
          ++reml_iter;
          if (pt_out.reml < best_pt.reml) {
            best_pt = pt_out;
            best_rho = rho_out;
          }
          if (std::isfinite(pt_out.reml) &&
              pt_out.reml <= cur.reml + 1e-4 * dir_dot_g) {
            return true;
          }
          alpha *= 0.5;
          if (alpha < 1e-6) {
            break;
          }
        }
        return false;
      };

      std::vector<double> rho_new;
      cppo::RemlEval pt_new;
      bool accepted = run_linesearch(p, rho_new, pt_new);
      if (!accepted) {
        reset_B();
        for (std::size_t a = 0; a < MF; ++a) {
          p[a] = -pg[a];
        }
        const double pm2 = cppo::vec_max_abs(p);
        if (pm2 > 2.0) {
          for (std::size_t a = 0; a < MF; ++a) {
            p[a] *= (2.0 / pm2);
          }
        }
        accepted = run_linesearch(p, rho_new, pt_new);
        if (!accepted) {
          break;
        }
      }

      std::vector<double> g_new = compute_grad(pt_new, rho_new);
      std::vector<double> s_vec(MF, 0.0);
      std::vector<double> y_vec(MF, 0.0);
      double sy = 0.0;
      double sn2 = 0.0;
      double yn2 = 0.0;
      for (std::size_t a = 0; a < MF; ++a) {
        s_vec[a] = rho_new[a] - rho[a];
        y_vec[a] = g_new[a] - g[a];
        sy += s_vec[a] * y_vec[a];
        sn2 += s_vec[a] * s_vec[a];
        yn2 += y_vec[a] * y_vec[a];
      }

      if (sy > 1e-10 * std::sqrt(sn2 * yn2)) {
        // Standard BFGS inverse Hessian update
        std::vector<double> By = cppo::matvec(B, M_free, y_vec);
        double yBy = 0.0;
        for (std::size_t a = 0; a < MF; ++a) {
          yBy += y_vec[a] * By[a];
        }
        const double inv_sy = 1.0 / sy;
        const double c1 = (sy + yBy) * inv_sy * inv_sy;
        for (int b = 0; b < M_free; ++b) {
          const std::size_t bb = static_cast<std::size_t>(b);
          for (int a = 0; a < M_free; ++a) {
            const std::size_t aa = static_cast<std::size_t>(a);
            B[aa + MF * bb] += c1 * s_vec[aa] * s_vec[bb] -
                               inv_sy * (By[aa] * s_vec[bb] + s_vec[aa] * By[bb]);
          }
        }
      }

      const double dv = std::abs(cur.reml - pt_new.reml);
      const double step_inf = cppo::vec_max_abs(s_vec);
      rho.swap(rho_new);
      g.swap(g_new);
      cur = std::move(pt_new);

      if (dv < reml_tol * 1e-2 * (1.0 + std::abs(cur.reml)) &&
          step_inf < 1e-4) {
        break;
      }
      if (reml_iter >= max_reml_iter * (M_free + 2)) {
        break;
      }
    }

    // Final exact evaluation with score_mat at best_rho
    best_pt = cppo::eval_reml_point(
        data, best_rho, free_idx, base_lambdas, best_pt.inner.theta,
        max_iter, inner_tol, true, safe_threads);
  }

  // Model covariance and Wood (2016) unconditional covariance
  const std::vector<double> vcov_model =
      cppo::invert_from_corr_decomp(best_pt.inner.dec, cppo::kCorrEvFloor);
  const std::vector<double> vcov_uncond =
      (M_free > 0)
          ? cppo::compute_wood_vcov_uncond(
                data, best_pt, best_rho, free_idx, base_lambdas,
                max_iter, inner_tol, safe_threads)
          : vcov_model;

  // Compute exact EDF and per-term EDF via F = I_P - V_model * S_total
  const int P = data.P;
  const std::size_t PS = static_cast<std::size_t>(P);
  std::vector<double> edf_param(PS, 1.0);
  for (int m = 0; m < data.M; ++m) {
    const double lam = best_pt.lambdas[static_cast<std::size_t>(m)];
    if (lam <= 0.0) {
      continue;
    }
    const cppo::PenaltyTerm& pt = data.penalties[static_cast<std::size_t>(m)];
    const int st = pt.start;
    const int dm = pt.dim;
    const std::size_t DM = static_cast<std::size_t>(dm);
    for (int a = 0; a < dm; ++a) {
      double dot = 0.0;
      for (int b = 0; b < dm; ++b) {
        dot += vcov_model[static_cast<std::size_t>(st + a) +
                          PS * static_cast<std::size_t>(st + b)] *
               pt.S[static_cast<std::size_t>(b) +
                    DM * static_cast<std::size_t>(a)];
      }
      edf_param[static_cast<std::size_t>(st + a)] -= lam * dot;
    }
  }

  double edf_total = 0.0;
  for (int p = 0; p < P; ++p) {
    edf_total += edf_param[static_cast<std::size_t>(p)];
  }
  edf_total = std::clamp(edf_total, 0.0, static_cast<double>(P));

  std::vector<double> edf_per_term(static_cast<std::size_t>(data.M), 0.0);
  for (int m = 0; m < data.M; ++m) {
    const cppo::PenaltyTerm& pt = data.penalties[static_cast<std::size_t>(m)];
    double s = 0.0;
    for (int a = 0; a < pt.dim; ++a) {
      s += edf_param[static_cast<std::size_t>(pt.start + a)];
    }
    edf_per_term[static_cast<std::size_t>(m)] =
        std::clamp(s, 0.0, static_cast<double>(pt.dim));
  }

  // Build GC-safe return list (every writable object rooted immediately into out;
  // scalars constructed exclusively via cpp11::as_sexp)
  cpp11::writable::list out(static_cast<R_xlen_t>(15));
  cpp11::writable::strings nms(static_cast<R_xlen_t>(15));

  out[0] = cppo::vec_to_dbl(best_pt.inner.theta);
  nms[0] = "theta";

  out[1] = cpp11::as_sexp(static_cast<double>(best_pt.inner.loglik));
  nms[1] = "loglik";

  out[2] = cpp11::as_sexp(static_cast<double>(best_pt.inner.nll_pen));
  nms[2] = "nll_pen";

  out[3] = cpp11::as_sexp(static_cast<double>(best_pt.inner.grad_norm));
  nms[3] = "grad_norm";

  out[4] = cppo::vec_to_mat(best_pt.inner.hess_pen, data.P, data.P);
  nms[4] = "hess_pen";

  out[5] = cppo::vec_to_mat(vcov_model, data.P, data.P);
  nms[5] = "vcov_model";

  out[6] = cppo::vec_to_mat(vcov_uncond, data.P, data.P);
  nms[6] = "vcov_uncond";

  out[7] = cppo::vec_to_mat(best_pt.inner.score_mat, data.n, data.P);
  nms[7] = "score_mat";

  out[8] = cppo::vec_to_dbl(best_pt.lambdas);
  nms[8] = "lambdas";

  out[9] = cpp11::as_sexp(static_cast<double>(edf_total));
  nms[9] = "edf";

  out[10] = cppo::vec_to_dbl(edf_per_term);
  nms[10] = "edf_per_term";

  out[11] = cpp11::as_sexp(static_cast<double>(best_pt.reml));
  nms[11] = "reml";

  out[12] = cpp11::as_sexp(static_cast<bool>(best_pt.inner.converged));
  nms[12] = "converged";

  out[13] = cpp11::as_sexp(static_cast<int>(best_pt.inner.iter));
  nms[13] = "iter";

  out[14] = cpp11::as_sexp(static_cast<int>(reml_iter));
  nms[14] = "reml_iter";

  out.names() = nms;
  return out;
}
