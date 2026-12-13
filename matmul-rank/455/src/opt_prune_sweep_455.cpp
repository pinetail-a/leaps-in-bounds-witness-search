#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr int NU = 20;
constexpr int NV = 25;
constexpr int NW = 20;

struct Factors {
    int r = 0;
    std::vector<double> U; // r * 20
    std::vector<double> V; // r * 25
    std::vector<double> W; // r * 20
    void resize(int rank) {
        r = rank;
        U.assign(rank * NU, 0.0);
        V.assign(rank * NV, 0.0);
        W.assign(rank * NW, 0.0);
    }
};

double exact_loss_direct(const Factors& f) {
    int r = f.r;
    double loss2 = 0.0;
    std::vector<double> UV(NV * r);
    std::vector<double> Fbc(NV * NW);
    for (int a = 0; a < NU; ++a) {
        int i = a / 5, j = a % 5;
        for (int b = 0; b < NV; ++b) {
            double* uv_row = &UV[b * r];
            for (int l = 0; l < r; ++l) {
                uv_row[l] = f.U[l * NU + a] * f.V[l * NV + b];
            }
        }
        std::fill(Fbc.begin(), Fbc.end(), 0.0);
        for (int b = 0; b < NV; ++b) {
            const double* uv_row = &UV[b * r];
            double* fbc_row = &Fbc[b * NW];
            for (int l = 0; l < r; ++l) {
                double coeff = uv_row[l];
                if (coeff == 0.0) continue;
                const double* wl = &f.W[l * NW];
                for (int c = 0; c < NW; ++c) {
                    fbc_row[c] += coeff * wl[c];
                }
            }
        }
        for (int b = 0; b < NV; ++b) {
            int j2 = b / 5, k = b % 5;
            const double* fbc_row = &Fbc[b * NW];
            for (int c = 0; c < NW; ++c) {
                double expected = (j == j2 && (c / 4) == k && (c % 4) == i) ? 1.0 : 0.0;
                double diff = fbc_row[c] - expected;
                loss2 += diff * diff;
            }
        }
    }
    return 0.5 * loss2;
}

double combined_penalty_loss(const Factors& f, double gamma, double M, int l_drop, double alpha) {
    double s_bound = 0.0;
    double s_prune = 0.0;
    auto acc = [&](const std::vector<double>& arr, int D) {
        for (int idx = 0; idx < static_cast<int>(arr.size()); ++idx) {
            int l = idx / D;
            double x = arr[idx];
            if (l == l_drop) {
                s_prune += x * x;
            } else if (gamma > 0.0) {
                double ax = std::abs(x);
                if (ax > M) {
                    double d = ax - M;
                    s_bound += d * d;
                }
            }
        }
    };
    acc(f.U, NU);
    acc(f.V, NV);
    acc(f.W, NW);
    return 0.5 * gamma * s_bound + 0.5 * alpha * s_prune;
}

double max_abs_entry(const Factors& f) {
    double m = 0.0;
    for (double x : f.U) m = std::max(m, std::abs(x));
    for (double x : f.V) m = std::max(m, std::abs(x));
    for (double x : f.W) m = std::max(m, std::abs(x));
    return m;
}

double max_triple_norm_prod(const Factors& f) {
    double mp = 0.0;
    for (int l = 0; l < f.r; ++l) {
        double nu = 0.0, nv = 0.0, nw = 0.0;
        for (int a = 0; a < NU; ++a) nu += f.U[l * NU + a] * f.U[l * NU + a];
        for (int b = 0; b < NV; ++b) nv += f.V[l * NV + b] * f.V[l * NV + b];
        for (int c = 0; c < NW; ++c) nw += f.W[l * NW + c] * f.W[l * NW + c];
        double prod = std::sqrt(nu) * std::sqrt(nv) * std::sqrt(nw);
        mp = std::max(mp, prod);
    }
    return mp;
}

void compute_gram(int r, int D, const double* A, std::vector<double>& G) {
    G.assign(r * r, 0.0);
    for (int l = 0; l < r; ++l) {
        const double* al = A + l * D;
        for (int m = l; m < r; ++m) {
            const double* am = A + m * D;
            double s = 0.0;
            for (int d = 0; d < D; ++d) s += al[d] * am[d];
            G[l * r + m] = s;
            G[m * r + l] = s;
        }
    }
}

void compute_cross_gram(int r, int D, const double* A, const double* B, std::vector<double>& out) {
    out.assign(r * r, 0.0);
    for (int l = 0; l < r; ++l) {
        const double* al = A + l * D;
        for (int m = 0; m < r; ++m) {
            const double* bm = B + m * D;
            double s = 0.0;
            for (int d = 0; d < D; ++d) s += al[d] * bm[d];
            out[l * r + m] = s;
        }
    }
}

void compute_mttkrp_U(const Factors& f, std::vector<double>& M) {
    int r = f.r;
    M.assign(r * NU, 0.0);
    for (int l = 0; l < r; ++l) {
        const double* vl = &f.V[l * NV];
        const double* wl = &f.W[l * NW];
        double* ml = &M[l * NU];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 5; ++j) {
                double s = 0.0;
                for (int k = 0; k < 5; ++k) s += vl[j * 5 + k] * wl[k * 4 + i];
                ml[i * 5 + j] = s;
            }
        }
    }
}

void compute_mttkrp_V(const Factors& f, std::vector<double>& M) {
    int r = f.r;
    M.assign(r * NV, 0.0);
    for (int l = 0; l < r; ++l) {
        const double* ul = &f.U[l * NU];
        const double* wl = &f.W[l * NW];
        double* ml = &M[l * NV];
        for (int j = 0; j < 5; ++j) {
            for (int k = 0; k < 5; ++k) {
                double s = 0.0;
                for (int i = 0; i < 4; ++i) s += ul[i * 5 + j] * wl[k * 4 + i];
                ml[j * 5 + k] = s;
            }
        }
    }
}

void compute_mttkrp_W(const Factors& f, std::vector<double>& M) {
    int r = f.r;
    M.assign(r * NW, 0.0);
    for (int l = 0; l < r; ++l) {
        const double* ul = &f.U[l * NU];
        const double* vl = &f.V[l * NV];
        double* ml = &M[l * NW];
        for (int k = 0; k < 5; ++k) {
            for (int i = 0; i < 4; ++i) {
                double s = 0.0;
                for (int j = 0; j < 5; ++j) s += ul[i * 5 + j] * vl[j * 5 + k];
                ml[k * 4 + i] = s;
            }
        }
    }
}

void matmul_rr_rD(int r, int D, const double* K, const double* A, double* out) {
    std::fill(out, out + r * D, 0.0);
    for (int l = 0; l < r; ++l) {
        const double* kl = K + l * r;
        double* ol = out + l * D;
        for (int m = 0; m < r; ++m) {
            double c = kl[m];
            if (c == 0.0) continue;
            const double* am = A + m * D;
            for (int d = 0; d < D; ++d) ol[d] += c * am[d];
        }
    }
}

void add_matmul_rr_rD(int r, int D, const double* K, const double* A, double* out) {
    for (int l = 0; l < r; ++l) {
        const double* kl = K + l * r;
        double* ol = out + l * D;
        for (int m = 0; m < r; ++m) {
            double c = kl[m];
            if (c == 0.0) continue;
            const double* am = A + m * D;
            for (int d = 0; d < D; ++d) ol[d] += c * am[d];
        }
    }
}

void balance_norms(Factors& f) {
    int r = f.r;
    for (int l = 0; l < r; ++l) {
        double nu = 0.0, nv = 0.0, nw = 0.0;
        for (int a = 0; a < NU; ++a) nu += f.U[l * NU + a] * f.U[l * NU + a];
        for (int b = 0; b < NV; ++b) nv += f.V[l * NV + b] * f.V[l * NV + b];
        for (int c = 0; c < NW; ++c) nw += f.W[l * NW + c] * f.W[l * NW + c];
        nu = std::sqrt(nu); nv = std::sqrt(nv); nw = std::sqrt(nw);
        double prod = nu * nv * nw;
        if (prod > 1e-30) {
            double target = std::cbrt(prod);
            double su = target / nu, sv = target / nv, sw = target / nw;
            for (int a = 0; a < NU; ++a) f.U[l * NU + a] *= su;
            for (int b = 0; b < NV; ++b) f.V[l * NV + b] *= sv;
            for (int c = 0; c < NW; ++c) f.W[l * NW + c] *= sw;
        }
    }
}

struct LMWorkspace {
    std::vector<double> GU, GV, GW;
    std::vector<double> GVW, GUW, GUV;
    std::vector<double> DU, DV, DW;
    std::vector<double> K;
    std::vector<double> MU, MV, MW;
    Factors inv_diag;
    void ensure_size(int max_r) {
        size_t rr = static_cast<size_t>(max_r) * max_r;
        GVW.resize(rr); GUW.resize(rr); GUV.resize(rr); K.resize(rr);
    }
};

void compute_gradient_and_precond(const Factors& f, double gamma, double M,
                                  int l_drop, double alpha, double lambda,
                                  Factors& g, LMWorkspace& ws) {
    int r = f.r;
    g.resize(r);
    ws.inv_diag.resize(r);

    compute_gram(r, NU, f.U.data(), ws.GU);
    compute_gram(r, NV, f.V.data(), ws.GV);
    compute_gram(r, NW, f.W.data(), ws.GW);
    compute_mttkrp_U(f, ws.MU);
    compute_mttkrp_V(f, ws.MV);
    compute_mttkrp_W(f, ws.MW);

    for (int i = 0; i < r * r; ++i) {
        ws.GVW[i] = ws.GV[i] * ws.GW[i];
        ws.GUW[i] = ws.GU[i] * ws.GW[i];
        ws.GUV[i] = ws.GU[i] * ws.GV[i];
    }

    matmul_rr_rD(r, NU, ws.GVW.data(), f.U.data(), g.U.data());
    for (int i = 0; i < r * NU; ++i) {
        g.U[i] -= ws.MU[i];
        double x = f.U[i];
        int l = i / NU;
        double pen_h = 0.0;
        if (l == l_drop) {
            g.U[i] += alpha * x;
            pen_h = alpha;
        } else if (gamma > 0.0 && std::abs(x) > M) {
            g.U[i] += gamma * (x > 0.0 ? (x - M) : (x + M));
            pen_h = gamma;
        }
        double d = ws.GVW[l * r + l] + lambda + pen_h;
        ws.inv_diag.U[i] = 1.0 / std::max(d, 1e-18);
    }

    matmul_rr_rD(r, NV, ws.GUW.data(), f.V.data(), g.V.data());
    for (int i = 0; i < r * NV; ++i) {
        g.V[i] -= ws.MV[i];
        double x = f.V[i];
        int l = i / NV;
        double pen_h = 0.0;
        if (l == l_drop) {
            g.V[i] += alpha * x;
            pen_h = alpha;
        } else if (gamma > 0.0 && std::abs(x) > M) {
            g.V[i] += gamma * (x > 0.0 ? (x - M) : (x + M));
            pen_h = gamma;
        }
        double d = ws.GUW[l * r + l] + lambda + pen_h;
        ws.inv_diag.V[i] = 1.0 / std::max(d, 1e-18);
    }

    matmul_rr_rD(r, NW, ws.GUV.data(), f.W.data(), g.W.data());
    for (int i = 0; i < r * NW; ++i) {
        g.W[i] -= ws.MW[i];
        double x = f.W[i];
        int l = i / NW;
        double pen_h = 0.0;
        if (l == l_drop) {
            g.W[i] += alpha * x;
            pen_h = alpha;
        } else if (gamma > 0.0 && std::abs(x) > M) {
            g.W[i] += gamma * (x > 0.0 ? (x - M) : (x + M));
            pen_h = gamma;
        }
        double d = ws.GUV[l * r + l] + lambda + pen_h;
        ws.inv_diag.W[i] = 1.0 / std::max(d, 1e-18);
    }
}

void compute_hv(const Factors& f, const LMWorkspace& ws, const Factors& p, double lambda,
                double gamma, double M, int l_drop, double alpha,
                Factors& hp, LMWorkspace& mut_ws) {
    int r = f.r;
    compute_cross_gram(r, NU, f.U.data(), p.U.data(), mut_ws.DU);
    compute_cross_gram(r, NV, f.V.data(), p.V.data(), mut_ws.DV);
    compute_cross_gram(r, NW, f.W.data(), p.W.data(), mut_ws.DW);

    matmul_rr_rD(r, NU, ws.GVW.data(), p.U.data(), hp.U.data());
    for (int i = 0; i < r * r; ++i) mut_ws.K[i] = mut_ws.DV[i] * ws.GW[i] + ws.GV[i] * mut_ws.DW[i];
    add_matmul_rr_rD(r, NU, mut_ws.K.data(), f.U.data(), hp.U.data());
    for (int i = 0; i < r * NU; ++i) {
        int l = i / NU;
        double pen = (l == l_drop) ? alpha : ((gamma > 0.0 && std::abs(f.U[i]) > M) ? gamma : 0.0);
        hp.U[i] += (lambda + pen) * p.U[i];
    }

    matmul_rr_rD(r, NV, ws.GUW.data(), p.V.data(), hp.V.data());
    for (int i = 0; i < r * r; ++i) mut_ws.K[i] = mut_ws.DU[i] * ws.GW[i] + ws.GU[i] * mut_ws.DW[i];
    add_matmul_rr_rD(r, NV, mut_ws.K.data(), f.V.data(), hp.V.data());
    for (int i = 0; i < r * NV; ++i) {
        int l = i / NV;
        double pen = (l == l_drop) ? alpha : ((gamma > 0.0 && std::abs(f.V[i]) > M) ? gamma : 0.0);
        hp.V[i] += (lambda + pen) * p.V[i];
    }

    matmul_rr_rD(r, NW, ws.GUV.data(), p.W.data(), hp.W.data());
    for (int i = 0; i < r * r; ++i) mut_ws.K[i] = mut_ws.DU[i] * ws.GV[i] + ws.GU[i] * mut_ws.DV[i];
    add_matmul_rr_rD(r, NW, mut_ws.K.data(), f.W.data(), hp.W.data());
    for (int i = 0; i < r * NW; ++i) {
        int l = i / NW;
        double pen = (l == l_drop) ? alpha : ((gamma > 0.0 && std::abs(f.W[i]) > M) ? gamma : 0.0);
        hp.W[i] += (lambda + pen) * p.W[i];
    }
}

inline double dot_factors(const Factors& a, const Factors& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.U.size(); ++i) s += a.U[i] * b.U[i];
    for (size_t i = 0; i < a.V.size(); ++i) s += a.V[i] * b.V[i];
    for (size_t i = 0; i < a.W.size(); ++i) s += a.W[i] * b.W[i];
    return s;
}

void pcg_solve_lm(const Factors& f, const LMWorkspace& ws, const Factors& g, double lambda,
                  double gamma, double M, int l_drop, double alpha,
                  int max_cg, double cg_rel_tol, Factors& p, LMWorkspace& mut_ws) {
    int r = f.r;
    p.resize(r);
    Factors r_vec = g;
    for (auto& x : r_vec.U) x = -x;
    for (auto& x : r_vec.V) x = -x;
    for (auto& x : r_vec.W) x = -x;

    Factors z_vec;
    z_vec.resize(r);
    for (size_t i = 0; i < r_vec.U.size(); ++i) z_vec.U[i] = ws.inv_diag.U[i] * r_vec.U[i];
    for (size_t i = 0; i < r_vec.V.size(); ++i) z_vec.V[i] = ws.inv_diag.V[i] * r_vec.V[i];
    for (size_t i = 0; i < r_vec.W.size(); ++i) z_vec.W[i] = ws.inv_diag.W[i] * r_vec.W[i];

    Factors d_vec = z_vec;
    Factors Hd;
    Hd.resize(r);

    double rz = dot_factors(r_vec, z_vec);
    double rz0 = rz;
    if (rz0 < 1e-34) return;

    for (int it = 0; it < max_cg; ++it) {
        compute_hv(f, ws, d_vec, lambda, gamma, M, l_drop, alpha, Hd, mut_ws);
        double dHd = dot_factors(d_vec, Hd);
        if (dHd <= 1e-34) break;
        double step_a = rz / dHd;
        for (size_t i = 0; i < p.U.size(); ++i) {
            p.U[i] += step_a * d_vec.U[i];
            r_vec.U[i] -= step_a * Hd.U[i];
            z_vec.U[i] = ws.inv_diag.U[i] * r_vec.U[i];
        }
        for (size_t i = 0; i < p.V.size(); ++i) {
            p.V[i] += step_a * d_vec.V[i];
            r_vec.V[i] -= step_a * Hd.V[i];
            z_vec.V[i] = ws.inv_diag.V[i] * r_vec.V[i];
        }
        for (size_t i = 0; i < p.W.size(); ++i) {
            p.W[i] += step_a * d_vec.W[i];
            r_vec.W[i] -= step_a * Hd.W[i];
            z_vec.W[i] = ws.inv_diag.W[i] * r_vec.W[i];
        }
        double rz_new = dot_factors(r_vec, z_vec);
        if (rz_new <= cg_rel_tol * rz0) break;
        double beta = rz_new / rz;
        for (size_t i = 0; i < d_vec.U.size(); ++i) d_vec.U[i] = z_vec.U[i] + beta * d_vec.U[i];
        for (size_t i = 0; i < d_vec.V.size(); ++i) d_vec.V[i] = z_vec.V[i] + beta * d_vec.V[i];
        for (size_t i = 0; i < d_vec.W.size(); ++i) d_vec.W[i] = z_vec.W[i] + beta * d_vec.W[i];
        rz = rz_new;
    }
}

bool self_test() {
    std::mt19937_64 rng(42);
    std::normal_distribution<double> nd(0.0, 0.5);
    Factors f;
    f.resize(12);
    for (auto& x : f.U) x = nd(rng);
    for (auto& x : f.V) x = nd(rng);
    for (auto& x : f.W) x = nd(rng);

    const double gamma = 0.02, M = 0.5, alpha = 0.5;
    const int l_drop = 3;
    Factors g;
    LMWorkspace ws;
    ws.ensure_size(12);
    compute_gradient_and_precond(f, gamma, M, l_drop, alpha, 0.1, g, ws);

    const double eps = 1e-5;
    double max_rel = 0.0;
    for (int idx = 0; idx < 30; ++idx) {
        size_t i = (idx < 5) ? (l_drop * NU + idx) : ((idx * 37) % f.U.size());
        double orig = f.U[i];
        f.U[i] = orig + eps; double lp = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.U[i] = orig - eps; double lm = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.U[i] = orig;
        double fd = (lp - lm) / (2.0 * eps);
        double rel = std::abs(fd - g.U[i]) / std::max(1.0, std::abs(fd));
        max_rel = std::max(max_rel, rel);
    }
    for (int idx = 0; idx < 20; ++idx) {
        size_t i = (idx < 5) ? (l_drop * NV + idx) : ((idx * 43) % f.V.size());
        double orig = f.V[i];
        f.V[i] = orig + eps; double lp = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.V[i] = orig - eps; double lm = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.V[i] = orig;
        double fd = (lp - lm) / (2.0 * eps);
        double rel = std::abs(fd - g.V[i]) / std::max(1.0, std::abs(fd));
        max_rel = std::max(max_rel, rel);
    }
    for (int idx = 0; idx < 20; ++idx) {
        size_t i = (idx < 5) ? (l_drop * NW + idx) : ((idx * 41) % f.W.size());
        double orig = f.W[i];
        f.W[i] = orig + eps; double lp = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.W[i] = orig - eps; double lm = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.W[i] = orig;
        double fd = (lp - lm) / (2.0 * eps);
        double rel = std::abs(fd - g.W[i]) / std::max(1.0, std::abs(fd));
        max_rel = std::max(max_rel, rel);
    }

    Factors p, q, hp, hq;
    p.resize(12); q.resize(12); hp.resize(12); hq.resize(12);
    for (auto& x : p.U) x = nd(rng);
    for (auto& x : p.V) x = nd(rng);
    for (auto& x : p.W) x = nd(rng);
    for (auto& x : q.U) x = nd(rng);
    for (auto& x : q.V) x = nd(rng);
    for (auto& x : q.W) x = nd(rng);
    compute_hv(f, ws, p, 0.1, gamma, M, l_drop, alpha, hp, ws);
    compute_hv(f, ws, q, 0.1, gamma, M, l_drop, alpha, hq, ws);
    double pq = dot_factors(p, hq);
    double qp = dot_factors(q, hp);
    double sym_rel = std::abs(pq - qp) / std::max(1.0, std::abs(pq));

    std::cout << "Self-test <4,5,5> (bounded prune sweep): grad_max_rel=" << max_rel
              << ", H_sym_rel=" << sym_rel << "\n";
    return (max_rel < 1e-7) && (sym_rel < 1e-12);
}

Factors load_start(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        std::cerr << "Failed to open " << path << "\n";
        std::exit(1);
    }
    std::vector<std::array<double, NU>> us;
    std::vector<std::array<double, NV>> vs;
    std::vector<std::array<double, NW>> ws;
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ';', ' ');
        std::istringstream iss(line);
        std::array<double, NU> u{};
        std::array<double, NV> v{};
        std::array<double, NW> w{};
        for (int i = 0; i < NU; ++i) iss >> u[i];
        for (int i = 0; i < NV; ++i) iss >> v[i];
        for (int i = 0; i < NW; ++i) iss >> w[i];
        if (!iss) continue;
        us.push_back(u); vs.push_back(v); ws.push_back(w);
    }
    Factors f;
    f.resize(static_cast<int>(us.size()));
    for (int l = 0; l < f.r; ++l) {
        std::copy(us[l].begin(), us[l].end(), &f.U[l * NU]);
        std::copy(vs[l].begin(), vs[l].end(), &f.V[l * NV]);
        std::copy(ws[l].begin(), ws[l].end(), &f.W[l * NW]);
    }
    return f;
}

void save_factors(const std::string& path, const Factors& f) {
    std::ofstream ofs(path);
    ofs << std::setprecision(17);
    for (int l = 0; l < f.r; ++l) {
        for (int a = 0; a < NU; ++a) ofs << (a ? " " : "") << f.U[l * NU + a];
        ofs << " ; ";
        for (int b = 0; b < NV; ++b) ofs << (b ? " " : "") << f.V[l * NV + b];
        ofs << " ; ";
        for (int c = 0; c < NW; ++c) ofs << (c ? " " : "") << f.W[l * NW + c];
        ofs << "\n";
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: opt_prune_sweep_455 <start_76.txt> <out_dir> <seconds>\n";
        return 2;
    }
    if (!self_test()) {
        std::cerr << "ERROR: Self-test failed!\n";
        return 1;
    }

    std::string start_path = argv[1];
    std::string out_dir = argv[2];
    double max_seconds = std::atof(argv[3]);
    std::filesystem::create_directories(out_dir);

    Factors start76 = load_start(start_path);
    if (start76.r < 2) {
        std::cerr << "ERROR: Invalid start rank " << start76.r << "\n";
        return 1;
    }
    int r_full = start76.r;
    int r_target = r_full - 1;
    std::cout << "Loaded start rank=" << r_full << ", direct loss=" << exact_loss_direct(start76)
              << "; systematic bounded sweep to rank=" << r_target
              << " (gamma=0.02, M=1.5) for " << max_seconds << "s\n";

    static constexpr double kSigmas[3] = {0.08, 0.12, 0.16};
    static constexpr double kAlphas[5] = {0.002, 0.02, 0.2, 2.0, 20.0};
    static constexpr double kBoundGamma = 0.02;
    static constexpr double kBoundM = 1.5;

    std::atomic<uint64_t> trial_counter{0};
    std::atomic<uint64_t> saved_counter{0};
    double global_best_loss = 1e30;
    double global_saved_loss = 1e30;
    double best_max_abs = 0.0;
    double best_max_prod = 0.0;
    std::vector<double> best_losses;
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x5a4b3c2d1e0f9876ULL ^ (static_cast<uint64_t>(tid + 1) * 0xbf58476d1ce4e5b9ULL));
        std::normal_distribution<double> nd(0.0, 1.0);

        LMWorkspace ws;
        ws.ensure_size(r_full);

        Factors f76, trial76, g76, p76;
        f76.resize(r_full);
        trial76.resize(r_full);
        g76.resize(r_full);
        p76.resize(r_full);

        Factors f75, trial75, g75, p75;
        f75.resize(r_target);
        trial75.resize(r_target);
        g75.resize(r_target);
        p75.resize(r_target);

        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_seconds) break;

            uint64_t trial_id = trial_counter.fetch_add(1);
            int l_drop = static_cast<int>(trial_id % static_cast<uint64_t>(r_full));
            double sigma = kSigmas[trial_id % 3];

            for (size_t i = 0; i < start76.U.size(); ++i) f76.U[i] = start76.U[i] + sigma * nd(rng);
            for (size_t i = 0; i < start76.V.size(); ++i) f76.V[i] = start76.V[i] + sigma * nd(rng);
            for (size_t i = 0; i < start76.W.size(); ++i) f76.W[i] = start76.W[i] + sigma * nd(rng);

            double lambda = 1e-2;
            for (int stage = 0; stage < 5; ++stage) {
                double alpha = kAlphas[stage];
                double raw_loss = exact_loss_direct(f76);
                double cur_obj = raw_loss + combined_penalty_loss(f76, kBoundGamma, kBoundM, l_drop, alpha);
                lambda = std::min(lambda, 1e-2);

                for (int step = 0; step < 80; ++step) {
                    elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (elapsed >= max_seconds || lambda > 1e8) break;

                    compute_gradient_and_precond(f76, kBoundGamma, kBoundM, l_drop, alpha, lambda, g76, ws);
                    int cg_iters = (raw_loss > 1e-3) ? 60 : 120;
                    double cg_tol = (raw_loss > 1e-4) ? 1e-5 : 1e-9;
                    pcg_solve_lm(f76, ws, g76, lambda, kBoundGamma, kBoundM, l_drop, alpha, cg_iters, cg_tol, p76, ws);

                    for (size_t i = 0; i < f76.U.size(); ++i) trial76.U[i] = f76.U[i] + p76.U[i];
                    for (size_t i = 0; i < f76.V.size(); ++i) trial76.V[i] = f76.V[i] + p76.V[i];
                    for (size_t i = 0; i < f76.W.size(); ++i) trial76.W[i] = f76.W[i] + p76.W[i];

                    double next_raw = exact_loss_direct(trial76);
                    double next_obj = next_raw + combined_penalty_loss(trial76, kBoundGamma, kBoundM, l_drop, alpha);
                    if (next_obj < cur_obj) {
                        f76.U.swap(trial76.U); f76.V.swap(trial76.V); f76.W.swap(trial76.W);
                        raw_loss = next_raw;
                        cur_obj = next_obj;
                        lambda = std::max(1e-13, lambda * 0.4);
                    } else {
                        lambda = std::min(1e8, lambda * 4.0);
                    }
                }
            }

            elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_seconds) break;

            int dst = 0;
            for (int l = 0; l < r_full; ++l) {
                if (l == l_drop) continue;
                std::copy(&f76.U[l * NU], &f76.U[(l + 1) * NU], &f75.U[dst * NU]);
                std::copy(&f76.V[l * NV], &f76.V[(l + 1) * NV], &f75.V[dst * NV]);
                std::copy(&f76.W[l * NW], &f76.W[(l + 1) * NW], &f75.W[dst * NW]);
                ++dst;
            }

            double raw_loss = exact_loss_direct(f75);
            double eff_gamma = kBoundGamma;
            double cur_obj = raw_loss + combined_penalty_loss(f75, eff_gamma, kBoundM, -1, 0.0);
            lambda = 1e-2;
            int accepted = 0;

            for (int step = 0; step < 400; ++step) {
                elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_seconds || lambda > 1e8 || raw_loss < 1e-24) break;

                if (eff_gamma > 0.0 && raw_loss < 1e-6 && max_abs_entry(f75) < 3.0) {
                    eff_gamma = 0.0;
                    cur_obj = raw_loss;
                    lambda = std::min(lambda, 1e-5);
                }

                compute_gradient_and_precond(f75, eff_gamma, kBoundM, -1, 0.0, lambda, g75, ws);
                int cg_iters = (raw_loss > 1e-3) ? 80 : 120;
                double cg_tol = (raw_loss > 1e-4) ? 1e-5 : 1e-10;
                pcg_solve_lm(f75, ws, g75, lambda, eff_gamma, kBoundM, -1, 0.0, cg_iters, cg_tol, p75, ws);

                for (size_t i = 0; i < f75.U.size(); ++i) trial75.U[i] = f75.U[i] + p75.U[i];
                for (size_t i = 0; i < f75.V.size(); ++i) trial75.V[i] = f75.V[i] + p75.V[i];
                for (size_t i = 0; i < f75.W.size(); ++i) trial75.W[i] = f75.W[i] + p75.W[i];

                double next_raw = exact_loss_direct(trial75);
                double next_obj = next_raw + combined_penalty_loss(trial75, eff_gamma, kBoundM, -1, 0.0);
                if (next_obj < cur_obj) {
                    f75.U.swap(trial75.U); f75.V.swap(trial75.V); f75.W.swap(trial75.W);
                    raw_loss = next_raw;
                    cur_obj = next_obj;
                    lambda = std::max(1e-13, lambda * 0.4);
                    ++accepted;
                    if ((accepted % 25) == 0 && eff_gamma == 0.0) balance_norms(f75);
                } else {
                    lambda = std::min(1e8, lambda * 4.0);
                }
            }

            if (raw_loss < 1e-8) {
                for (int pol = 0; pol < 200 && raw_loss > 1e-22; ++pol) {
                    compute_gradient_and_precond(f75, 0.0, kBoundM, -1, 0.0, lambda, g75, ws);
                    pcg_solve_lm(f75, ws, g75, lambda, 0.0, kBoundM, -1, 0.0, 150, 1e-12, p75, ws);
                    for (size_t i = 0; i < f75.U.size(); ++i) trial75.U[i] = f75.U[i] + p75.U[i];
                    for (size_t i = 0; i < f75.V.size(); ++i) trial75.V[i] = f75.V[i] + p75.V[i];
                    for (size_t i = 0; i < f75.W.size(); ++i) trial75.W[i] = f75.W[i] + p75.W[i];
                    double next_raw = exact_loss_direct(trial75);
                    if (next_raw < raw_loss) {
                        f75.U.swap(trial75.U); f75.V.swap(trial75.V); f75.W.swap(trial75.W);
                        raw_loss = next_raw;
                        lambda = std::max(1e-15, lambda * 0.4);
                    } else {
                        lambda = std::min(1e8, lambda * 4.0);
                        if (lambda >= 1e7) break;
                    }
                }
                uint64_t sid = saved_counter.fetch_add(1) + 1;
                std::string fn = out_dir + "/lm_r" + std::to_string(r_target) + "_" + std::to_string(sid) + ".txt";
                save_factors(fn, f75);
                #pragma omp critical
                {
                    std::cout << std::setprecision(10)
                              << "[t=" << elapsed << "s, tid=" << tid
                              << ", max|x|=" << max_abs_entry(f75)
                              << ", max_prod=" << max_triple_norm_prod(f75)
                              << "] CONVERGED! raw_loss=" << raw_loss << " saved to " << fn << std::endl;
                }
            }

            double ma = max_abs_entry(f75);
            double mp = max_triple_norm_prod(f75);
            #pragma omp critical
            {
                best_losses.push_back(raw_loss);
                if (raw_loss < global_best_loss) {
                    global_best_loss = raw_loss;
                    best_max_abs = ma;
                    best_max_prod = mp;
                    if (raw_loss <= 0.98 * global_saved_loss || raw_loss < 1e-6) {
                        global_saved_loss = raw_loss;
                        save_factors(out_dir + "/best_so_far.txt", f75);
                    }
                    std::cout << std::setprecision(10)
                              << "[t=" << elapsed << "s, tid=" << tid << ", trial=" << trial_id
                              << ", sigma=" << sigma << ", l_drop=" << l_drop
                              << ", max|x|=" << ma << ", max_prod=" << mp
                              << "] new best raw_loss=" << global_best_loss << std::endl;
                }
            }
        }
    }

    std::sort(best_losses.begin(), best_losses.end());
    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::setprecision(10)
              << "Done in " << elapsed << "s. Total trials=" << best_losses.size()
              << ", best_loss=" << global_best_loss
              << ", best_max_abs=" << best_max_abs
              << ", best_max_prod=" << best_max_prod << "\n";
    if (!best_losses.empty()) {
        std::cout << "Top 10 trial losses: ";
        for (size_t i = 0; i < std::min<size_t>(10, best_losses.size()); ++i) {
            std::cout << best_losses[i] << (i + 1 < std::min<size_t>(10, best_losses.size()) ? ", " : "\n");
        }
    }
    return 0;
}
