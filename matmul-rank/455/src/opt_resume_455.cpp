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

    const double gamma = 1e-2, M = 0.5, alpha = 0.0;
    const int l_drop = -1;
    Factors g;
    LMWorkspace ws;
    ws.ensure_size(12);
    compute_gradient_and_precond(f, gamma, M, l_drop, alpha, 0.1, g, ws);

    const double eps = 1e-5;
    double max_rel = 0.0;
    for (int idx = 0; idx < 20; ++idx) {
        size_t i = (idx * 37) % f.U.size();
        double orig = f.U[i];
        f.U[i] = orig + eps; double lp = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.U[i] = orig - eps; double lm = exact_loss_direct(f) + combined_penalty_loss(f, gamma, M, l_drop, alpha);
        f.U[i] = orig;
        double fd = (lp - lm) / (2.0 * eps);
        double rel = std::abs(fd - g.U[i]) / std::max(1.0, std::abs(fd));
        max_rel = std::max(max_rel, rel);
    }
    for (int idx = 0; idx < 20; ++idx) {
        size_t i = (idx * 41) % f.W.size();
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

    std::cout << "Self-test <4,5,5> (resume LM): grad_max_rel=" << max_rel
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
        std::cerr << "Usage: opt_resume_455 <init_75.txt> <out_dir> <seconds>\n";
        return 2;
    }
    if (!self_test()) {
        std::cerr << "ERROR: Self-test failed!\n";
        return 1;
    }

    std::string init_path = argv[1];
    std::string out_dir = argv[2];
    double max_seconds = std::atof(argv[3]);
    std::filesystem::create_directories(out_dir);

    Factors init_f = load_start(init_path);
    double init_loss = exact_loss_direct(init_f);
    double init_max_abs = max_abs_entry(init_f);
    double init_max_prod = max_triple_norm_prod(init_f);
    std::cout << std::setprecision(10)
              << "Loaded init rank=" << init_f.r
              << ", raw_loss=" << init_loss
              << ", max|x|=" << init_max_abs
              << ", max_triple_norm_prod=" << init_max_prod
              << "; running resume/basin-hopping for " << max_seconds << "s\n";

    std::atomic<uint64_t> trial_counter{0};
    std::atomic<uint64_t> saved_counter{0};
    double global_best_loss = init_loss;
    double best_max_abs = init_max_abs;
    double best_max_prod = init_max_prod;
    std::vector<double> best_losses;
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::mt19937_64 rng(0x7c9a2e4f1d3b5a87ULL ^ (static_cast<uint64_t>(tid + 1) * 0xbf58476d1ce4e5b9ULL));
        std::normal_distribution<double> nd(0.0, 1.0);

        int r = init_f.r;
        LMWorkspace ws;
        ws.ensure_size(r);

        Factors f, trial, g, p;
        f.resize(r);
        trial.resize(r);
        g.resize(r);
        p.resize(r);

        auto polish_and_save_if_converged = [&](Factors& fc, double& cur_raw, double& lambda, double elapsed) {
            if (cur_raw < 1e-8) {
                for (int pol = 0; pol < 300 && cur_raw > 1e-24; ++pol) {
                    compute_gradient_and_precond(fc, 0.0, 2.0, -1, 0.0, lambda, g, ws);
                    pcg_solve_lm(fc, ws, g, lambda, 0.0, 2.0, -1, 0.0, 200, 1e-13, p, ws);
                    for (size_t i = 0; i < fc.U.size(); ++i) trial.U[i] = fc.U[i] + p.U[i];
                    for (size_t i = 0; i < fc.V.size(); ++i) trial.V[i] = fc.V[i] + p.V[i];
                    for (size_t i = 0; i < fc.W.size(); ++i) trial.W[i] = fc.W[i] + p.W[i];
                    double next_raw = exact_loss_direct(trial);
                    if (next_raw < cur_raw) {
                        fc.U.swap(trial.U); fc.V.swap(trial.V); fc.W.swap(trial.W);
                        cur_raw = next_raw;
                        lambda = std::max(1e-15, lambda * 0.4);
                    } else {
                        lambda = std::min(1e8, lambda * 4.0);
                        if (lambda >= 1e7) break;
                    }
                }
                uint64_t sid = saved_counter.fetch_add(1) + 1;
                std::string fn = out_dir + "/converged_r" + std::to_string(r) + "_" + std::to_string(sid) + ".txt";
                save_factors(fn, fc);
                #pragma omp critical
                {
                    std::cout << "[t=" << elapsed << "s, tid=" << tid
                              << ", max|x|=" << max_abs_entry(fc)
                              << ", max_prod=" << max_triple_norm_prod(fc)
                              << "] CONVERGED! raw_loss=" << cur_raw << " saved to " << fn << std::endl;
                }
            }
        };

        if (tid <= 3) {
            // Deterministic continuation (tid=0 pure, tid=1..3 Smirnov-bounded)
            static constexpr double kDetGamma[4] = {0.0, 0.005, 0.002, 0.0005};
            static constexpr double kDetM[4]     = {2.0, 2.0,   2.5,   3.0};
            double eff_gamma = kDetGamma[tid];
            double cur_M = kDetM[tid];
            f = init_f;
            double raw_loss = exact_loss_direct(f);
            double cur_obj = raw_loss + combined_penalty_loss(f, eff_gamma, cur_M, -1, 0.0);
            double lambda = 1e-4;
            int accepted = 0;
            double pure_best = raw_loss;

            for (int step = 0; step < 5000; ++step) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_seconds || lambda > 1e8 || raw_loss < 1e-24) break;

                if (tid >= 1 && eff_gamma > 0.0 && raw_loss < 1e-6 && max_abs_entry(f) < 3.5) {
                    eff_gamma = 0.0;
                    cur_obj = raw_loss;
                    lambda = std::min(lambda, 1e-5);
                }

                compute_gradient_and_precond(f, eff_gamma, cur_M, -1, 0.0, lambda, g, ws);
                pcg_solve_lm(f, ws, g, lambda, eff_gamma, cur_M, -1, 0.0, 150, 1e-10, p, ws);

                for (size_t i = 0; i < f.U.size(); ++i) trial.U[i] = f.U[i] + p.U[i];
                for (size_t i = 0; i < f.V.size(); ++i) trial.V[i] = f.V[i] + p.V[i];
                for (size_t i = 0; i < f.W.size(); ++i) trial.W[i] = f.W[i] + p.W[i];

                double next_raw = exact_loss_direct(trial);
                double next_obj = next_raw + combined_penalty_loss(trial, eff_gamma, cur_M, -1, 0.0);
                if (next_obj < cur_obj) {
                    f.U.swap(trial.U); f.V.swap(trial.V); f.W.swap(trial.W);
                    raw_loss = next_raw;
                    cur_obj = next_obj;
                    lambda = std::max(1e-14, lambda * 0.4);
                    ++accepted;
                    if ((accepted % 25) == 0 && eff_gamma == 0.0) balance_norms(f);
                    if (tid == 0 && raw_loss < pure_best) {
                        pure_best = raw_loss;
                        save_factors(out_dir + "/pure_best.txt", f);
                    }
                } else {
                    lambda = std::min(1e8, lambda * 4.0);
                }

                if (tid == 0 && ((step + 1) % 50 == 0)) {
                    #pragma omp critical
                    {
                        std::cout << std::setprecision(10)
                                  << "[tid=0, step=" << (step + 1)
                                  << ", raw_loss=" << raw_loss
                                  << ", max|x|=" << max_abs_entry(f)
                                  << ", max_prod=" << max_triple_norm_prod(f)
                                  << ", lambda=" << lambda << "]" << std::endl;
                    }
                } else if (tid >= 1 && ((step + 1) % 100 == 0)) {
                    #pragma omp critical
                    {
                        std::cout << std::setprecision(10)
                                  << "[tid=" << tid << " (gamma=" << eff_gamma << ", M=" << cur_M << "), step=" << (step + 1)
                                  << ", raw_loss=" << raw_loss
                                  << ", max|x|=" << max_abs_entry(f)
                                  << ", max_prod=" << max_triple_norm_prod(f)
                                  << ", lambda=" << lambda << "]" << std::endl;
                    }
                }
            }

            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            polish_and_save_if_converged(f, raw_loss, lambda, elapsed);
            double ma = max_abs_entry(f);
            double mp = max_triple_norm_prod(f);
            #pragma omp critical
            {
                best_losses.push_back(raw_loss);
                if (raw_loss < global_best_loss) {
                    global_best_loss = raw_loss;
                    best_max_abs = ma;
                    best_max_prod = mp;
                    save_factors(out_dir + "/best_so_far.txt", f);
                }
            }
        } else {
            // Basin-hopping around init_75.txt
            static constexpr double kSigmas[4] = {0.005, 0.01, 0.02, 0.05};
            static constexpr double kBHGammas[3] = {0.005, 0.001, 0.0};
            static constexpr double kBHMs[3]     = {2.0,   2.5,   2.0};

            while (true) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_seconds) break;

                uint64_t trial_id = trial_counter.fetch_add(1);
                double sigma = kSigmas[trial_id % 4];
                size_t g_idx = (trial_id / 4 + static_cast<size_t>(tid)) % 3;
                double eff_gamma = kBHGammas[g_idx];
                double cur_M = kBHMs[g_idx];

                for (size_t i = 0; i < init_f.U.size(); ++i) f.U[i] = init_f.U[i] + sigma * nd(rng);
                for (size_t i = 0; i < init_f.V.size(); ++i) f.V[i] = init_f.V[i] + sigma * nd(rng);
                for (size_t i = 0; i < init_f.W.size(); ++i) f.W[i] = init_f.W[i] + sigma * nd(rng);

                double raw_loss = exact_loss_direct(f);
                double cur_obj = raw_loss + combined_penalty_loss(f, eff_gamma, cur_M, -1, 0.0);
                double lambda = 1e-3;
                int accepted = 0;

                for (int step = 0; step < 800; ++step) {
                    elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    if (elapsed >= max_seconds || lambda > 1e8 || raw_loss < 1e-24) break;

                    if (eff_gamma > 0.0 && raw_loss < 1e-6 && max_abs_entry(f) < 3.5) {
                        eff_gamma = 0.0;
                        cur_obj = raw_loss;
                        lambda = std::min(lambda, 1e-5);
                    }

                    compute_gradient_and_precond(f, eff_gamma, cur_M, -1, 0.0, lambda, g, ws);
                    int cg_iters = (raw_loss > 1e-3) ? 80 : 140;
                    double cg_tol = (raw_loss > 1e-4) ? 1e-5 : 1e-10;
                    pcg_solve_lm(f, ws, g, lambda, eff_gamma, cur_M, -1, 0.0, cg_iters, cg_tol, p, ws);

                    for (size_t i = 0; i < f.U.size(); ++i) trial.U[i] = f.U[i] + p.U[i];
                    for (size_t i = 0; i < f.V.size(); ++i) trial.V[i] = f.V[i] + p.V[i];
                    for (size_t i = 0; i < f.W.size(); ++i) trial.W[i] = f.W[i] + p.W[i];

                    double next_raw = exact_loss_direct(trial);
                    double next_obj = next_raw + combined_penalty_loss(trial, eff_gamma, cur_M, -1, 0.0);
                    if (next_obj < cur_obj) {
                        f.U.swap(trial.U); f.V.swap(trial.V); f.W.swap(trial.W);
                        raw_loss = next_raw;
                        cur_obj = next_obj;
                        lambda = std::max(1e-14, lambda * 0.4);
                        ++accepted;
                        if ((accepted % 25) == 0 && eff_gamma == 0.0) balance_norms(f);
                    } else {
                        lambda = std::min(1e8, lambda * 4.0);
                    }
                }

                elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                polish_and_save_if_converged(f, raw_loss, lambda, elapsed);
                double ma = max_abs_entry(f);
                double mp = max_triple_norm_prod(f);
                #pragma omp critical
                {
                    best_losses.push_back(raw_loss);
                    if (raw_loss < global_best_loss) {
                        global_best_loss = raw_loss;
                        best_max_abs = ma;
                        best_max_prod = mp;
                        save_factors(out_dir + "/best_so_far.txt", f);
                        std::cout << std::setprecision(10)
                                  << "[t=" << elapsed << "s, tid=" << tid << ", trial=" << trial_id
                                  << ", sigma=" << sigma << ", gamma=" << eff_gamma
                                  << ", max|x|=" << ma << ", max_prod=" << mp
                                  << "] new best raw_loss=" << global_best_loss << std::endl;
                    }
                }
            }
        }
    }

    std::sort(best_losses.begin(), best_losses.end());
    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::setprecision(10)
              << "Done in " << elapsed << "s. Total trials=" << best_losses.size()
              << ", global_best_loss=" << global_best_loss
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
