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

constexpr int NU = 24;
constexpr int NV = 36;
constexpr int NW = 24;

struct Factors {
    int r = 0;
    std::vector<double> U; // r * 24
    std::vector<double> V; // r * 36
    std::vector<double> W; // r * 24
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
        int i = a / 6, j = a % 6;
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
            int j2 = b / 6, k = b % 6;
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

double penalty_loss(const Factors& f, double gamma, double M) {
    if (gamma <= 0.0) return 0.0;
    double s = 0.0;
    auto acc = [&](const std::vector<double>& arr) {
        for (double x : arr) {
            double ax = std::abs(x);
            if (ax > M) {
                double d = ax - M;
                s += d * d;
            }
        }
    };
    acc(f.U); acc(f.V); acc(f.W);
    return 0.5 * gamma * s;
}

double max_abs_entry(const Factors& f) {
    double m = 0.0;
    for (double x : f.U) m = std::max(m, std::abs(x));
    for (double x : f.V) m = std::max(m, std::abs(x));
    for (double x : f.W) m = std::max(m, std::abs(x));
    return m;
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
            for (int j = 0; j < 6; ++j) {
                double s = 0.0;
                for (int k = 0; k < 6; ++k) s += vl[j * 6 + k] * wl[k * 4 + i];
                ml[i * 6 + j] = s;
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
        for (int j = 0; j < 6; ++j) {
            for (int k = 0; k < 6; ++k) {
                double s = 0.0;
                for (int i = 0; i < 4; ++i) s += ul[i * 6 + j] * wl[k * 4 + i];
                ml[j * 6 + k] = s;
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
        for (int k = 0; k < 6; ++k) {
            for (int i = 0; i < 4; ++i) {
                double s = 0.0;
                for (int j = 0; j < 6; ++j) s += ul[i * 6 + j] * vl[j * 6 + k];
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

bool cholesky_solve(int r, int D, std::vector<double>& A, std::vector<double>& B) {
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * r + j];
            for (int k = 0; k < j; ++k) sum -= A[i * r + k] * A[j * r + k];
            if (i == j) {
                if (sum <= 1e-18) return false;
                A[i * r + i] = std::sqrt(sum);
            } else {
                A[i * r + j] = sum / A[j * r + j];
            }
        }
    }
    for (int i = 0; i < r; ++i) {
        double diag = A[i * r + i];
        for (int d = 0; d < D; ++d) {
            double sum = B[i * D + d];
            for (int k = 0; k < i; ++k) sum -= A[i * r + k] * B[k * D + d];
            B[i * D + d] = sum / diag;
        }
    }
    for (int i = r - 1; i >= 0; --i) {
        double diag = A[i * r + i];
        for (int d = 0; d < D; ++d) {
            double sum = B[i * D + d];
            for (int k = i + 1; k < r; ++k) sum -= A[k * r + i] * B[k * D + d];
            B[i * D + d] = sum / diag;
        }
    }
    return true;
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
};

void compute_gradient_and_precond(const Factors& f, double gamma, double M, double lambda,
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
        double pen_h = 0.0;
        if (gamma > 0.0 && std::abs(x) > M) {
            g.U[i] += gamma * (x > 0.0 ? (x - M) : (x + M));
            pen_h = gamma;
        }
        int l = i / NU;
        double d = ws.GVW[l * r + l] + lambda + pen_h;
        ws.inv_diag.U[i] = 1.0 / std::max(d, 1e-18);
    }

    matmul_rr_rD(r, NV, ws.GUW.data(), f.V.data(), g.V.data());
    for (int i = 0; i < r * NV; ++i) {
        g.V[i] -= ws.MV[i];
        double x = f.V[i];
        double pen_h = 0.0;
        if (gamma > 0.0 && std::abs(x) > M) {
            g.V[i] += gamma * (x > 0.0 ? (x - M) : (x + M));
            pen_h = gamma;
        }
        int l = i / NV;
        double d = ws.GUW[l * r + l] + lambda + pen_h;
        ws.inv_diag.V[i] = 1.0 / std::max(d, 1e-18);
    }

    matmul_rr_rD(r, NW, ws.GUV.data(), f.W.data(), g.W.data());
    for (int i = 0; i < r * NW; ++i) {
        g.W[i] -= ws.MW[i];
        double x = f.W[i];
        double pen_h = 0.0;
        if (gamma > 0.0 && std::abs(x) > M) {
            g.W[i] += gamma * (x > 0.0 ? (x - M) : (x + M));
            pen_h = gamma;
        }
        int l = i / NW;
        double d = ws.GUV[l * r + l] + lambda + pen_h;
        ws.inv_diag.W[i] = 1.0 / std::max(d, 1e-18);
    }
}

void compute_hv(const Factors& f, const LMWorkspace& ws, const Factors& p, double lambda,
                double gamma, double M, Factors& hp, LMWorkspace& mut_ws) {
    int r = f.r;
    compute_cross_gram(r, NU, f.U.data(), p.U.data(), mut_ws.DU);
    compute_cross_gram(r, NV, f.V.data(), p.V.data(), mut_ws.DV);
    compute_cross_gram(r, NW, f.W.data(), p.W.data(), mut_ws.DW);

    matmul_rr_rD(r, NU, ws.GVW.data(), p.U.data(), hp.U.data());
    for (int i = 0; i < r * r; ++i) mut_ws.K[i] = mut_ws.DV[i] * ws.GW[i] + ws.GV[i] * mut_ws.DW[i];
    add_matmul_rr_rD(r, NU, mut_ws.K.data(), f.U.data(), hp.U.data());
    for (int i = 0; i < r * NU; ++i) {
        double pen = (gamma > 0.0 && std::abs(f.U[i]) > M) ? gamma : 0.0;
        hp.U[i] += (lambda + pen) * p.U[i];
    }

    matmul_rr_rD(r, NV, ws.GUW.data(), p.V.data(), hp.V.data());
    for (int i = 0; i < r * r; ++i) mut_ws.K[i] = mut_ws.DU[i] * ws.GW[i] + ws.GU[i] * mut_ws.DW[i];
    add_matmul_rr_rD(r, NV, mut_ws.K.data(), f.V.data(), hp.V.data());
    for (int i = 0; i < r * NV; ++i) {
        double pen = (gamma > 0.0 && std::abs(f.V[i]) > M) ? gamma : 0.0;
        hp.V[i] += (lambda + pen) * p.V[i];
    }

    matmul_rr_rD(r, NW, ws.GUV.data(), p.W.data(), hp.W.data());
    for (int i = 0; i < r * r; ++i) mut_ws.K[i] = mut_ws.DU[i] * ws.GV[i] + ws.GU[i] * mut_ws.DV[i];
    add_matmul_rr_rD(r, NW, mut_ws.K.data(), f.W.data(), hp.W.data());
    for (int i = 0; i < r * NW; ++i) {
        double pen = (gamma > 0.0 && std::abs(f.W[i]) > M) ? gamma : 0.0;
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
                  double gamma, double M, int max_cg, double cg_rel_tol, Factors& p, LMWorkspace& mut_ws) {
    int r = f.r;
    p.resize(r); // p = 0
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
        compute_hv(f, ws, d_vec, lambda, gamma, M, Hd, mut_ws);
        double dHd = dot_factors(d_vec, Hd);
        if (dHd <= 1e-34) break;
        double alpha = rz / dHd;
        for (size_t i = 0; i < p.U.size(); ++i) {
            p.U[i] += alpha * d_vec.U[i];
            r_vec.U[i] -= alpha * Hd.U[i];
            z_vec.U[i] = ws.inv_diag.U[i] * r_vec.U[i];
        }
        for (size_t i = 0; i < p.V.size(); ++i) {
            p.V[i] += alpha * d_vec.V[i];
            r_vec.V[i] -= alpha * Hd.V[i];
            z_vec.V[i] = ws.inv_diag.V[i] * r_vec.V[i];
        }
        for (size_t i = 0; i < p.W.size(); ++i) {
            p.W[i] += alpha * d_vec.W[i];
            r_vec.W[i] -= alpha * Hd.W[i];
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

    const double gamma = 1e-2, M = 0.5;
    Factors g;
    LMWorkspace ws;
    ws.GVW.resize(144); ws.GUW.resize(144); ws.GUV.resize(144); ws.K.resize(144);
    compute_gradient_and_precond(f, gamma, M, 0.1, g, ws);

    const double eps = 1e-5;
    double max_rel = 0.0;
    for (int idx = 0; idx < 20; ++idx) {
        size_t i = (idx * 37) % f.U.size();
        double orig = f.U[i];
        f.U[i] = orig + eps; double lp = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.U[i] = orig - eps; double lm = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.U[i] = orig;
        double fd = (lp - lm) / (2.0 * eps);
        double rel = std::abs(fd - g.U[i]) / std::max(1.0, std::abs(fd));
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
    compute_hv(f, ws, p, 0.1, gamma, M, hp, ws);
    compute_hv(f, ws, q, 0.1, gamma, M, hq, ws);
    double pq = dot_factors(p, hq);
    double qp = dot_factors(q, hp);
    double sym_rel = std::abs(pq - qp) / std::max(1.0, std::abs(pq));

    std::cout << "Self-test (with Smirnov penalty): grad_max_rel=" << max_rel << ", H_sym_rel=" << sym_rel << "\n";
    return (max_rel < 1e-7) && (sym_rel < 1e-12);
}

Factors load_start(const std::string& path) {
    std::ifstream ifs(path);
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

void run_als_warmup(Factors& f, int steps, double mu) {
    int r = f.r;
    std::vector<double> GU, GV, GW, A(r * r), M;
    for (int st = 0; st < steps; ++st) {
        compute_gram(r, NV, f.V.data(), GV);
        compute_gram(r, NW, f.W.data(), GW);
        compute_mttkrp_U(f, M);
        for (int i = 0; i < r * r; ++i) A[i] = GV[i] * GW[i];
        for (int i = 0; i < r; ++i) A[i * r + i] += mu;
        if (cholesky_solve(r, NU, A, M)) f.U.swap(M);

        compute_gram(r, NU, f.U.data(), GU);
        compute_mttkrp_V(f, M);
        for (int i = 0; i < r * r; ++i) A[i] = GU[i] * GW[i];
        for (int i = 0; i < r; ++i) A[i * r + i] += mu;
        if (cholesky_solve(r, NV, A, M)) f.V.swap(M);

        compute_gram(r, NV, f.V.data(), GV);
        compute_mttkrp_W(f, M);
        for (int i = 0; i < r * r; ++i) A[i] = GU[i] * GV[i];
        for (int i = 0; i < r; ++i) A[i * r + i] += mu;
        if (cholesky_solve(r, NW, A, M)) f.W.swap(M);

        if ((st % 10) == 9) balance_norms(f);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: opt_lm <start_105.txt> <out_dir> <rank> <seconds> [resume_file.txt]\n";
        return 2;
    }
    if (!self_test()) {
        std::cerr << "ERROR: Self-test failed!\n";
        return 1;
    }

    std::string start_path = argv[1];
    std::string out_dir = argv[2];
    int target_r = std::atoi(argv[3]);
    double max_seconds = std::atof(argv[4]);
    bool has_resume = (argc >= 6);
    std::string resume_path = has_resume ? argv[5] : "";
    std::filesystem::create_directories(out_dir);

    Factors start105 = load_start(start_path);
    Factors resume_factors;
    double global_best_loss = 1e30;
    double global_saved_loss = 1e30;
    if (has_resume) {
        resume_factors = load_start(resume_path);
        if (resume_factors.r != target_r) {
            std::cerr << "ERROR: resume rank " << resume_factors.r << " != target_r " << target_r << "\n";
            return 1;
        }
        double rl = exact_loss_direct(resume_factors);
        global_best_loss = rl;
        global_saved_loss = rl;
        std::cout << "Loaded resume rank=" << resume_factors.r << " from " << resume_path
                  << ", raw_loss=" << std::setprecision(10) << rl
                  << ", max|x|=" << max_abs_entry(resume_factors) << "\n";
    }
    std::cout << "Loaded start rank=" << start105.r << ", direct loss=" << exact_loss_direct(start105)
              << "; optimizing rank=" << target_r << " for " << max_seconds << "s\n";

    std::atomic<uint64_t> trial_counter{0};
    std::atomic<uint64_t> saved_counter{0};
    std::vector<double> best_losses;
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        double thread_gamma = (tid % 4 == 0 || tid % 4 == 1) ? 1e-2 : (tid % 4 == 2 ? 1e-3 : 0.0);
        double thread_M     = (tid % 4 == 2) ? 2.5 : 1.5;

        std::mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ (static_cast<uint64_t>(tid + 1) * 0xbf58476d1ce4e5b9ULL));
        std::normal_distribution<double> nd(0.0, 1.0);

        LMWorkspace ws;
        ws.GVW.resize(target_r * target_r);
        ws.GUW.resize(target_r * target_r);
        ws.GUV.resize(target_r * target_r);
        ws.K.resize(target_r * target_r);

        Factors f, trial, g, p;
        f.resize(target_r);
        trial.resize(target_r);
        g.resize(target_r);
        p.resize(target_r);

        int local_iter = 0;
        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_seconds) break;

            bool is_resume_trial = has_resume && (local_iter == 0) && (tid <= 5);
            ++local_iter;
            uint64_t trial_id = trial_counter.fetch_add(1);

            double local_gamma = thread_gamma;
            double local_M = thread_M;
            double init_lambda = 1e-2;
            int max_steps = 2500;
            bool do_als = true;

            if (is_resume_trial) {
                f = resume_factors;
                do_als = false;
                max_steps = 5000;
                init_lambda = 1e-4;
                if (tid == 0) {
                    local_gamma = 0.0;
                } else {
                    const double rsigmas[5] = {0.001, 0.003, 0.01, 0.02, 0.05};
                    const double rgammas[5] = {0.0, 0.0, 1e-4, 5e-4, 1e-3};
                    double sig = rsigmas[tid - 1];
                    local_gamma = rgammas[tid - 1];
                    local_M = 2.5;
                    for (auto& x : f.U) x += sig * nd(rng);
                    for (auto& x : f.V) x += sig * nd(rng);
                    for (auto& x : f.W) x += sig * nd(rng);
                }
            } else if ((trial_id % 10) < 7 && start105.r > target_r) {
                int drop = static_cast<int>(rng() % start105.r);
                const double sigmas[4] = {0.03, 0.08, 0.15, 0.30};
                double sigma = sigmas[(trial_id / 10) % 4];
                int dst = 0;
                for (int l = 0; l < start105.r && dst < target_r; ++l) {
                    if (l == drop) continue;
                    for (int a = 0; a < NU; ++a) f.U[dst * NU + a] = start105.U[l * NU + a] + sigma * nd(rng);
                    for (int b = 0; b < NV; ++b) f.V[dst * NV + b] = start105.V[l * NV + b] + sigma * nd(rng);
                    for (int c = 0; c < NW; ++c) f.W[dst * NW + c] = start105.W[l * NW + c] + sigma * nd(rng);
                    ++dst;
                }
            } else {
                for (auto& x : f.U) x = 0.35 * nd(rng);
                for (auto& x : f.V) x = 0.35 * nd(rng);
                for (auto& x : f.W) x = 0.35 * nd(rng);
            }

            if (do_als) run_als_warmup(f, 100, 1e-3);
            double raw_loss = exact_loss_direct(f);
            double eff_gamma = (raw_loss < 5e-3) ? 0.0 : local_gamma;
            double cur_obj = raw_loss + penalty_loss(f, eff_gamma, local_M);
            double lambda = init_lambda;
            int accepted = 0;

            for (int step = 0; step < max_steps; ++step) {
                elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_seconds) break;
                if (!is_resume_trial) {
                    if (step == 150 && raw_loss > 0.35) break;
                    if (step == 500 && raw_loss > 0.10) break;
                }
                if (lambda > 1e7 || raw_loss < 1e-24) break;

                if (eff_gamma > 0.0 && raw_loss < 5e-3) {
                    eff_gamma = 0.0;
                    cur_obj = raw_loss;
                    lambda = std::min(lambda, 1e-4);
                }

                compute_gradient_and_precond(f, eff_gamma, local_M, lambda, g, ws);
                int cg_iters = (raw_loss > 1e-3) ? 80 : 150;
                double cg_tol = (raw_loss > 1e-4) ? 1e-5 : 1e-10;
                pcg_solve_lm(f, ws, g, lambda, eff_gamma, local_M, cg_iters, cg_tol, p, ws);

                for (size_t i = 0; i < f.U.size(); ++i) trial.U[i] = f.U[i] + p.U[i];
                for (size_t i = 0; i < f.V.size(); ++i) trial.V[i] = f.V[i] + p.V[i];
                for (size_t i = 0; i < f.W.size(); ++i) trial.W[i] = f.W[i] + p.W[i];

                double next_raw = exact_loss_direct(trial);
                double next_obj = next_raw + penalty_loss(trial, eff_gamma, local_M);
                if (next_obj < cur_obj) {
                    f.U.swap(trial.U); f.V.swap(trial.V); f.W.swap(trial.W);
                    raw_loss = next_raw;
                    cur_obj = next_obj;
                    lambda = std::max(1e-13, lambda * 0.4);
                    ++accepted;
                    if ((accepted % 25) == 0 && eff_gamma == 0.0) balance_norms(f);

                    if (is_resume_trial && tid == 0 && (step % 50 == 0)) {
                        #pragma omp critical
                        {
                            std::cout << "[t=" << elapsed << "s, tid=0 RESUME, step=" << step
                                      << "] raw_loss=" << std::setprecision(10) << raw_loss
                                      << ", max|x|=" << max_abs_entry(f) << ", lambda=" << lambda << std::endl;
                        }
                    }

                    if (raw_loss < 0.10 && raw_loss < global_best_loss) {
                        #pragma omp critical
                        {
                            if (raw_loss < global_best_loss) {
                                global_best_loss = raw_loss;
                                bool cross_milestone = false;
                                const double ms[5] = {1e-4, 1e-6, 1e-8, 1e-12, 1e-16};
                                for (double m : ms) {
                                    if (global_saved_loss >= m && raw_loss < m) cross_milestone = true;
                                }
                                if (raw_loss <= 0.98 * global_saved_loss || cross_milestone) {
                                    global_saved_loss = raw_loss;
                                    save_factors(out_dir + "/best_so_far.txt", f);
                                    std::cout << "[t=" << elapsed << "s, tid=" << tid << ", step=" << step
                                              << ", gamma=" << eff_gamma << ", max|x|=" << max_abs_entry(f)
                                              << "] new best raw_loss=" << std::setprecision(10) << global_best_loss << std::endl;
                                }
                            }
                        }
                    }
                } else {
                    lambda = std::min(1e8, lambda * 4.0);
                    if (is_resume_trial && tid == 0 && (step % 50 == 0)) {
                        #pragma omp critical
                        {
                            std::cout << "[t=" << elapsed << "s, tid=0 RESUME, step=" << step
                                      << " REJ] raw_loss=" << std::setprecision(10) << raw_loss
                                      << ", max|x|=" << max_abs_entry(f) << ", lambda=" << lambda << std::endl;
                        }
                    }
                }
            }

            if (raw_loss < 1e-10) {
                for (int pol = 0; pol < 150 && raw_loss > 1e-22; ++pol) {
                    compute_gradient_and_precond(f, 0.0, local_M, lambda, g, ws);
                    pcg_solve_lm(f, ws, g, lambda, 0.0, local_M, 150, 1e-10, p, ws);
                    for (size_t i = 0; i < f.U.size(); ++i) trial.U[i] = f.U[i] + p.U[i];
                    for (size_t i = 0; i < f.V.size(); ++i) trial.V[i] = f.V[i] + p.V[i];
                    for (size_t i = 0; i < f.W.size(); ++i) trial.W[i] = f.W[i] + p.W[i];
                    double next_raw = exact_loss_direct(trial);
                    if (next_raw < raw_loss) {
                        f.U.swap(trial.U); f.V.swap(trial.V); f.W.swap(trial.W);
                        raw_loss = next_raw;
                        lambda = std::max(1e-15, lambda * 0.4);
                    } else {
                        lambda = std::min(1e8, lambda * 4.0);
                        if (lambda >= 1e7) break;
                    }
                }
                uint64_t sid = saved_counter.fetch_add(1) + 1;
                std::string fn = out_dir + "/lm_r" + std::to_string(target_r) + "_" + std::to_string(sid) + ".txt";
                save_factors(fn, f);
                #pragma omp critical
                {
                    std::cout << "[t=" << elapsed << "s, tid=" << tid << "] CONVERGED! raw_loss="
                              << raw_loss << " saved to " << fn << std::endl;
                }
            }

            #pragma omp critical
            {
                best_losses.push_back(raw_loss);
                if (raw_loss < global_best_loss) {
                    global_best_loss = raw_loss;
                    std::cout << "[t=" << elapsed << "s, tid=" << tid << ", trial=" << trial_id
                              << ", gamma=" << eff_gamma << ", max|x|=" << max_abs_entry(f)
                              << "] new best raw_loss=" << std::setprecision(10) << global_best_loss << std::endl;
                }
            }
        }
    }

    std::sort(best_losses.begin(), best_losses.end());
    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done in " << elapsed << "s. Total trials=" << best_losses.size()
              << ", best_loss=" << std::setprecision(10) << global_best_loss << "\n";
    if (!best_losses.empty()) {
        std::cout << "Top 10 trial losses: ";
        for (size_t i = 0; i < std::min<size_t>(10, best_losses.size()); ++i) {
            std::cout << best_losses[i] << (i + 1 < std::min<size_t>(10, best_losses.size()) ? ", " : "\n");
        }
    }
    return 0;
}
