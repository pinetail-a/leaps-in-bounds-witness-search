#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <complex>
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

using cd = std::complex<double>;
constexpr int NU = 20;
constexpr int NV = 25;
constexpr int NW = 20;

struct FactorsC {
    int r = 0;
    std::vector<cd> U; // r * 20
    std::vector<cd> V; // r * 25
    std::vector<cd> W; // r * 20
    void resize(int rank) {
        r = rank;
        U.assign(rank * NU, cd(0.0, 0.0));
        V.assign(rank * NV, cd(0.0, 0.0));
        W.assign(rank * NW, cd(0.0, 0.0));
    }
};

double exact_loss_direct(const FactorsC& f) {
    int r = f.r;
    double loss2 = 0.0;
    std::vector<cd> UV(NV * r);
    std::vector<cd> Fbc(NV * NW);
    for (int a = 0; a < NU; ++a) {
        int i = a / 5, j = a % 5;
        for (int b = 0; b < NV; ++b) {
            cd* uv_row = &UV[b * r];
            for (int l = 0; l < r; ++l) {
                uv_row[l] = f.U[l * NU + a] * f.V[l * NV + b];
            }
        }
        std::fill(Fbc.begin(), Fbc.end(), cd(0.0, 0.0));
        for (int b = 0; b < NV; ++b) {
            const cd* uv_row = &UV[b * r];
            cd* fbc_row = &Fbc[b * NW];
            for (int l = 0; l < r; ++l) {
                cd coeff = uv_row[l];
                if (coeff == cd(0.0, 0.0)) continue;
                const cd* wl = &f.W[l * NW];
                for (int c = 0; c < NW; ++c) {
                    fbc_row[c] += coeff * wl[c];
                }
            }
        }
        for (int b = 0; b < NV; ++b) {
            int j2 = b / 5, k = b % 5;
            const cd* fbc_row = &Fbc[b * NW];
            for (int c = 0; c < NW; ++c) {
                double expected = (j == j2 && (c / 4) == k && (c % 4) == i) ? 1.0 : 0.0;
                cd diff = fbc_row[c] - expected;
                loss2 += std::norm(diff);
            }
        }
    }
    return 0.5 * loss2;
}

double penalty_loss(const FactorsC& f, double gamma, double M) {
    if (gamma <= 0.0) return 0.0;
    double s = 0.0;
    auto acc = [&](const std::vector<cd>& arr) {
        for (const cd& x : arr) {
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

double max_abs_entry(const FactorsC& f) {
    double m = 0.0;
    for (const cd& x : f.U) m = std::max(m, std::abs(x));
    for (const cd& x : f.V) m = std::max(m, std::abs(x));
    for (const cd& x : f.W) m = std::max(m, std::abs(x));
    return m;
}

// Hermitian Gram: G[l, m] = sum_d conj(A[l, d]) * A[m, d]
void compute_gram_H(int r, int D, const cd* A, std::vector<cd>& G) {
    G.assign(r * r, cd(0.0, 0.0));
    for (int l = 0; l < r; ++l) {
        const cd* al = A + l * D;
        for (int m = l; m < r; ++m) {
            const cd* am = A + m * D;
            cd s(0.0, 0.0);
            for (int d = 0; d < D; ++d) s += std::conj(al[d]) * am[d];
            G[l * r + m] = s;
            G[m * r + l] = std::conj(s);
        }
    }
}

// Cross-Gram: D_mat[l, m] = sum_d conj(A[l, d]) * B[m, d]
void compute_cross_gram_C(int r, int D, const cd* A, const cd* B, std::vector<cd>& out) {
    out.assign(r * r, cd(0.0, 0.0));
    for (int l = 0; l < r; ++l) {
        const cd* al = A + l * D;
        for (int m = 0; m < r; ++m) {
            const cd* bm = B + m * D;
            cd s(0.0, 0.0);
            for (int d = 0; d < D; ++d) s += std::conj(al[d]) * bm[d];
            out[l * r + m] = s;
        }
    }
}

void compute_mttkrp_U(const FactorsC& f, std::vector<cd>& M) {
    int r = f.r;
    M.assign(r * NU, cd(0.0, 0.0));
    for (int l = 0; l < r; ++l) {
        const cd* vl = &f.V[l * NV];
        const cd* wl = &f.W[l * NW];
        cd* ml = &M[l * NU];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 5; ++j) {
                cd s(0.0, 0.0);
                for (int k = 0; k < 5; ++k) s += std::conj(vl[j * 5 + k]) * std::conj(wl[k * 4 + i]);
                ml[i * 5 + j] = s;
            }
        }
    }
}

void compute_mttkrp_V(const FactorsC& f, std::vector<cd>& M) {
    int r = f.r;
    M.assign(r * NV, cd(0.0, 0.0));
    for (int l = 0; l < r; ++l) {
        const cd* ul = &f.U[l * NU];
        const cd* wl = &f.W[l * NW];
        cd* ml = &M[l * NV];
        for (int j = 0; j < 5; ++j) {
            for (int k = 0; k < 5; ++k) {
                cd s(0.0, 0.0);
                for (int i = 0; i < 4; ++i) s += std::conj(ul[i * 5 + j]) * std::conj(wl[k * 4 + i]);
                ml[j * 5 + k] = s;
            }
        }
    }
}

void compute_mttkrp_W(const FactorsC& f, std::vector<cd>& M) {
    int r = f.r;
    M.assign(r * NW, cd(0.0, 0.0));
    for (int l = 0; l < r; ++l) {
        const cd* ul = &f.U[l * NU];
        const cd* vl = &f.V[l * NV];
        cd* ml = &M[l * NW];
        for (int k = 0; k < 5; ++k) {
            for (int i = 0; i < 4; ++i) {
                cd s(0.0, 0.0);
                for (int j = 0; j < 5; ++j) s += std::conj(ul[i * 5 + j]) * std::conj(vl[j * 5 + k]);
                ml[k * 4 + i] = s;
            }
        }
    }
}

void matmul_rr_rD(int r, int D, const cd* K, const cd* A, cd* out) {
    std::fill(out, out + r * D, cd(0.0, 0.0));
    for (int l = 0; l < r; ++l) {
        const cd* kl = K + l * r;
        cd* ol = out + l * D;
        for (int m = 0; m < r; ++m) {
            cd c = kl[m];
            if (c == cd(0.0, 0.0)) continue;
            const cd* am = A + m * D;
            for (int d = 0; d < D; ++d) ol[d] += c * am[d];
        }
    }
}

void add_matmul_rr_rD(int r, int D, const cd* K, const cd* A, cd* out) {
    for (int l = 0; l < r; ++l) {
        const cd* kl = K + l * r;
        cd* ol = out + l * D;
        for (int m = 0; m < r; ++m) {
            cd c = kl[m];
            if (c == cd(0.0, 0.0)) continue;
            const cd* am = A + m * D;
            for (int d = 0; d < D; ++d) ol[d] += c * am[d];
        }
    }
}

// Hermitian Cholesky solve A * X = B (A = L * L^H)
bool cholesky_solve_H(int r, int D, std::vector<cd>& A, std::vector<cd>& B) {
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j <= i; ++j) {
            cd sum = A[i * r + j];
            for (int k = 0; k < j; ++k) sum -= A[i * r + k] * std::conj(A[j * r + k]);
            if (i == j) {
                double rs = std::real(sum);
                if (rs <= 1e-18) return false;
                A[i * r + i] = cd(std::sqrt(rs), 0.0);
            } else {
                A[i * r + j] = sum / std::real(A[j * r + j]);
            }
        }
    }
    for (int i = 0; i < r; ++i) {
        double diag = std::real(A[i * r + i]);
        for (int d = 0; d < D; ++d) {
            cd sum = B[i * D + d];
            for (int k = 0; k < i; ++k) sum -= A[i * r + k] * B[k * D + d];
            B[i * D + d] = sum / diag;
        }
    }
    for (int i = r - 1; i >= 0; --i) {
        double diag = std::real(A[i * r + i]);
        for (int d = 0; d < D; ++d) {
            cd sum = B[i * D + d];
            for (int k = i + 1; k < r; ++k) sum -= std::conj(A[k * r + i]) * B[k * D + d];
            B[i * D + d] = sum / diag;
        }
    }
    return true;
}

void balance_norms(FactorsC& f) {
    int r = f.r;
    for (int l = 0; l < r; ++l) {
        double nu = 0.0, nv = 0.0, nw = 0.0;
        for (int a = 0; a < NU; ++a) nu += std::norm(f.U[l * NU + a]);
        for (int b = 0; b < NV; ++b) nv += std::norm(f.V[l * NV + b]);
        for (int c = 0; c < NW; ++c) nw += std::norm(f.W[l * NW + c]);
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

struct LMWorkspaceC {
    std::vector<cd> GU, GV, GW;
    std::vector<cd> GVW, GUW, GUV;
    std::vector<cd> DU, DV, DW;
    std::vector<cd> K;
    std::vector<cd> MU, MV, MW;
    std::vector<double> invU, invV, invW;
};

void compute_gradient_and_precond(const FactorsC& f, double gamma, double M, double lambda,
                                  FactorsC& g, LMWorkspaceC& ws) {
    int r = f.r;
    g.resize(r);
    ws.invU.resize(r * NU);
    ws.invV.resize(r * NV);
    ws.invW.resize(r * NW);

    compute_gram_H(r, NU, f.U.data(), ws.GU);
    compute_gram_H(r, NV, f.V.data(), ws.GV);
    compute_gram_H(r, NW, f.W.data(), ws.GW);
    compute_mttkrp_U(f, ws.MU);
    compute_mttkrp_V(f, ws.MV);
    compute_mttkrp_W(f, ws.MW);

    for (int i = 0; i < r * r; ++i) {
        ws.GVW[i] = ws.GV[i] * ws.GW[i];
        ws.GUW[i] = ws.GU[i] * ws.GW[i];
        ws.GUV[i] = ws.GU[i] * ws.GV[i];
    }

    auto finish_block = [&](const std::vector<cd>& F, const std::vector<cd>& MTT,
                            const std::vector<cd>& Gother, int D,
                            std::vector<cd>& gout, std::vector<double>& inv_d) {
        for (int i = 0; i < r * D; ++i) {
            gout[i] -= MTT[i];
            double ax = std::abs(F[i]);
            double pen_h = 0.0;
            if (gamma > 0.0 && ax > M) {
                gout[i] += gamma * ((ax - M) / ax) * F[i];
                pen_h = gamma;
            }
            int l = i / D;
            double d = std::real(Gother[l * r + l]) + lambda + pen_h;
            inv_d[i] = 1.0 / std::max(d, 1e-18);
        }
    };

    matmul_rr_rD(r, NU, ws.GVW.data(), f.U.data(), g.U.data());
    finish_block(f.U, ws.MU, ws.GVW, NU, g.U, ws.invU);

    matmul_rr_rD(r, NV, ws.GUW.data(), f.V.data(), g.V.data());
    finish_block(f.V, ws.MV, ws.GUW, NV, g.V, ws.invV);

    matmul_rr_rD(r, NW, ws.GUV.data(), f.W.data(), g.W.data());
    finish_block(f.W, ws.MW, ws.GUV, NW, g.W, ws.invW);
}

void compute_hv(const FactorsC& f, const LMWorkspaceC& ws, const FactorsC& p, double lambda,
                double gamma, double M, FactorsC& hp, LMWorkspaceC& mut_ws) {
    int r = f.r;
    compute_cross_gram_C(r, NU, f.U.data(), p.U.data(), mut_ws.DU);
    compute_cross_gram_C(r, NV, f.V.data(), p.V.data(), mut_ws.DV);
    compute_cross_gram_C(r, NW, f.W.data(), p.W.data(), mut_ws.DW);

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

inline double dot_real(const FactorsC& a, const FactorsC& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.U.size(); ++i) s += std::real(std::conj(a.U[i]) * b.U[i]);
    for (size_t i = 0; i < a.V.size(); ++i) s += std::real(std::conj(a.V[i]) * b.V[i]);
    for (size_t i = 0; i < a.W.size(); ++i) s += std::real(std::conj(a.W[i]) * b.W[i]);
    return s;
}

void pcg_solve_lm(const FactorsC& f, const LMWorkspaceC& ws, const FactorsC& g, double lambda,
                  double gamma, double M, int max_cg, double cg_rel_tol, FactorsC& p, LMWorkspaceC& mut_ws) {
    int r = f.r;
    p.resize(r);
    FactorsC r_vec = g;
    for (auto& x : r_vec.U) x = -x;
    for (auto& x : r_vec.V) x = -x;
    for (auto& x : r_vec.W) x = -x;

    FactorsC z_vec;
    z_vec.resize(r);
    for (size_t i = 0; i < r_vec.U.size(); ++i) z_vec.U[i] = ws.invU[i] * r_vec.U[i];
    for (size_t i = 0; i < r_vec.V.size(); ++i) z_vec.V[i] = ws.invV[i] * r_vec.V[i];
    for (size_t i = 0; i < r_vec.W.size(); ++i) z_vec.W[i] = ws.invW[i] * r_vec.W[i];

    FactorsC d_vec = z_vec;
    FactorsC Hd;
    Hd.resize(r);

    double rz = dot_real(r_vec, z_vec);
    double rz0 = rz;
    if (rz0 < 1e-34) return;

    for (int it = 0; it < max_cg; ++it) {
        compute_hv(f, ws, d_vec, lambda, gamma, M, Hd, mut_ws);
        double dHd = dot_real(d_vec, Hd);
        if (dHd <= 1e-34) break;
        double alpha = rz / dHd;
        for (size_t i = 0; i < p.U.size(); ++i) {
            p.U[i] += alpha * d_vec.U[i];
            r_vec.U[i] -= alpha * Hd.U[i];
            z_vec.U[i] = ws.invU[i] * r_vec.U[i];
        }
        for (size_t i = 0; i < p.V.size(); ++i) {
            p.V[i] += alpha * d_vec.V[i];
            r_vec.V[i] -= alpha * Hd.V[i];
            z_vec.V[i] = ws.invV[i] * r_vec.V[i];
        }
        for (size_t i = 0; i < p.W.size(); ++i) {
            p.W[i] += alpha * d_vec.W[i];
            r_vec.W[i] -= alpha * Hd.W[i];
            z_vec.W[i] = ws.invW[i] * r_vec.W[i];
        }
        double rz_new = dot_real(r_vec, z_vec);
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
    std::normal_distribution<double> nd(0.0, 0.4);
    FactorsC f;
    f.resize(10);
    for (auto& x : f.U) x = cd(nd(rng), nd(rng));
    for (auto& x : f.V) x = cd(nd(rng), nd(rng));
    for (auto& x : f.W) x = cd(nd(rng), nd(rng));

    const double gamma = 1e-2, M = 0.4;
    FactorsC g;
    LMWorkspaceC ws;
    ws.GVW.resize(100); ws.GUW.resize(100); ws.GUV.resize(100); ws.K.resize(100);
    compute_gradient_and_precond(f, gamma, M, 0.1, g, ws);

    const double eps = 1e-5;
    double max_rel = 0.0;
    for (int idx = 0; idx < 15; ++idx) {
        size_t i = (idx * 29) % f.U.size();
        cd orig = f.U[i];
        // Re part
        f.U[i] = orig + cd(eps, 0.0); double lp = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.U[i] = orig - cd(eps, 0.0); double lm = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        double fd_re = (lp - lm) / (2.0 * eps);
        max_rel = std::max(max_rel, std::abs(fd_re - std::real(g.U[i])) / std::max(1.0, std::abs(fd_re)));
        // Im part
        f.U[i] = orig + cd(0.0, eps); lp = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.U[i] = orig - cd(0.0, eps); lm = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.U[i] = orig;
        double fd_im = (lp - lm) / (2.0 * eps);
        max_rel = std::max(max_rel, std::abs(fd_im - std::imag(g.U[i])) / std::max(1.0, std::abs(fd_im)));
    }
    for (int idx = 0; idx < 15; ++idx) {
        size_t i = (idx * 31) % f.W.size();
        cd orig = f.W[i];
        f.W[i] = orig + cd(0.0, eps); double lp = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.W[i] = orig - cd(0.0, eps); double lm = exact_loss_direct(f) + penalty_loss(f, gamma, M);
        f.W[i] = orig;
        double fd_im = (lp - lm) / (2.0 * eps);
        max_rel = std::max(max_rel, std::abs(fd_im - std::imag(g.W[i])) / std::max(1.0, std::abs(fd_im)));
    }

    FactorsC p, q, hp, hq;
    p.resize(10); q.resize(10); hp.resize(10); hq.resize(10);
    for (auto& x : p.U) x = cd(nd(rng), nd(rng));
    for (auto& x : p.V) x = cd(nd(rng), nd(rng));
    for (auto& x : p.W) x = cd(nd(rng), nd(rng));
    for (auto& x : q.U) x = cd(nd(rng), nd(rng));
    for (auto& x : q.V) x = cd(nd(rng), nd(rng));
    for (auto& x : q.W) x = cd(nd(rng), nd(rng));
    compute_hv(f, ws, p, 0.1, gamma, M, hp, ws);
    compute_hv(f, ws, q, 0.1, gamma, M, hq, ws);
    double pq = dot_real(p, hq);
    double qp = dot_real(q, hp);
    double sym_rel = std::abs(pq - qp) / std::max(1.0, std::abs(pq));

    std::cout << "Complex Self-test <4,5,5>: grad_max_rel=" << max_rel << ", H_sym_rel=" << sym_rel << "\n";
    return (max_rel < 1e-7) && (sym_rel < 1e-12);
}

FactorsC load_start(const std::string& path) {
    std::ifstream ifs(path);
    std::vector<std::array<cd, NU>> us;
    std::vector<std::array<cd, NV>> vs;
    std::vector<std::array<cd, NW>> ws;
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::replace(line.begin(), line.end(), ';', ' ');
        std::istringstream iss(line);
        std::array<cd, NU> u{};
        std::array<cd, NV> v{};
        std::array<cd, NW> w{};
        for (int i = 0; i < NU; ++i) { double x; iss >> x; u[i] = cd(x, 0.0); }
        for (int i = 0; i < NV; ++i) { double x; iss >> x; v[i] = cd(x, 0.0); }
        for (int i = 0; i < NW; ++i) { double x; iss >> x; w[i] = cd(x, 0.0); }
        if (!iss) continue;
        us.push_back(u); vs.push_back(v); ws.push_back(w);
    }
    FactorsC f;
    f.resize(static_cast<int>(us.size()));
    for (int l = 0; l < f.r; ++l) {
        std::copy(us[l].begin(), us[l].end(), &f.U[l * NU]);
        std::copy(vs[l].begin(), vs[l].end(), &f.V[l * NV]);
        std::copy(ws[l].begin(), ws[l].end(), &f.W[l * NW]);
    }
    return f;
}

void save_factors_c(const std::string& path, const FactorsC& f) {
    std::ofstream ofs(path);
    ofs << std::setprecision(17);
    auto emit = [&](const cd& z) {
        ofs << "(" << std::real(z) << "," << std::imag(z) << ")";
    };
    for (int l = 0; l < f.r; ++l) {
        for (int a = 0; a < NU; ++a) { if (a) ofs << " "; emit(f.U[l * NU + a]); }
        ofs << " ; ";
        for (int b = 0; b < NV; ++b) { if (b) ofs << " "; emit(f.V[l * NV + b]); }
        ofs << " ; ";
        for (int c = 0; c < NW; ++c) { if (c) ofs << " "; emit(f.W[l * NW + c]); }
        ofs << "\n";
    }
}

void run_als_warmup_c(FactorsC& f, int steps, double mu) {
    int r = f.r;
    std::vector<cd> GU, GV, GW, A(r * r), M;
    for (int st = 0; st < steps; ++st) {
        compute_gram_H(r, NV, f.V.data(), GV);
        compute_gram_H(r, NW, f.W.data(), GW);
        compute_mttkrp_U(f, M);
        for (int i = 0; i < r * r; ++i) A[i] = GV[i] * GW[i];
        for (int i = 0; i < r; ++i) A[i * r + i] += mu;
        if (cholesky_solve_H(r, NU, A, M)) f.U.swap(M);

        compute_gram_H(r, NU, f.U.data(), GU);
        compute_mttkrp_V(f, M);
        for (int i = 0; i < r * r; ++i) A[i] = GU[i] * GW[i];
        for (int i = 0; i < r; ++i) A[i * r + i] += mu;
        if (cholesky_solve_H(r, NV, A, M)) f.V.swap(M);

        compute_gram_H(r, NV, f.V.data(), GV);
        compute_mttkrp_W(f, M);
        for (int i = 0; i < r * r; ++i) A[i] = GU[i] * GV[i];
        for (int i = 0; i < r; ++i) A[i * r + i] += mu;
        if (cholesky_solve_H(r, NW, A, M)) f.W.swap(M);

        if ((st % 10) == 9) balance_norms(f);
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: opt_lm_c455 <start_76.txt> <out_dir> <rank> <seconds>\n";
        return 2;
    }
    if (!self_test()) {
        std::cerr << "ERROR: Complex Self-test failed!\n";
        return 1;
    }

    std::string start_path = argv[1];
    std::string out_dir = argv[2];
    int target_r = std::atoi(argv[3]);
    double max_seconds = std::atof(argv[4]);
    std::filesystem::create_directories(out_dir);

    FactorsC start76 = load_start(start_path);
    std::cout << "Loaded start rank=" << start76.r << ", direct loss=" << exact_loss_direct(start76)
              << "; optimizing complex rank=" << target_r << " for " << max_seconds << "s\n";

    std::atomic<uint64_t> trial_counter{0};
    std::atomic<uint64_t> saved_counter{0};
    double global_best_loss = 1e30;
    double global_saved_loss = 1e30;
    std::vector<double> best_losses;
    auto t0 = std::chrono::steady_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        const double gammas[4] = {0.01, 0.005, 0.002, 0.0};
        const double Ms[4]     = {1.2,  1.5,   2.0,   2.0};
        double thread_gamma = gammas[tid % 4];
        double thread_M     = Ms[tid % 4];

        std::mt19937_64 rng(0x3a5b7c9d1e2f4061ULL ^ (static_cast<uint64_t>(tid + 1) * 0xbf58476d1ce4e5b9ULL));
        std::normal_distribution<double> nd(0.0, 1.0);

        LMWorkspaceC ws;
        ws.GVW.resize(target_r * target_r);
        ws.GUW.resize(target_r * target_r);
        ws.GUV.resize(target_r * target_r);
        ws.K.resize(target_r * target_r);

        FactorsC f, trial, g, p;
        f.resize(target_r);
        trial.resize(target_r);
        g.resize(target_r);
        p.resize(target_r);

        while (true) {
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (elapsed >= max_seconds) break;

            uint64_t trial_id = trial_counter.fetch_add(1);
            // 70% Random Complex Gaussian, 30% Drop-1 + Complex noise
            if ((trial_id % 10) < 7 || start76.r <= target_r) {
                for (auto& x : f.U) x = cd(0.28 * nd(rng), 0.28 * nd(rng));
                for (auto& x : f.V) x = cd(0.28 * nd(rng), 0.28 * nd(rng));
                for (auto& x : f.W) x = cd(0.28 * nd(rng), 0.28 * nd(rng));
            } else {
                int drop = static_cast<int>(rng() % start76.r);
                const double sigmas[3] = {0.10, 0.25, 0.45};
                double sigma = sigmas[(trial_id / 10) % 3];
                int dst = 0;
                for (int l = 0; l < start76.r && dst < target_r; ++l) {
                    if (l == drop) continue;
                    for (int a = 0; a < NU; ++a) f.U[dst * NU + a] = start76.U[l * NU + a] + cd(sigma * nd(rng), sigma * nd(rng));
                    for (int b = 0; b < NV; ++b) f.V[dst * NV + b] = start76.V[l * NV + b] + cd(sigma * nd(rng), sigma * nd(rng));
                    for (int c = 0; c < NW; ++c) f.W[dst * NW + c] = start76.W[l * NW + c] + cd(sigma * nd(rng), sigma * nd(rng));
                    ++dst;
                }
            }

            run_als_warmup_c(f, 200, 1e-3);
            double raw_loss = exact_loss_direct(f);
            double eff_gamma = thread_gamma;
            double cur_obj = raw_loss + penalty_loss(f, eff_gamma, thread_M);
            double lambda = 1e-2;
            int accepted = 0;

            for (int step = 0; step < 1500; ++step) {
                elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (elapsed >= max_seconds) break;
                if (step == 350 && raw_loss > 2.0) break;
                if (step == 700 && raw_loss > 0.40) break;
                if (lambda > 1e7 || raw_loss < 1e-24) break;

                if (eff_gamma > 0.0 && raw_loss < 1e-6 && max_abs_entry(f) < 3.0) {
                    eff_gamma = 0.0;
                    cur_obj = raw_loss;
                    lambda = std::min(lambda, 1e-5);
                }

                compute_gradient_and_precond(f, eff_gamma, thread_M, lambda, g, ws);
                int cg_iters = (raw_loss > 1e-3) ? 60 : 120;
                double cg_tol = (raw_loss > 1e-4) ? 1e-5 : 1e-10;
                pcg_solve_lm(f, ws, g, lambda, eff_gamma, thread_M, cg_iters, cg_tol, p, ws);

                for (size_t i = 0; i < f.U.size(); ++i) trial.U[i] = f.U[i] + p.U[i];
                for (size_t i = 0; i < f.V.size(); ++i) trial.V[i] = f.V[i] + p.V[i];
                for (size_t i = 0; i < f.W.size(); ++i) trial.W[i] = f.W[i] + p.W[i];

                double next_raw = exact_loss_direct(trial);
                double next_obj = next_raw + penalty_loss(trial, eff_gamma, thread_M);
                if (next_obj < cur_obj) {
                    f.U.swap(trial.U); f.V.swap(trial.V); f.W.swap(trial.W);
                    raw_loss = next_raw;
                    cur_obj = next_obj;
                    lambda = std::max(1e-13, lambda * 0.4);
                    ++accepted;
                    if ((accepted % 25) == 0 && eff_gamma == 0.0) balance_norms(f);

                    if (raw_loss < 0.45 && raw_loss < global_best_loss) {
                        #pragma omp critical
                        {
                            if (raw_loss < global_best_loss) {
                                global_best_loss = raw_loss;
                                if (raw_loss <= 0.95 * global_saved_loss || raw_loss < 1e-6) {
                                    global_saved_loss = raw_loss;
                                    save_factors_c(out_dir + "/best_so_far.txt", f);
                                    std::cout << "[t=" << elapsed << "s, tid=" << tid << ", step=" << step
                                              << ", gamma=" << eff_gamma << ", max|x|=" << max_abs_entry(f)
                                              << "] new best C raw_loss=" << std::setprecision(10) << global_best_loss << std::endl;
                                }
                            }
                        }
                    }
                } else {
                    lambda = std::min(1e8, lambda * 4.0);
                }
            }

            if (raw_loss < 1e-8) {
                for (int pol = 0; pol < 200 && raw_loss > 1e-22; ++pol) {
                    compute_gradient_and_precond(f, 0.0, thread_M, lambda, g, ws);
                    pcg_solve_lm(f, ws, g, lambda, 0.0, thread_M, 150, 1e-12, p, ws);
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
                std::string fn = out_dir + "/lm_c" + std::to_string(target_r) + "_" + std::to_string(sid) + ".txt";
                save_factors_c(fn, f);
                #pragma omp critical
                {
                    std::cout << "[t=" << elapsed << "s, tid=" << tid << ", max|x|=" << max_abs_entry(f)
                              << "] CONVERGED C! raw_loss=" << raw_loss << " saved to " << fn << std::endl;
                }
            }

            #pragma omp critical
            {
                best_losses.push_back(raw_loss);
                if (raw_loss < global_best_loss) {
                    global_best_loss = raw_loss;
                    std::cout << "[t=" << elapsed << "s, tid=" << tid << ", trial=" << trial_id
                              << ", gamma=" << eff_gamma << ", max|x|=" << max_abs_entry(f)
                              << "] new best C raw_loss=" << std::setprecision(10) << global_best_loss << std::endl;
                }
            }
        }
    }

    std::sort(best_losses.begin(), best_losses.end());
    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Done Complex in " << elapsed << "s. Total trials=" << best_losses.size()
              << ", best_loss=" << std::setprecision(10) << global_best_loss << "\n";
    if (!best_losses.empty()) {
        std::cout << "Top 10 trial losses: ";
        for (size_t i = 0; i < std::min<size_t>(10, best_losses.size()); ++i) {
            std::cout << best_losses[i] << (i + 1 < std::min<size_t>(10, best_losses.size()) ? ", " : "\n");
        }
    }
    return 0;
}
