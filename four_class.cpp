// four_class.cpp  — C++23 port of the R evolutionary-dynamics four-class model
// Compile:  g++ -std=c++23 -O3 -fopenmp -o four_class four_class.cpp
// Run:      ./four_class          (writes four_class.csv)

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

// ── compile-time parameters ────────────────────────────────────────────────
inline constexpr double ALPHA      = 2.0;
inline constexpr double BETA       = 2.0;
inline constexpr int    P_GRID_N   = 500;
inline constexpr double P_LO       = 0.001;
inline constexpr double P_HI       = 0.999;
inline constexpr double TOL_EQ     = 1e-11;
inline constexpr int    MAX_ITER   = 5000;

inline constexpr int    N_TAU      = 220;
inline constexpr int    N_LAMBDA   = 220;
inline constexpr double TAU_BAR_LO = 0.05;
inline constexpr double TAU_BAR_HI = 0.95;
inline constexpr double LAMBDA_LO  = 0.001;
inline constexpr double LAMBDA_HI  = 0.50;
inline constexpr double TAU_GAP    = 0.6;
inline constexpr double Y_VAL      = 1.0;

// ── convenience alias ──────────────────────────────────────────────────────
using Vec4 = std::array<double, 4>;

// ── helpers ────────────────────────────────────────────────────────────────
static std::vector<double> linseq(double lo, double hi, int n) {
    std::vector<double> v(n);
    for (int i = 0; i < n; ++i)
        v[i] = lo + i * (hi - lo) / (n - 1);
    return v;
}

static Vec4 normalise(Vec4 w) {
    double s = std::accumulate(w.begin(), w.end(), 0.0);
    for (auto& x : w) x /= s;
    return w;
}

// ── trait classes ─────────────────────────────────────────────────────────
// Order: LL, LH, HL, HH
struct Traits {
    Vec4 pi;   // payoff multiplier
    Vec4 tau;  // transferability
    Vec4 b;    // baseline frequency (uniform)
};

static Traits make_traits(double y, double tau_low, double tau_high) {
    return {
        .pi  = {1.0,      1.0,      1.0 + y,  1.0 + y },
        .tau = {tau_low,  tau_high, tau_low,  tau_high},
        .b   = {0.25,     0.25,     0.25,     0.25    }
    };
}

// ── strategy-choice distributions ────────────────────────────────────────
// Conformity: weight ∝ f^α
static Vec4 C_dist(const Vec4& f) {
    Vec4 w;
    for (int i = 0; i < 4; ++i) w[i] = std::pow(f[i], ALPHA);
    return normalise(w);
}

// Payoff bias: weight ∝ f · π^β
static Vec4 P_dist(const Vec4& f, const Vec4& pi) {
    Vec4 w;
    for (int i = 0; i < 4; ++i) w[i] = f[i] * std::pow(pi[i], BETA);
    return normalise(w);
}

// Mixed copying distribution for a resident at proportion p conformists
static Vec4 resident_copy_dist(const Vec4& f, const Vec4& pi, double p) {
    Vec4 cd = C_dist(f), pd = P_dist(f, pi);
    Vec4 r;
    for (int i = 0; i < 4; ++i) r[i] = p * cd[i] + (1.0 - p) * pd[i];
    return r;
}

// After retention filter (τ), renormalise; fall back to uniform if degenerate
static Vec4 retained_dist(const Vec4& f, const Vec4& pi,
                           const Vec4& tau, double p) {
    Vec4 q = resident_copy_dist(f, pi, p);
    Vec4 ret;
    double s = 0.0;
    for (int i = 0; i < 4; ++i) { ret[i] = q[i] * tau[i]; s += ret[i]; }
    if (s <= 0.0) { ret.fill(0.25); return ret; }
    for (auto& x : ret) x /= s;
    return ret;
}

// One generation of cultural transmission + baseline injection
static Vec4 update_f(const Vec4& f, const Vec4& pi, const Vec4& tau,
                     double p, double lambda, const Vec4& b) {
    Vec4 ret = retained_dist(f, pi, tau, p);
    Vec4 fn;
    for (int i = 0; i < 4; ++i) fn[i] = (1.0 - lambda) * ret[i] + lambda * b[i];
    return normalise(fn);
}

// Iterate to equilibrium frequency vector
static Vec4 f_equilibrium(const Vec4& pi, const Vec4& tau,
                           double p, double lambda, const Vec4& b) {
    Vec4 f = b;
    for (int iter = 0; iter < MAX_ITER; ++iter) {
        Vec4 fn = update_f(f, pi, tau, p, lambda, b);
        double mx = 0.0;
        for (int i = 0; i < 4; ++i) mx = std::max(mx, std::abs(fn[i] - f[i]));
        f = fn;
        if (mx < TOL_EQ) break;
    }
    return normalise(f);
}

// ── payoff comparison (selection gradient S = G_C − G_P) ─────────────────
static double selection_gradient(double p, double y,
                                  double tau_low, double tau_high, double lambda) {
    auto t       = make_traits(y, tau_low, tau_high);
    Vec4 f_star  = f_equilibrium(t.pi, t.tau, p, lambda, t.b);
    Vec4 cd      = C_dist(f_star);
    Vec4 pd      = P_dist(f_star, t.pi);
    double G_C = 0.0, G_P = 0.0;
    for (int i = 0; i < 4; ++i) {
        G_C += cd[i] * t.tau[i] * t.pi[i];
        G_P += pd[i] * t.tau[i] * t.pi[i];
    }
    return G_C - G_P;
}

// ── trajectory classification ─────────────────────────────────────────────
static std::string classify(const std::vector<double>& S, double tol = 1e-5) {
    double S_min = *std::min_element(S.begin(), S.end());
    double S_max = *std::max_element(S.begin(), S.end());
    double S_0   = S.front();
    double S_1   = S.back();

    // count sign changes among non-near-zero values
    int n_cross = 0, prev = 0;
    for (double s : S) {
        int sg = (std::abs(s) < tol) ? 0 : (s > 0.0 ? 1 : -1);
        if (sg != 0) {
            if (prev != 0 && sg != prev) ++n_cross;
            prev = sg;
        }
    }

    if (std::abs(S_min) < tol && std::abs(S_max) < tol) return "Boundary";
    if (S_min > 0.0)                                      return "Conformity always favored";
    if (S_max < 0.0)                                      return "Payoff bias always favored";
    if (n_cross > 1)                                      return "Multiple crossing";
    if (S_0 > 0.0 && S_1 < 0.0)                          return "Stable coexistence";
    if (S_0 < 0.0 && S_1 > 0.0)                          return "Bistability";
    if (S_0 < 0.0 && S_max > 0.0 && S_1 < 0.0)          return "Interior conformity window";
    if (S_0 > 0.0 && S_min < 0.0 && S_1 > 0.0)          return "Interior payoff-bias window";
    return "Boundary";
}

// ── grid row ───────────────────────────────────────────────────────────────
struct Row {
    double      tau_bar, lambda, tau_low, tau_high;
    double      S_0, S_1, S_min, S_max;
    std::string outcome;
};

// ── main ───────────────────────────────────────────────────────────────────
int main() {
    const auto p_grid      = linseq(P_LO, P_HI, P_GRID_N);
    const auto tau_bar_vec = linseq(TAU_BAR_LO, TAU_BAR_HI, N_TAU);
    const auto lambda_vec  = linseq(LAMBDA_LO,  LAMBDA_HI,  N_LAMBDA);

    // Build filtered grid points up front
    struct GP { double tau_bar, lambda, tau_low, tau_high; };
    std::vector<GP> pts;
    pts.reserve(N_TAU * N_LAMBDA);
    for (double tb : tau_bar_vec) {
        double tl = std::max(1e-6, tb - TAU_GAP / 2.0);
        double th = std::min(1.0,  tb + TAU_GAP / 2.0);
        if (tl >= th) continue;
        for (double lam : lambda_vec)
            pts.push_back({tb, lam, tl, th});
    }

    std::vector<Row> rows(pts.size());

    const int n = static_cast<int>(pts.size());
    const int pg = static_cast<int>(p_grid.size());

    #pragma omp parallel for schedule(dynamic, 32) default(none) \
        shared(pts, rows, p_grid) firstprivate(n, pg)
    for (int idx = 0; idx < n; ++idx) {
        const auto& gp = pts[idx];

        // compute S over the full p grid
        std::vector<double> S(pg);
        for (int pi = 0; pi < pg; ++pi)
            S[pi] = selection_gradient(p_grid[pi], Y_VAL,
                                        gp.tau_low, gp.tau_high, gp.lambda);

        double S_min = *std::min_element(S.begin(), S.end());
        double S_max = *std::max_element(S.begin(), S.end());

        rows[idx] = {
            gp.tau_bar, gp.lambda, gp.tau_low, gp.tau_high,
            S.front(), S.back(), S_min, S_max,
            classify(S)
        };
    }

    // ── write CSV ──────────────────────────────────────────────────────────
    std::ofstream csv("heatmap.csv");
    csv << std::setprecision(10);
    csv << "tau_bar,lambda,tau_low,tau_high,y,"
           "S_0,S_1,S_min,S_max,trajectory_outcome\n";
    for (const auto& r : rows) {
        csv << r.tau_bar  << ',' << r.lambda   << ','
            << r.tau_low  << ',' << r.tau_high << ','
            << Y_VAL      << ','
            << r.S_0      << ',' << r.S_1      << ','
            << r.S_min    << ',' << r.S_max    << ','
            << r.outcome  << '\n';
    }

    std::cout << "Wrote " << rows.size() << " rows to heatmap.csv\n";
    return 0;
}