#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

struct Params {
    double eta_min = 0.0;
    double eta_max = 8.0;
    int eta_n = 800;

    double chi_min = 0.0;
    double chi_max = 2.0;
    int chi_n = 800;

    int p_n = 401;

    std::vector<double> beta_C_values{2.0, 3.0, 5.0};
    std::vector<double> beta_P_values{2.0, 3.0, 5.0};
    std::vector<double> kappa_values{0.0};
    std::vector<double> eta_P_values{1.5, 2.0, 2.5,3.5, 4.5};
    std::vector<double> chi_C_values{0.0};

    double tol = 1e-10;

    std::string out_dir = "targeted_endpoint_trajectory_slices";
};

enum class EndpointOutcome : std::uint8_t {
    PayoffBiasEndpointStable = 0,
    ReciprocalInvasion      = 1,
    Bistability             = 2,
    ConformityEndpointStable= 3,
    Boundary                = 4,
    Invalid                 = 5
};

enum class TrajectoryOutcome : std::uint8_t {
    PayoffBiasAlwaysFavored       = 0,
    ConformityAlwaysFavored       = 1,
    StableCoexistence             = 2,
    Bistability                   = 3,
    InteriorConformityWindow      = 4,
    InteriorPayoffBiasWindow      = 5,
    MultipleCrossing              = 6,
    Boundary                      = 7,
    Invalid                       = 8
};

std::string endpoint_name(EndpointOutcome outcome) {
    switch (outcome) {
        case EndpointOutcome::PayoffBiasEndpointStable:  return "payoff_bias_endpoint_stable";
        case EndpointOutcome::ReciprocalInvasion:        return "reciprocal_invasion";
        case EndpointOutcome::Bistability:               return "bistability";
        case EndpointOutcome::ConformityEndpointStable:  return "conformity_endpoint_stable";
        case EndpointOutcome::Boundary:                  return "boundary";
        case EndpointOutcome::Invalid:                   return "invalid";
    }
    return "unknown";
}

std::string trajectory_name(TrajectoryOutcome outcome) {
    switch (outcome) {
        case TrajectoryOutcome::PayoffBiasAlwaysFavored:    return "payoff_bias_always_favored";
        case TrajectoryOutcome::ConformityAlwaysFavored:    return "conformity_always_favored";
        case TrajectoryOutcome::StableCoexistence:          return "stable_coexistence";
        case TrajectoryOutcome::Bistability:                return "bistability";
        case TrajectoryOutcome::InteriorConformityWindow:   return "interior_conformity_window";
        case TrajectoryOutcome::InteriorPayoffBiasWindow:   return "interior_payoff_bias_window";
        case TrajectoryOutcome::MultipleCrossing:           return "multiple_crossing";
        case TrajectoryOutcome::Boundary:                   return "boundary";
        case TrajectoryOutcome::Invalid:                    return "invalid";
    }
    return "unknown";
}

double linspace_value(double lo, double hi, int n, int i) {
    if (n <= 1) return lo;
    return lo + (hi - lo) * static_cast<double>(i) / static_cast<double>(n - 1);
}

double M(double a) {
    return 2.0 * (a + 1.0) / (a + 2.0);
}

double A_fun(double kappa, double eta, double beta_C) {
    const double numerator = (1.0 - kappa) + kappa * std::exp(-eta);
    const double denominator = (1.0 - kappa) + kappa * std::exp(-beta_C * eta);
    return numerator / denominator;
}

double Z_fun(double chi, double beta_C, double beta_P) {
    return M(chi + beta_P) / M(beta_C * chi);
}

double S_fun(
    double p,
    double kappa,
    double eta_P,
    double eta_C,
    double chi_C,
    double chi_P,
    double beta_C,
    double beta_P
) {
    const double eta = eta_P + p * (eta_C - eta_P);
    const double chi = chi_P + p * (chi_C - chi_P);
    return A_fun(kappa, eta, beta_C) - Z_fun(chi, beta_C, beta_P);
}

EndpointOutcome classify_endpoint(double S0, double S1, double tol) {
    if (S0 < -tol && S1 < -tol) return EndpointOutcome::PayoffBiasEndpointStable;
    if (S0 >  tol && S1 < -tol) return EndpointOutcome::ReciprocalInvasion;
    if (S0 < -tol && S1 >  tol) return EndpointOutcome::Bistability;
    if (S0 >  tol && S1 >  tol) return EndpointOutcome::ConformityEndpointStable;
    return EndpointOutcome::Boundary;
}

int sign_tol(double x, double tol) {
    if (x > tol) return 1;
    if (x < -tol) return -1;
    return 0;
}

struct TrajectorySummary {
    TrajectoryOutcome outcome = TrajectoryOutcome::Invalid;
    double S0 = std::numeric_limits<double>::quiet_NaN();
    double S1 = std::numeric_limits<double>::quiet_NaN();
    double S_min = std::numeric_limits<double>::infinity();
    double S_max = -std::numeric_limits<double>::infinity();
    int n_crossings = 0;
    double p_cross_1 = std::numeric_limits<double>::quiet_NaN();
    double p_cross_2 = std::numeric_limits<double>::quiet_NaN();
};

TrajectorySummary classify_trajectory(
    double kappa,
    double eta_P,
    double eta_C,
    double chi_C,
    double chi_P,
    double beta_C,
    double beta_P,
    const Params& par
) {
    TrajectorySummary out;

    std::vector<int> signs;
    signs.reserve(static_cast<std::size_t>(par.p_n));

    std::vector<double> p_values;
    p_values.reserve(static_cast<std::size_t>(par.p_n));

    std::vector<double> S_values;
    S_values.reserve(static_cast<std::size_t>(par.p_n));

    bool has_boundary_value = false;

    for (int i = 0; i < par.p_n; ++i) {
        const double p = linspace_value(0.0, 1.0, par.p_n, i);
        const double S = S_fun(
            p, kappa, eta_P, eta_C, chi_C, chi_P, beta_C, beta_P
        );

        if (i == 0) out.S0 = S;
        if (i == par.p_n - 1) out.S1 = S;

        out.S_min = std::min(out.S_min, S);
        out.S_max = std::max(out.S_max, S);

        const int s = sign_tol(S, par.tol);
        if (s == 0) has_boundary_value = true;

        p_values.push_back(p);
        S_values.push_back(S);
        signs.push_back(s);
    }

    bool any_pos = false;
    bool any_neg = false;
    for (int s : signs) {
        if (s > 0) any_pos = true;
        if (s < 0) any_neg = true;
    }

    if (!any_pos && any_neg) {
        out.outcome = has_boundary_value
            ? TrajectoryOutcome::Boundary
            : TrajectoryOutcome::PayoffBiasAlwaysFavored;
        return out;
    }

    if (any_pos && !any_neg) {
        out.outcome = has_boundary_value
            ? TrajectoryOutcome::Boundary
            : TrajectoryOutcome::ConformityAlwaysFavored;
        return out;
    }

    std::vector<int> compressed_signs;
    std::vector<int> compressed_indices;

    for (int i = 0; i < par.p_n; ++i) {
        if (signs[i] == 0) continue;

        if (compressed_signs.empty() || signs[i] != compressed_signs.back()) {
            compressed_signs.push_back(signs[i]);
            compressed_indices.push_back(i);
        }
    }

    out.n_crossings = std::max(0, static_cast<int>(compressed_signs.size()) - 1);

    auto estimate_crossing = [&](int left_idx, int right_idx) {
        int lo = std::min(left_idx, right_idx);
        int hi = std::max(left_idx, right_idx);

        while (lo > 0 && sign_tol(S_values[lo], par.tol) == 0) --lo;
        while (hi < par.p_n - 1 && sign_tol(S_values[hi], par.tol) == 0) ++hi;

        const double p0 = p_values[lo];
        const double p1 = p_values[hi];
        const double S0 = S_values[lo];
        const double S1 = S_values[hi];

        if (std::abs(S1 - S0) < par.tol) {
            return 0.5 * (p0 + p1);
        }

        return p0 - S0 * (p1 - p0) / (S1 - S0);
    };

    if (out.n_crossings >= 1) {
        out.p_cross_1 = estimate_crossing(compressed_indices[0], compressed_indices[1]);
    }

    if (out.n_crossings >= 2) {
        out.p_cross_2 = estimate_crossing(compressed_indices[1], compressed_indices[2]);
    }

    if (compressed_signs.size() == 2) {
        if (compressed_signs[0] > 0 && compressed_signs[1] < 0) {
            out.outcome = TrajectoryOutcome::StableCoexistence;
            return out;
        }

        if (compressed_signs[0] < 0 && compressed_signs[1] > 0) {
            out.outcome = TrajectoryOutcome::Bistability;
            return out;
        }
    }

    if (compressed_signs.size() == 3) {
        if (compressed_signs[0] < 0 &&
            compressed_signs[1] > 0 &&
            compressed_signs[2] < 0) {
            out.outcome = TrajectoryOutcome::InteriorConformityWindow;
            return out;
        }

        if (compressed_signs[0] > 0 &&
            compressed_signs[1] < 0 &&
            compressed_signs[2] > 0) {
            out.outcome = TrajectoryOutcome::InteriorPayoffBiasWindow;
            return out;
        }
    }

    out.outcome = TrajectoryOutcome::MultipleCrossing;
    return out;
}

std::string tag_double(double x) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(3) << x;
    std::string s = oss.str();
    std::replace(s.begin(), s.end(), '.', 'p');
    return s;
}

std::vector<double> eta_P_values_for_kappa(double kappa, const Params& par) {
    if (std::abs(kappa) <= par.tol) {
        return {0.0};
    }

    return par.eta_P_values;
}

struct Counts {
    std::array<std::uint64_t, 6> endpoint{0, 0, 0, 0, 0, 0};
    std::array<std::uint64_t, 9> trajectory{0, 0, 0, 0, 0, 0, 0, 0, 0};

    void add(EndpointOutcome e, TrajectoryOutcome t) {
        endpoint[static_cast<std::size_t>(e)]++;
        trajectory[static_cast<std::size_t>(t)]++;
    }

    std::uint64_t endpoint_valid_total() const {
        return endpoint[0] + endpoint[1] + endpoint[2] + endpoint[3] + endpoint[4];
    }

    std::uint64_t trajectory_valid_total() const {
        std::uint64_t total = 0;
        for (std::size_t i = 0; i < 8; ++i) total += trajectory[i];
        return total;
    }

    std::uint64_t total() const {
        std::uint64_t total = 0;
        for (auto x : trajectory) total += x;
        return total;
    }
};

void write_summary_header(std::ofstream& out) {
    out << "beta_C,beta_P,kappa,eta_P,chi_C,total,valid_total,"
        << "endpoint_payoff_bias_stable,endpoint_reciprocal_invasion,"
        << "endpoint_bistability,endpoint_conformity_stable,endpoint_boundary,endpoint_invalid,"
        << "traj_payoff_bias_always,traj_conformity_always,traj_stable_coexistence,"
        << "traj_bistability,traj_interior_conformity_window,traj_interior_payoff_bias_window,"
        << "traj_multiple_crossing,traj_boundary,traj_invalid\n";
}

void write_summary_row(
    std::ofstream& out,
    double beta_C,
    double beta_P,
    double kappa,
    double eta_P,
    double chi_C,
    const Counts& counts
) {
    const double endpoint_valid = static_cast<double>(counts.endpoint_valid_total());
    const double trajectory_valid = static_cast<double>(counts.trajectory_valid_total());
    const double total = static_cast<double>(counts.total());

    out << std::setprecision(12)
        << beta_C << ','
        << beta_P << ','
        << kappa << ','
        << eta_P << ','
        << chi_C << ','
        << counts.total() << ','
        << counts.trajectory_valid_total() << ',';

    for (std::size_t i = 0; i < counts.endpoint.size(); ++i) {
        if (i > 0) out << ',';

        if (i == static_cast<std::size_t>(EndpointOutcome::Invalid)) {
            out << (total > 0.0 ? counts.endpoint[i] / total : 0.0);
        } else {
            out << (endpoint_valid > 0.0 ? counts.endpoint[i] / endpoint_valid : 0.0);
        }
    }

    out << ',';

    for (std::size_t i = 0; i < counts.trajectory.size(); ++i) {
        if (i > 0) out << ',';

        if (i == static_cast<std::size_t>(TrajectoryOutcome::Invalid)) {
            out << (total > 0.0 ? counts.trajectory[i] / total : 0.0);
        } else {
            out << (trajectory_valid > 0.0 ? counts.trajectory[i] / trajectory_valid : 0.0);
        }
    }

    out << '\n';
}

void write_panel(
    const Params& par,
    double beta_C,
    double beta_P,
    double kappa,
    double eta_P,
    double chi_C,
    const std::vector<double>& eta_grid,
    const std::vector<double>& chi_grid,
    std::ofstream& summary_out
) {
    const std::string file =
        par.out_dir +
        "/trajectory_slice_betaC_" + tag_double(beta_C) +
        "_betaP_" + tag_double(beta_P) +
        "_kappa_" + tag_double(kappa) +
        "_etaP_" + tag_double(eta_P) +
        "_chiC_" + tag_double(chi_C) +
        ".csv";

    std::vector<std::string> rows;
    rows.resize(static_cast<std::size_t>(par.eta_n) * static_cast<std::size_t>(par.chi_n));

#ifdef _OPENMP
    const int n_threads = omp_get_max_threads();
#else
    const int n_threads = 1;
#endif

    std::vector<Counts> thread_counts(static_cast<std::size_t>(n_threads));

#pragma omp parallel for schedule(dynamic)
    for (int i_eta = 0; i_eta < par.eta_n; ++i_eta) {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif

        for (int i_chi = 0; i_chi < par.chi_n; ++i_chi) {
            const double eta_C = eta_grid[i_eta];
            const double chi_P = chi_grid[i_chi];

            EndpointOutcome endpoint_outcome = EndpointOutcome::Invalid;
            TrajectorySummary traj;
            traj.outcome = TrajectoryOutcome::Invalid;

            if (chi_P >= chi_C) {
                traj = classify_trajectory(
                    kappa, eta_P, eta_C, chi_C, chi_P, beta_C, beta_P, par
                );
                endpoint_outcome = classify_endpoint(traj.S0, traj.S1, par.tol);
            }

            thread_counts[static_cast<std::size_t>(tid)].add(
                endpoint_outcome, traj.outcome
            );

            std::ostringstream row;
            row << std::setprecision(10)
                << beta_C << ','
                << beta_P << ','
                << kappa << ','
                << eta_P << ','
                << chi_C << ','
                << eta_C << ','
                << chi_P << ',';

            if (std::isnan(traj.S0)) row << "NA,";
            else row << traj.S0 << ',';

            if (std::isnan(traj.S1)) row << "NA,";
            else row << traj.S1 << ',';

            if (std::isinf(traj.S_min)) row << "NA,";
            else row << traj.S_min << ',';

            if (std::isinf(traj.S_max)) row << "NA,";
            else row << traj.S_max << ',';

            row << traj.n_crossings << ',';

            if (std::isnan(traj.p_cross_1)) row << "NA,";
            else row << traj.p_cross_1 << ',';

            if (std::isnan(traj.p_cross_2)) row << "NA,";
            else row << traj.p_cross_2 << ',';

            row << endpoint_name(endpoint_outcome) << ','
                << trajectory_name(traj.outcome) << '\n';

            rows[static_cast<std::size_t>(i_eta) * par.chi_n + i_chi] = row.str();
        }
    }

    Counts counts;
    for (const auto& c : thread_counts) {
        for (std::size_t i = 0; i < counts.endpoint.size(); ++i) {
            counts.endpoint[i] += c.endpoint[i];
        }
        for (std::size_t i = 0; i < counts.trajectory.size(); ++i) {
            counts.trajectory[i] += c.trajectory[i];
        }
    }

    std::ofstream out(file);
    if (!out) {
        throw std::runtime_error("Could not open output file: " + file);
    }

    out << "beta_C,beta_P,kappa,eta_P,chi_C,eta_C,chi_P,"
        << "S0,S1,S_min,S_max,n_crossings,p_cross_1,p_cross_2,"
        << "endpoint_outcome,trajectory_outcome\n";

    for (const auto& row : rows) out << row;

    write_summary_row(summary_out, beta_C, beta_P, kappa, eta_P, chi_C, counts);

    const double valid = static_cast<double>(counts.trajectory_valid_total());

    std::cerr << "Finished "
              << "beta_C=" << beta_C
              << ", beta_P=" << beta_P
              << ", "
              << "kappa=" << kappa
              << ", eta_P=" << eta_P
              << ", chi_C=" << chi_C
              << " | valid=" << counts.trajectory_valid_total()
              << " | stable_coexistence="
              << (valid > 0.0
                    ? counts.trajectory[static_cast<std::size_t>(
                        TrajectoryOutcome::StableCoexistence
                      )] / valid
                    : 0.0)
              << " | interior_conformity_window="
              << (valid > 0.0
                    ? counts.trajectory[static_cast<std::size_t>(
                        TrajectoryOutcome::InteriorConformityWindow
                      )] / valid
                    : 0.0)
              << '\n';
}

int main() {
    Params par;

    std::filesystem::create_directories(par.out_dir);

    std::vector<double> eta_grid(par.eta_n);
    std::vector<double> chi_grid(par.chi_n);

    for (int i = 0; i < par.eta_n; ++i) {
        eta_grid[i] = linspace_value(par.eta_min, par.eta_max, par.eta_n, i);
    }

    for (int i = 0; i < par.chi_n; ++i) {
        chi_grid[i] = linspace_value(par.chi_min, par.chi_max, par.chi_n, i);
    }

    std::ofstream summary_out(par.out_dir + "/trajectory_slice_summary.csv");
    if (!summary_out) {
        throw std::runtime_error("Could not open summary output.");
    }

    write_summary_header(summary_out);

    for (double beta_C : par.beta_C_values) {
        for (double beta_P : par.beta_P_values) {
            for (double kappa : par.kappa_values) {
                for (double eta_P : eta_P_values_for_kappa(kappa, par)) {
                    for (double chi_C : par.chi_C_values) {
                        write_panel(
                            par,
                            beta_C,
                            beta_P,
                            kappa,
                            eta_P,
                            chi_C,
                            eta_grid,
                            chi_grid,
                            summary_out
                        );
                    }
                }
            }
        }
    }

    std::cerr << "Done. Output written to " << par.out_dir << '\n';
    return 0;
}
