if (rstudioapi::isAvailable()) setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(readr)
library(dplyr)
library(ggplot2)
library(stringr)
library(purrr)
library(tidyr)
library(patchwork)

dir <- "build/targeted_endpoint_trajectory_slices"

eta_P_fixed <- 1.5
chi_C_fixed <- 0
kappa_values <- c(0.2, 0.5, 0.8)

beta_C_values <- c(2)
beta_P_values <- c(2)

tag <- function(x) str_replace(sprintf("%.3f", x), "\\.", "p")

read_slice <- function(
    kappa,
    eta_P = eta_P_fixed,
    chi_C = chi_C_fixed,
    beta_C,
    beta_P
) {
    file <- file.path(
        dir,
        paste0(
            "trajectory_slice_betaC_", tag(beta_C),
            "_betaP_", tag(beta_P),
            "_kappa_", tag(kappa),
            "_etaP_", tag(eta_P),
            "_chiC_", tag(chi_C),
            ".csv"
        )
    )
    
    if (!file.exists(file)) {
        stop(
            "Could not find slice file for beta_C=", beta_C,
            ", beta_P=", beta_P,
            ", kappa=", kappa,
            ", eta_P=", eta_P,
            ", chi_C=", chi_C,
            call. = FALSE
        )
    }
    
    dat <- read_csv(file, show_col_types = FALSE)

    dat %>%
        mutate(
            beta_C = beta_C,
            beta_P = beta_P,
            kappa = kappa,
            eta_P = eta_P,
            chi_C = chi_C
        )
}

M <- function(a) {
    2 * (a + 1) / (a + 2)
}

A_fun <- function(kappa, eta, beta_C) {
    ((1 - kappa) + kappa * exp(-eta)) /
        ((1 - kappa) + kappa * exp(-beta_C * eta))
}

Z_fun <- function(chi, beta_C, beta_P) {
    M(chi + beta_P) / M(beta_C * chi)
}

S_fun <- function(p, kappa, eta_P, eta_C, chi_C, chi_P, beta_C, beta_P) {
    eta_p <- eta_P + p * (eta_C - eta_P)
    chi_p <- chi_P + p * (chi_C - chi_P)
    A_fun(kappa, eta_p, beta_C) - Z_fun(chi_p, beta_C, beta_P)
}

trajectory_levels <- c(
    "payoff_bias_always_favored",
    "stable_coexistence",
    "bistability",
    "conformity_always_favored",
    "interior_conformity_window",
    "interior_payoff_bias_window",
    "multiple_crossing",
    "boundary"
)

trajectory_labels <- c(
    payoff_bias_always_favored = "Payoff bias always favored",
    stable_coexistence = "Stable coexistence",
    bistability = "Bistability",
    conformity_always_favored = "Conformity always favored",
    interior_conformity_window = "Interior conformity window",
    interior_payoff_bias_window = "Interior payoff-bias window",
    multiple_crossing = "Multiple crossing",
    boundary = "Boundary"
)

df_maps <- crossing(
    beta_C = beta_C_values,
    beta_P = beta_P_values,
    kappa = kappa_values
) %>%
    pmap_dfr(
        \(beta_C, beta_P, kappa) read_slice(
            kappa = kappa,
            beta_C = beta_C,
            beta_P = beta_P
        )
    ) %>%
    filter(trajectory_outcome != "invalid") %>%
    mutate(
        kappa_lab = factor(
            kappa,
            levels = kappa_values,
            labels = paste0("Constraint strength (κ) = ", kappa_values)
        ),
        trajectory_outcome = factor(
            trajectory_outcome,
            levels = trajectory_levels,
            labels = trajectory_labels[trajectory_levels]
        )
    )

# Pick one clean point from each kappa panel.
# Point 2 is stable coexistence, chosen to have an internal equilibrium near p = 0.5.
points_df <- bind_rows(
    df_maps %>%
        filter(
            kappa == 0.2,
            eta_P == 1.5,
            chi_C == 0,
            trajectory_outcome == "Payoff bias always favored",
            eta_C > 2.5,
            eta_C < 7,
            chi_P > 0.2,
            chi_P < 0.8
        ) %>%
        mutate(margin = -S_max) %>%
        arrange(abs(eta_C - 4.5), abs(chi_P - 0.5), desc(margin)) %>%
        slice(1) %>%
        mutate(point = "1", label = "Payoff bias always favored"),
    
    df_maps %>%
        filter(
            kappa == 0.5,
            eta_P == 1.5,
            chi_C == 0,
            trajectory_outcome == "Stable coexistence",
            !is.na(p_cross_1),
            p_cross_1 > 0.35,
            p_cross_1 < 0.65,
            eta_C > 2.5,
            eta_C < 7,
            chi_P > 0.7,
            chi_P < 1.6
        ) %>%
        arrange(abs(p_cross_1 - 0.5), abs(eta_C - 4.5), abs(chi_P - 1.1)) %>%
        slice(1) %>%
        mutate(point = "2", label = "Stable coexistence"),
    
    df_maps %>%
        filter(
            kappa == 0.8,
            eta_P == 1.5,
            #chi_C == 0,
            trajectory_outcome == "Conformity always favored",
            eta_C > 1.78
        ) %>%
        mutate(margin = S_min) %>%
        arrange(abs(eta_C - 0.5), abs(chi_P - 1.5), desc(margin)) %>%
        slice(1) %>%
        mutate(point = "3", label = "Conformity always favored")
) %>%
    select(point, label, beta_C, beta_P, kappa, eta_P, chi_C, eta_C, chi_P, kappa_lab, p_cross_1)

print(points_df)



curve_grid <- seq(0, 1, length.out = 800)

point_levels <- points_df %>%
    mutate(point_lab = paste0("Point ", point, ": ", label)) %>%
    pull(point_lab)

df_curves <- points_df %>%
    crossing(p = curve_grid) %>%
    mutate(
        S = S_fun(p, kappa, eta_P, eta_C, chi_C, chi_P, beta_C, beta_P),
        point_lab = paste0("Point ", point, ": ", label),
        point_lab = factor(point_lab, levels = point_levels)
    )

curve_tags <- df_curves %>%
    distinct(point_lab) %>%
    mutate(panel_tag = LETTERS[row_number() + nrow(map_tags)])

map_base <- function(dat, show_y = FALSE) {
    ggplot(dat, aes(x = eta_C, y = chi_P, fill = trajectory_outcome)) +
        geom_raster() +
        geom_point(
            data = points_df %>% filter(kappa_lab == unique(dat$kappa_lab)),
            aes(x = eta_C, y = chi_P),
            inherit.aes = FALSE,
            shape = 21,
            size = 3.6,
            stroke = 0.8,
            fill = "white"
        ) +
        geom_text(
            data = points_df %>% filter(kappa_lab == unique(dat$kappa_lab)),
            aes(x = eta_C, y = chi_P, label = point),
            inherit.aes = FALSE,
            size = 3.2,
            fontface = "bold"
        ) +
        coord_cartesian(expand = FALSE) +
        scale_fill_manual(
            values = c(
                "Payoff bias always favored" = "#4575B4",
                "Stable coexistence" = "#66BD63",
                "Bistability" = "#FDAE61",
                "Conformity always favored" = "#D73027",
                "Interior conformity window" = "#B2ABD2",
                "Interior payoff-bias window" = "#A6DBA0",
                "Multiple crossing" = "grey40",
                "Boundary" = "grey75"
            )
        ) +
        labs(
            title = unique(dat$kappa_lab),
            x = expression("Accessibility filtering under conformist residents" ~ eta[C]),
            y = if (show_y) expression("Payoff vis. under payoff-biased residents" ~ chi[P]) else NULL,
            fill = "Trajectory outcome"
        ) +
        theme_classic(base_size = 9) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0.5, ),
            legend.position = "none",
            axis.title.y = if (show_y) element_text() else element_blank(),
            axis.text.y = if (show_y) element_text() else element_blank(),
            axis.ticks.y = if (show_y) element_line() else element_blank()
        )
}

curve_base <- function(dat, show_y = FALSE) {
    ggplot(dat, aes(x = p, y = S)) +
        geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed") +
        geom_line(linewidth = 0.9) +
        labs(
            title = unique(dat$point_lab),
            x = "Frequency of conformists in resident population",
            y = if (show_y) "Selection gradient" else NULL
        ) +
        theme_classic(base_size = 9) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0.5),
            axis.title.y = if (show_y) element_text() else element_blank(),
            axis.text.y = if (show_y) element_text() else element_blank()
        )
}

map_list <- df_maps %>%
    group_split(kappa_lab) %>%
    imap(~ map_base(.x, show_y = .y == 1))

curve_list <- df_curves %>%
    group_split(point_lab) %>%
    imap(~ curve_base(.x, show_y = .y == 1))

legend_plot <- ggplot(df_maps, aes(x = eta_C, y = chi_P, fill = trajectory_outcome)) +
    geom_raster() +
    scale_fill_manual(
        values = c(
            "Payoff bias always favored" = "#4575B4",
            "Stable coexistence" = "#66BD63",
            "Bistability" = "#FDAE61",
            "Conformity always favored" = "#D73027",
            "Interior conformity window" = "#B2ABD2",
            "Interior payoff-bias window" = "#A6DBA0",
            "Multiple crossing" = "grey40",
            "Boundary" = "grey75"
        )
    ) +
    labs(fill = "Trajectory outcome") +
    theme_classic(base_size = 9) +
    theme(legend.position = "bottom")

shared_legend <- get_legend(legend_plot)

top_row <- plot_grid(
    plotlist = map_list,
    nrow = 1,
    labels = LETTERS[1:length(map_list)],
    label_fontface = "bold",
    label_size = 12
)

bottom_row <- plot_grid(
    plotlist = curve_list,
    nrow = 1,
    labels = LETTERS[(length(map_list) + 1):(length(map_list) + length(curve_list))],
    label_fontface = "bold",
    label_size = 12
)

fig_endpoint <- plot_grid(
    top_row,
    bottom_row,
    shared_legend,
    ncol = 1,
    rel_heights = c(1.15, 0.85, 0.18)
)

fig_endpoint




##### Fig 1 ####


# Parameters
beta_C <- 2
kappa_values <- c(0.1, 0.5, 0.75, 0.9)

# Accessibility advantage of conformity over payoff bias
A_fun <- function(kappa, eta, beta_C) {
    ((1 - kappa) + kappa * exp(-eta)) /
        ((1 - kappa) + kappa * exp(-beta_C * eta))
}

df_A <- expand.grid(
    kappa = kappa_values,
    eta = seq(0, 6, length.out = 600)
)

df_A <- df_A %>%
    mutate(
        A = A_fun(kappa, eta, beta_C),
        kappa_lab = factor(
            kappa,
            levels = kappa_values,
            labels = paste0("Constraint strength (\u03BA) = ", kappa_values)
        )
    )

p1 <- ggplot(df_A, aes(x = eta, y = A)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_line(linewidth = 1) +
    facet_wrap(~ kappa_lab, ncol = 2) +
    labs(
        x = expression("Accessibility filtering" ~ (eta)),
        y = expression("Accessibility advantage" ~ A(kappa, eta))
    ) +
    theme_classic(base_size = 13)

p1



##### Figure 2 ####

library(ggplot2)
library(dplyr)

# Parameters
beta_C <- 2
beta_P <- 2
kappa_values <- c(0.1, 0.5, 0.75, 0.9)

# Payoff moment function, assuming payoff distribution ~ Uniform(0, 2)
M <- function(a) {
    2 * (a + 1) / (a + 2)
}

# Conditional payoff advantage of payoff bias over conformity
Z_fun <- function(chi, beta_C, beta_P) {
    M(chi + beta_P) / M(beta_C * chi)
}

df_Z <- expand.grid(
    kappa = kappa_values,
    chi = seq(0, 6, length.out = 600)
)

df_Z <- df_Z %>%
    mutate(
        Z = Z_fun(chi, beta_C, beta_P),
        kappa_lab = factor(
            kappa,
            levels = kappa_values,
            labels = paste0("Constraint strength (\u03BA) = ", kappa_values)
        )
    )

p2 <- ggplot(df_Z, aes(x = chi, y = Z)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.4) +
    geom_line(linewidth = 1) +
    labs(
        x = expression("Payoff visibility" ~ (chi)),
        y = expression("Conditional payoff advantage" ~ Z(chi))
    ) +
    theme_classic(base_size = 13)

p2


##### Figure 3 ####


library(ggplot2)
library(dplyr)

# Parameters
beta_C <- 2
beta_P <- 2
kappa_values <- c(0, 0.5, 0.8, 0.95)

# Functions
M <- function(a) {
    2 * (a + 1) / (a + 2)
}

A_fun <- function(kappa, eta, beta_C) {
    ((1 - kappa) + kappa * exp(-eta)) /
        ((1 - kappa) + kappa * exp(-beta_C * eta))
}

Z_fun <- function(chi, beta_C, beta_P) {
    M(chi + beta_P) / M(beta_C * chi)
}

df_phase <- expand.grid(
    kappa = kappa_values,
    eta = seq(0, 6, length.out = 400),
    chi = seq(0, 6, length.out = 400)
)

df_phase <- df_phase %>%
    mutate(
        A = A_fun(kappa, eta, beta_C),
        Z = Z_fun(chi, beta_C, beta_P),
        S = A - Z,
        kappa_lab = factor(
            kappa,
            levels = kappa_values,
            labels = paste0("Constraint strength (\u03BA) = ", kappa_values)
        )
    )

p3 <- ggplot(df_phase, aes(x = eta, y = chi, fill = S)) +
    geom_raster(interpolate = TRUE) +
    geom_contour(
        aes(z = S),
        breaks = 0,
        color = "black",
        linewidth = 0.8
    ) +
    facet_wrap(~ kappa_lab, ncol = 2) +
    scale_fill_gradient2(
        name = expression(S == A - Z),
        low = "#4575B4",
        mid = "white",
        high = "#D73027",
        midpoint = 0
    ) +
    labs(
        x = expression("Accessibility filtering" ~ (eta)),
        y = expression("Payoff visibility" ~ (chi))
    ) +
    theme_classic(base_size = 13)

p3




















##### Figure 1: Fixed ecology baseline ####

# Parameters
beta_C <- 2
beta_P <- 2
eta_fixed <- 2

# Payoff moment function, assuming payoff distribution ~ Uniform(0, 2)
M <- function(a) {
    2 * (a + 1) / (a + 2)
}

# Probability of selecting an accessible trait
Q_fun <- function(kappa, eta, beta_visibility) {
    (1 - kappa) / ((1 - kappa) + kappa * exp(-beta_visibility * eta))
}

# Expected gains
G_C_fun <- function(kappa, chi, eta, beta_C) {
    Q_fun(kappa, eta, beta_C) * M(beta_C * chi)
}

G_P_fun <- function(kappa, chi, eta, beta_P) {
    Q_fun(kappa, eta, 1) * M(chi + beta_P)
}

# Parameter grid
df_fixed <- expand.grid(
    kappa = seq(0, 0.95, length.out = 500),
    chi = seq(0, 2, length.out = 500)
)

df_fixed <- df_fixed %>%
    mutate(
        G_C = G_C_fun(kappa, chi, eta_fixed, beta_C),
        G_P = G_P_fun(kappa, chi, eta_fixed, beta_P),
        S = G_C - G_P,
        favored = case_when(
            S > 0 ~ "Conformity",
            S < 0 ~ "Payoff bias",
            TRUE ~ "Equal"
        )
    )

p1 <- ggplot(df_fixed, aes(x = kappa, y = chi, fill = S)) +
    geom_raster(interpolate = TRUE) +
    geom_contour(
        aes(z = S),
        breaks = 0,
        color = "black",
        linewidth = 0.8
    ) +
    scale_fill_gradient2(
        name = expression(S == G[C] - G[P]),
        low = "#4575B4",
        mid = "white",
        high = "#D73027",
        midpoint = 0
    ) +
    labs(
        x = expression("Local constraint strength" ~ (kappa)),
        y = expression("Payoff visibility" ~ (chi)),
        subtitle = expression(
            eta == 2 * "," ~ beta[C] == 2 * "," ~ beta[P] == 2
        )
    ) +
    theme_classic(base_size = 13)

p1





library(ggplot2)
library(dplyr)
library(patchwork)

##### Figure 2: DAG calibration of eta and chi ####

# to-do:copy over the loading of df from ecodag, 
# add mean_prereq and make resident strategy a factor


df_calib <- df %>%
    filter(
        resident_strategy == "Payoff bias",
        social_learning_failure_free == 0
    ) %>%
    mutate(
        R = mean_prereq,
        beta_P = beta_payoff
    )

# Panel A: accessibility filtering as a function of local kappa
eta_by_kappa <- df_calib %>%
    group_by(beta_P, local_kappa) %>%
    summarise(
        mean_eta = weighted.mean(mean_eta, num_payoff_estimates, na.rm = TRUE),
        n = n(),
        .groups = "drop"
    )

p_eta <- ggplot(
    eta_by_kappa,
    aes(x = local_kappa, y = mean_eta, color = factor(beta_P), group = beta_P)
) +
    geom_hline(yintercept = 2, linetype = "dashed", linewidth = 0.4) +
    geom_point(aes(size = n), alpha = 0.75) +
    geom_line(linewidth = 0.8) +
    geom_smooth(se = FALSE, linewidth = 1, method = "loess", span = 0.7) +
    scale_size_continuous(range = c(1.5, 5), guide = "none") +
    labs(
        x = expression("Local constraint strength" ~ (kappa)),
        y = expression("Accessibility filtering" ~ (eta)),
        color = expression(beta[P]),
        title = expression("A. Accessibility filtering stabilizes once " * kappa * " is moderate")
    ) +
    theme_classic(base_size = 13)

# Panel B: payoff visibility as a function of global R
chi_by_R <- df_calib %>%
    group_by(beta_P, R) %>%
    summarise(
        mean_chi = weighted.mean(mean_chi, num_payoff_estimates, na.rm = TRUE),
        n = n(),
        .groups = "drop"
    )

p_chi <- ggplot(
    chi_by_R,
    aes(x = R, y = mean_chi, color = factor(beta_P), group = beta_P)
) +
    geom_point(aes(size = n), alpha = 0.75) +
    geom_line(linewidth = 0.8) +
    geom_smooth(se = FALSE, linewidth = 1, method = "loess", span = 0.7) +
    scale_size_continuous(range = c(1.5, 5), guide = "none") +
    labs(
        x = "Global hierarchy strength (R)",
        y = expression("Payoff visibility" ~ (chi[P])),
        color = expression(beta[P]),
        title = expression("B. Payoff visibility declines with global hierarchy")
    ) +
    theme_classic(base_size = 13)

p2 <- p_eta + p_chi +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

p2

##### Figure 3: Strategy-created payoff visibility across kappa and R ####

# Parameters
beta_C_val <- 2
beta_P_val <- 2

# ABM-calibrated mapping
eta_fun <- function(kappa) {
    1.96 + 4.65 * exp(-8.85 * kappa)
}
chi_P_fun <- function(R) {
    1.11 * exp(-1.18 * (R - 1))
}

M <- function(a) {
    2 * (a + 1) / (a + 2)
}

Q_fun <- function(kappa, eta, beta_visibility) {
    (1 - kappa) / ((1 - kappa) + kappa * exp(-beta_visibility * eta))
}

G_C_fun <- function(kappa, chi) {
    eta <- eta_fun(kappa)
    Q_fun(kappa, eta, beta_C_val) * M(beta_C_val * chi)
}

G_P_fun <- function(kappa, chi) {
    eta <- eta_fun(kappa)
    Q_fun(kappa, eta, 1) * M(chi + beta_P_val)
}

S_fun <- function(p, kappa, R) {
    chi <- (1 - p) * chi_P_fun(R)
    G_C_fun(kappa, chi) - G_P_fun(kappa, chi)
}

classify_trajectory <- function(S_vals, tol = 1e-5) {
    S_min <- min(S_vals)
    S_max <- max(S_vals)
    S_0 <- S_vals[1]
    S_1 <- S_vals[length(S_vals)]
    
    signs <- sign(S_vals)
    signs[abs(S_vals) < tol] <- 0
    nonzero_signs <- signs[signs != 0]
    
    n_cross <- if (length(nonzero_signs) <= 1) {
        0
    } else {
        sum(diff(nonzero_signs) != 0)
    }
    
    case_when(
        abs(S_min) < tol & abs(S_max) < tol ~ "boundary",
        S_min > 0 ~ "conformity_always_favored",
        S_max < 0 ~ "payoff_bias_always_favored",
        n_cross > 1 ~ "multiple_crossing",
        S_0 > 0 & S_1 < 0 ~ "stable_coexistence",
        S_0 < 0 & S_1 > 0 ~ "bistability",
        S_0 < 0 & S_max > 0 & S_1 < 0 ~ "interior_conformity_window",
        S_0 > 0 & S_min < 0 & S_1 > 0 ~ "interior_payoff_bias_window",
        TRUE ~ "boundary"
    )
}

find_crossing <- function(p_grid, S_vals) {
    idx <- which(diff(sign(S_vals)) != 0)
    
    if (length(idx) == 0) return(NA_real_)
    
    i <- idx[1]
    approx(
        x = c(S_vals[i], S_vals[i + 1]),
        y = c(p_grid[i], p_grid[i + 1]),
        xout = 0
    )$y
}

trajectory_levels <- c(
    "payoff_bias_always_favored",
    "stable_coexistence",
    "bistability",
    "conformity_always_favored",
    "interior_conformity_window",
    "interior_payoff_bias_window",
    "multiple_crossing",
    "boundary"
)

trajectory_labels <- c(
    payoff_bias_always_favored = "Payoff bias always favored",
    stable_coexistence = "Stable coexistence",
    bistability = "Bistability",
    conformity_always_favored = "Conformity always favored",
    interior_conformity_window = "Interior conformity window",
    interior_payoff_bias_window = "Interior payoff-bias window",
    multiple_crossing = "Multiple crossing",
    boundary = "Boundary"
)

trajectory_cols <- c(
    "Payoff bias always favored" = "#4575B4",
    "Stable coexistence" = "#66BD63",
    "Bistability" = "#FDAE61",
    "Conformity always favored" = "#D73027",
    "Interior conformity window" = "#B2ABD2",
    "Interior payoff-bias window" = "#A6DBA0",
    "Multiple crossing" = "grey40",
    "Boundary" = "grey75"
)

p_grid <- seq(0, 1, length.out = 600)

df_map <- expand.grid(
    kappa = seq(0, 0.95, length.out = 240),
    R = seq(1, 3.5, length.out = 240)
) %>%
    as_tibble() %>%
    mutate(
        S_vals = map2(kappa, R, ~ S_fun(p_grid, .x, .y)),
        S_0 = map_dbl(S_vals, 1),
        S_1 = map_dbl(S_vals, length),
        S_min = map_dbl(S_vals, min),
        S_max = map_dbl(S_vals, max),
        p_cross_1 = map_dbl(S_vals, ~ find_crossing(p_grid, .x)),
        trajectory_key = map_chr(S_vals, classify_trajectory),
        trajectory_outcome = factor(
            trajectory_labels[trajectory_key],
            levels = trajectory_labels[trajectory_levels]
        ),
        chi_P = chi_P_fun(R)
    )

points_df <- bind_rows(
    df_map %>%
        filter(trajectory_outcome == "Payoff bias always favored") %>%
        arrange(abs(kappa - 0.15), abs(R - 1.25)) %>%
        slice(1) %>%
        mutate(point = "1", label = "Payoff bias always favored"),
    
    df_map %>%
        filter(
            trajectory_outcome == "Stable coexistence",
            !is.na(p_cross_1),
            R > 1.2
        ) %>%
        arrange(abs(p_cross_1 - 0.5), abs(kappa - 0.6), abs(R - 1.8)) %>%
        slice(1) %>%
        mutate(point = "2", label = "Stable coexistence"),
    
    df_map %>%
        filter(
            trajectory_outcome == "Conformity always favored",
            kappa > 0.9
        ) %>%
        arrange(abs(kappa - 0.92), abs(R - 2.5)) %>%
        slice(1) %>%
        mutate(point = "3", label = "Conformity always favored")
) %>%
    select(point, label, kappa, R, chi_P, p_cross_1)

print(points_df)

df_curves <- points_df %>%
    tidyr::expand_grid(p = p_grid) %>%
    mutate(
        S = S_fun(p, kappa, R),
        point_lab = paste0("Point ", point, ": ", label),
        point_lab = factor(point_lab, levels = unique(point_lab))
    )

p_map <- ggplot(df_map, aes(x = kappa, y = R, fill = trajectory_outcome)) +
    geom_raster() +
    geom_point(
        data = points_df,
        aes(x = kappa, y = R),
        inherit.aes = FALSE,
        shape = 21,
        size = 3.8,
        stroke = 0.8,
        fill = "white"
    ) +
    geom_text(
        data = points_df,
        aes(x = kappa, y = R, label = point),
        inherit.aes = FALSE,
        size = 3.2,
        fontface = "bold"
    ) +
    scale_fill_manual(values = trajectory_cols, drop = FALSE) +
    coord_cartesian(expand = FALSE) +
    labs(
        x = "Local constraint strength (κ)",
        y = "Global hierarchy strength (R)",
        fill = "Trajectory outcome"
    ) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom")

curve_base <- function(dat, show_y = FALSE) {
    ggplot(dat, aes(x = p, y = S)) +
        geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed") +
        geom_line(linewidth = 0.9) +
        labs(
            title = unique(dat$point_lab),
            x = "Frequency of conformists (p)",
            y = if (show_y) "Selection gradient" else NULL
        ) +
        theme_classic(base_size = 9) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0.5),
            axis.title.y = if (show_y) element_text() else element_blank(),
            axis.text.y = if (show_y) element_text() else element_blank(),
            axis.ticks.y = if (show_y) element_line() else element_blank()
        )
}

curve_list <- df_curves %>%
    group_split(point_lab) %>%
    imap(~ curve_base(.x, show_y = .y == 1))

bottom_row <- plot_grid(
    plotlist = curve_list,
    nrow = 1,
    labels = LETTERS[2:(length(curve_list) + 1)],
    label_fontface = "bold",
    label_size = 12
)

legend_plot <- ggplot(df_map, aes(x = kappa, y = R, fill = trajectory_outcome)) +
    geom_raster() +
    scale_fill_manual(values = trajectory_cols) +
    labs(fill = "Trajectory outcome") +
    theme_classic(base_size = 9) +
    theme(legend.position = "bottom")

shared_legend <- get_legend(legend_plot)

fig3 <- plot_grid(
    p_map + theme(legend.position = "none"),
    bottom_row,
    shared_legend,
    ncol = 1,
    rel_heights = c(1.25, 0.8, 0.18),
    labels = c("A", "", ""),
    label_fontface = "bold",
    label_size = 12
)

fig3
