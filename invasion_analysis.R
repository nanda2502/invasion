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

map_tags <- df_maps %>%
    distinct(kappa_lab) %>%
    arrange(kappa_lab) %>%
    mutate(panel_tag = LETTERS[row_number()])

p_maps <- ggplot(df_maps, aes(x = eta_C, y = chi_P, fill = trajectory_outcome)) +
    geom_raster() +
    geom_point(
        data = points_df,
        aes(x = eta_C, y = chi_P),
        inherit.aes = FALSE,
        shape = 21,
        size = 3.6,
        stroke = 0.8,
        fill = "white"
    ) +
    geom_text(
        data = points_df,
        aes(x = eta_C, y = chi_P, label = point),
        inherit.aes = FALSE,
        size = 3.2,
        fontface = "bold"
    ) +
    geom_text(
        data = map_tags,
        aes(x = -Inf, y = Inf, label = panel_tag),
        inherit.aes = FALSE,
        hjust = -0.4,
        vjust = 1.4,
        fontface = "bold",
        size = 5
    ) +
    facet_wrap(~ kappa_lab, nrow = 1) +
    coord_cartesian(expand = FALSE, clip = "off") +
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
        x = expression("Accessibility filtering under conformist residents" ~ eta[C]),
        y = expression("Payoff vis. under payoff-biased residents" ~ chi[P]),
        fill = "Trajectory outcome"
    ) +
    theme_classic(base_size = 12) +
    theme(
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "right",
        plot.margin = margin(8, 8, 8, 8)
    )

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
