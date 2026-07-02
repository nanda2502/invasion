library(furrr)
library(progressr)
library(tidyverse)

plan(multisession, workers = 15)

handlers(global = TRUE)
handlers(handler_progress(
  format = "[:bar] :percent | Elapsed: :elapsed | ETA: :eta",
  width = 60
))

fmt_arg <- function(x) format(x, scientific = FALSE, trim = TRUE)

params <- list(
  steps_warmup = 50000,
  steps = 100000,

  n = 1000,
  K = 16,
  rep_size_prop = 0.25,


  alpha = 2.0,
  beta = 2.0,

  mu = 0.05,      
  rho = 0.125,      
  lambda = 0.0  
)

cmd <- paste(
    ".venv/Scripts/python.exe",
    "model.py",
        "--steps-warmup", fmt_arg(params$steps_warmup),
        "--steps", fmt_arg(params$steps),
        "--n", fmt_arg(params$n),
        "--k", fmt_arg(params$K),
        "--rep-size-prop", fmt_arg(params$rep_size_prop),
        "--alpha", fmt_arg(params$alpha),
        "--beta", fmt_arg(params$beta),
        "--mu", fmt_arg(params$mu),
        "--rho", fmt_arg(params$rho),
        "--lambda", fmt_arg(params$lambda)
)

system(cmd)

results <- read.csv("results.csv")

results
 
ggplot(
    results,
    aes(
        x = prop_conformists,
        y = S_mean
    )
) +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_line() +
    theme_classic() +
    labs(
        x = "Frequency of conformists",
        y = expression(G[C] - G[P])
    )


ggplot(
    results,
    aes(
        x = prop_conformists,
        y = mean_repertoire_size_mean
    )
) +
    geom_line() +
    facet_grid(rho ~ mu, labeller = label_both) +
    theme_classic() +
    labs(
        x = "Frequency of conformists",
        y = "Mean repertoire size"
    )
