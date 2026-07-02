library(tidyverse)

params <- list(
  steps_warmup = 50000,
  steps = 100000,
  record_every = 50,

  n = 1000,               # number of agents
  K = 12,                 # number of traits
  rep_size_prop = 0.25,   # proportion of traits that can be learned (max repertoire size = rep_size_prop * K)

  alpha = 2.0,            # strength of conformity bias
  beta = 2.0,             # strength of payoff bias

  mu = 0.05,              # innovation rate
  rho = 0.167,            # reset rate 
  lambda = 0.0001         # probability that two adjacent payoffs are swapped after an agent's turn
)

normalise_or_uniform <- function(weights) {
  total <- sum(weights)

  if (!is.finite(total) || total <= 0) {
    return(rep(1 / length(weights), length(weights)))
  }

  weights / total
}

choose_trait <- function(traits, weights) {
  weights <- normalise_or_uniform(weights)
  sample(traits, size = 1, prob = weights)
}

turnover_payoffs_adjacent <- function(payoffs) {
  payoff_order <- order(payoffs)
  adjacent_rank <- sample(seq_len(length(payoffs) - 1), size = 1)

  trait_a <- payoff_order[adjacent_rank]
  trait_b <- payoff_order[adjacent_rank + 1]

  updated <- payoffs
  updated[c(trait_a, trait_b)] <- updated[c(trait_b, trait_a)]
  updated
}

# expected payoff of a naive learner with either strategy in one time step, given the current informational ecology
expected_payoff_by_strategy <- function(freqs, payoffs, alpha, beta) {
  C_weights <- normalise_or_uniform(freqs^alpha)
  P_weights <- normalise_or_uniform(freqs * payoffs^beta)

  G_C <- sum(C_weights * payoffs)
  G_P <- sum(P_weights * payoffs)

  tibble(
    G_C = G_C,
    G_P = G_P,
    S = G_C - G_P
  )
}

measure_population <- function(repertoires, payoffs, params) {
  freqs <- colMeans(repertoires)
  repertoire_sizes <- rowSums(repertoires)
  max_repertoire_size <- floor(params$rep_size_prop * params$K)

  gradient <- expected_payoff_by_strategy(
    freqs = freqs,
    payoffs = payoffs,
    alpha = params$alpha,
    beta = params$beta
  )

  known_traits <- sum(repertoires)
  mean_payoff <- if (known_traits == 0) {
    NA_real_
  } else {
    sum(t(t(repertoires) * payoffs)) / known_traits
  }

  positive_freqs <- freqs[freqs > 0]

  tibble(
    mean_repertoire_size = mean(repertoire_sizes),
    prop_empty = mean(repertoire_sizes == 0),
    prop_full = mean(repertoire_sizes == max_repertoire_size),
    mean_payoff_in_repertoires = mean_payoff,
    max_freq = max(freqs),
    entropy = -sum(positive_freqs * log(positive_freqs)),
    G_C = gradient$G_C,
    G_P = gradient$G_P,
    S = gradient$S
  )
}

run_model <- function(params, prop_conformists, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  repertoires <- matrix(0L, nrow = params$n, ncol = params$K)
  strategies <- sample(
    c("payoff", "conformity"),
    size = params$n,
    replace = TRUE,
    prob = c(1 - prop_conformists, prop_conformists)
  )

  payoffs <- seq(0, 2, length.out = params$K)
  max_repertoire_size <- floor(params$rep_size_prop * params$K)
  total_steps <- params$steps_warmup + params$steps

  records <- list()

  for (step in seq_len(total_steps)) {
    if (runif(1) < params$lambda) {
      payoffs <- turnover_payoffs_adjacent(payoffs)
    }

    freqs <- colMeans(repertoires)
    agent <- sample(seq_len(params$n), size = 1)
    agent_traits <- repertoires[agent, ]
    agent_size <- sum(agent_traits)

    if (agent_size < max_repertoire_size) {
      absent_traits <- which(agent_traits == 0)

      if (runif(1) < params$mu) {
        learned_trait <- sample(absent_traits, size = 1)
      } else if (strategies[agent] == "conformity") {
        learned_trait <- choose_trait(
          traits = absent_traits,
          weights = freqs[absent_traits]^params$alpha
        )
      } else {
        learned_trait <- choose_trait(
          traits = absent_traits,
          weights = freqs[absent_traits] * payoffs[absent_traits]^params$beta
        )
      }

      repertoires[agent, learned_trait] <- 1L
    }

    if (runif(1) < params$rho) {
      repertoires[agent, ] <- 0L
    }

    if (step > params$steps_warmup && step %% params$record_every == 0) {
      records[[length(records) + 1]] <- measure_population(
        repertoires = repertoires,
        payoffs = payoffs,
        params = params
      ) %>%
        mutate(
          step = step,
          prop_conformists = prop_conformists
        )
    }
  }

  bind_rows(records)
}

summarise_run <- function(records) {
  records %>%
    summarise(
      across(
        c(
          G_C,
          G_P,
          S,
          mean_repertoire_size,
          prop_empty,
          prop_full,
          mean_payoff_in_repertoires,
          max_freq,
          entropy
        ),
        ~ mean(.x, na.rm = TRUE)
      )
    )
}

grid <- crossing(
  prop_conformists = seq(0.001, 0.999, length.out = 21),
  rep = seq_len(10)
) %>%
  mutate(seed = 1000 + row_number())

replicate_results <- pmap_dfr(
  grid,
  function(prop_conformists, rep, seed) {
    run_model(
      params = params,
      prop_conformists = prop_conformists,
      seed = seed
    ) %>%
      summarise_run() %>%
      mutate(
        rep = rep,
        seed = seed,
        prop_conformists = prop_conformists
      )
  }
)

results <- replicate_results %>%
  group_by(prop_conformists) %>%
  summarise(
    across(
      c(
        G_C,
        G_P,
        S,
        mean_repertoire_size,
        prop_empty,
        prop_full,
        mean_payoff_in_repertoires,
        max_freq,
        entropy
      ),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        se = ~ sd(.x, na.rm = TRUE) / sqrt(sum(is.finite(.x)))
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  ) %>%
  mutate(
    steps_warmup = params$steps_warmup,
    steps = params$steps,
    n = params$n,
    K = params$K,
    rep_size_prop = params$rep_size_prop,
    alpha = params$alpha,
    beta = params$beta,
    mu = params$mu,
    rho = params$rho,
    lambda = params$lambda,
    record_every = params$record_every,
    .before = prop_conformists
  )

#write_csv(results, "results.csv")

ggplot(results, aes(x = prop_conformists, y = S_mean)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_line() +
  theme_classic() +
  labs(
    x = "Frequency of conformists",
    y = expression(G[C] - G[P])
  )
