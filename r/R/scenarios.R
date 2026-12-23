SIMULATED_SCENARIOS <- c(
  "Normal", "Lognormal", "Gamma(2)", "Chi2(1)", "t(3)",
  "N + 5% outliers", "Bimodal"
)

SYNTHETIC_SCENARIOS <- c(
  "ZeroInflatedGamma", "HeavyTies", "ExtremeScale1e6", "ConstantDegenerate"
)

ALL_SCENARIOS <- c(SIMULATED_SCENARIOS, SYNTHETIC_SCENARIOS)

generate_scenario <- function(name, n) {
  switch(
    name,
    "Normal" = stats::rnorm(n),
    "Lognormal" = stats::rlnorm(n, 0, 1),
    "Gamma(2)" = stats::rgamma(n, shape = 2, scale = 1),
    "Chi2(1)" = stats::rchisq(n, df = 1),
    "t(3)" = stats::rt(n, df = 3),
    "N + 5% outliers" = {
      o <- stats::runif(n) < 0.05
      ifelse(o, stats::rnorm(n, 8, 1), stats::rnorm(n, 0, 1))
    },
    "Bimodal" = {
      m <- stats::runif(n) < 0.5
      ifelse(m, stats::rnorm(n, -2, 1), stats::rnorm(n, 2, 1))
    },
    "ZeroInflatedGamma" = {
      z <- stats::runif(n) < 0.35
      ifelse(z, 0, stats::rgamma(n, shape = 1.5, scale = 2))
    },
    "HeavyTies" = {
      pool <- c(-5, -1, 0, 2, 9)
      sample(pool, size = n, replace = TRUE, prob = c(0.10, 0.20, 0.45, 0.15, 0.10))
    },
    "ExtremeScale1e6" = stats::rnorm(n, mean = 1e6, sd = 1e4),
    "ConstantDegenerate" = rep(42.0, n),
    stop(paste("Unknown scenario:", name))
  )
}
