# ============================================================
# Congestion-Discouraged Poisson (CDP) Distribution
# Complete simulation-verification script for a new distribution paper
# ============================================================

# ----------------------------
# 0. Package setup
# ----------------------------
required_packages <- c(
  "ggplot2", "dplyr", "tidyr", "readr", "purrr", "scales", "zip"
)

to_install <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(to_install) > 0) {
  install.packages(to_install, dependencies = TRUE)
}

invisible(lapply(required_packages, library, character.only = TRUE))

options(scipen = 999)
theme_set(theme_minimal(base_size = 13))

# ----------------------------
# 1. Reproducibility + folders
# ----------------------------
set.seed(12345)

make_output_dirs <- function(base_name = "CDP_simulation_outputs") {
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
  root <- file.path(getwd(), paste0(base_name, "_", ts))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  
  subdirs <- c("figures_png", "figures_pdf", "tables", "data", "logs")
  for (s in subdirs) dir.create(file.path(root, s), showWarnings = FALSE)
  
  list(
    root = root,
    figures_png = file.path(root, "figures_png"),
    figures_pdf = file.path(root, "figures_pdf"),
    tables = file.path(root, "tables"),
    data = file.path(root, "data"),
    logs = file.path(root, "logs")
  )
}

dirs <- make_output_dirs()

cat("\n============================================================\n")
cat("CDP simulation-verification run started.\n")
cat("Output folder:\n", dirs$root, "\n")
cat("============================================================\n\n")

# ----------------------------
# 2. Small utility helpers
# ----------------------------
round_df <- function(df, digits = 6) {
  out <- df
  num_cols <- sapply(out, is.numeric)
  out[num_cols] <- lapply(out[num_cols], round, digits = digits)
  out
}

write_table_csv <- function(df, filename, digits = 6, print_head = TRUE, n_print = 12) {
  path <- file.path(dirs$tables, paste0(filename, ".csv"))
  readr::write_csv(df, path)
  cat("\nSaved table:", path, "\n")
  if (print_head) {
    cat("\nPreview of", filename, ":\n")
    print(utils::head(round_df(df, digits), n_print))
  }
}

save_plot_both <- function(p, filename, width = 8, height = 5, dpi = 320) {
  png_path <- file.path(dirs$figures_png, paste0(filename, ".png"))
  pdf_path <- file.path(dirs$figures_pdf, paste0(filename, ".pdf"))
  ggsave(png_path, p, width = width, height = height, dpi = dpi)
  ggsave(pdf_path, p, width = width, height = height)
  cat("\nSaved plots:\n", png_path, "\n", pdf_path, "\n")
}

align_prob_vectors <- function(p, q) {
  kmax <- max(length(p), length(q))
  p2 <- c(p, rep(0, kmax - length(p)))
  q2 <- c(q, rep(0, kmax - length(q)))
  list(p = p2, q = q2)
}

tv_distance <- function(p, q) {
  aa <- align_prob_vectors(p, q)
  0.5 * sum(abs(aa$p - aa$q))
}

# ----------------------------
# 3. Core CDP distribution functions
# ----------------------------
# PMF:
#   P(X=k) proportional to [rho^k / k!] * exp{-theta * k(k-1)/2},  k=0,1,2,...

cdp_distribution <- function(rho, theta, tol = 1e-12, max_k = 10000) {
  stopifnot(rho > 0, theta >= 0)
  
  terms <- numeric(max_k + 1)
  terms[1] <- 1
  cum_sum <- 1
  last_k <- max_k
  
  for (k in 0:(max_k - 1)) {
    # recursion:
    # a_{k+1} = a_k * rho * exp(-theta * k) / (k+1)
    next_term <- terms[k + 1] * rho * exp(-theta * k) / (k + 1)
    terms[k + 2] <- next_term
    cum_sum <- cum_sum + next_term
    
    next_ratio <- rho * exp(-theta * (k + 1)) / (k + 2)
    
    # stop when geometric tail bound is tiny
    if (k > 20 && next_ratio < 1) {
      tail_bound <- next_term / max(1 - next_ratio, 1e-15)
      if (tail_bound < tol * cum_sum) {
        last_k <- k + 1
        break
      }
    }
  }
  
  if (last_k == max_k) {
    warning("max_k reached; increase max_k if you suspect truncation.")
  }
  
  terms <- terms[1:(last_k + 1)]
  k_vals <- 0:last_k
  Z <- sum(terms)
  pmf <- terms / Z
  cdf <- cumsum(pmf)
  
  data.frame(
    k = k_vals,
    unnorm = terms,
    pmf = pmf,
    cdf = pmin(cdf, 1),
    Z = Z
  )
}

cdp_pmf <- function(k, rho, theta, dist_obj = NULL) {
  if (is.null(dist_obj)) dist_obj <- cdp_distribution(rho, theta)
  out <- numeric(length(k))
  valid <- (k >= 0) & (k == floor(k)) & (k <= max(dist_obj$k))
  idx <- match(k[valid], dist_obj$k)
  out[valid] <- dist_obj$pmf[idx]
  out
}

cdp_cdf <- function(k, rho, theta, dist_obj = NULL) {
  if (is.null(dist_obj)) dist_obj <- cdp_distribution(rho, theta)
  out <- numeric(length(k))
  for (i in seq_along(k)) {
    if (k[i] < 0) {
      out[i] <- 0
    } else if (k[i] >= max(dist_obj$k)) {
      out[i] <- 1
    } else {
      out[i] <- dist_obj$cdf[match(floor(k[i]), dist_obj$k)]
    }
  }
  out
}

qcdp <- function(p, rho, theta, dist_obj = NULL) {
  if (is.null(dist_obj)) dist_obj <- cdp_distribution(rho, theta)
  idx <- pmin(findInterval(p, dist_obj$cdf) + 1, length(dist_obj$k))
  dist_obj$k[idx]
}

rcdp <- function(n, rho, theta, dist_obj = NULL) {
  if (is.null(dist_obj)) dist_obj <- cdp_distribution(rho, theta)
  u <- runif(n)
  idx <- pmin(findInterval(u, dist_obj$cdf) + 1, length(dist_obj$k))
  dist_obj$k[idx]
}

cdp_mode_values <- function(rho, theta, dist_obj = NULL) {
  if (is.null(dist_obj)) dist_obj <- cdp_distribution(rho, theta)
  mx <- max(dist_obj$pmf)
  dist_obj$k[abs(dist_obj$pmf - mx) < 1e-14]
}

cdp_stats <- function(rho, theta) {
  dist_obj <- cdp_distribution(rho, theta)
  k <- dist_obj$k
  p <- dist_obj$pmf
  Z <- dist_obj$Z[1]
  
  mean_direct <- sum(k * p)
  fact2_direct <- sum(k * (k - 1) * p)
  var_direct <- sum((k - mean_direct)^2 * p)
  
  Z1 <- cdp_distribution(rho * exp(-theta), theta)$Z[1]
  Z2 <- cdp_distribution(rho * exp(-2 * theta), theta)$Z[1]
  
  mean_formula <- rho * Z1 / Z
  fact2_formula <- rho^2 * exp(-theta) * Z2 / Z
  var_formula <- fact2_formula + mean_formula - mean_formula^2
  
  modes <- cdp_mode_values(rho, theta, dist_obj)
  
  data.frame(
    rho = rho,
    theta = theta,
    Z = Z,
    support_truncated_at = max(k),
    pmf_sum = sum(p),
    mean_direct = mean_direct,
    mean_formula = mean_formula,
    mean_abs_diff = abs(mean_direct - mean_formula),
    fact2_direct = fact2_direct,
    fact2_formula = fact2_formula,
    fact2_abs_diff = abs(fact2_direct - fact2_formula),
    var_direct = var_direct,
    var_formula = var_formula,
    var_abs_diff = abs(var_direct - var_formula),
    idle_prob = p[1],
    dispersion_index = var_direct / mean_direct,
    underdispersed = var_direct <= mean_direct + 1e-12,
    mode_first = modes[1],
    all_modes = paste(modes, collapse = ", ")
  )
}

cdp_loglik <- function(x, rho, theta) {
  stopifnot(all(x >= 0), all(x == floor(x)))
  dist_obj <- cdp_distribution(rho, theta)
  Z <- dist_obj$Z[1]
  sum(x) * log(rho) -
    theta * sum(x * (x - 1) / 2) -
    length(x) * log(Z) -
    sum(lgamma(x + 1))
}

fit_cdp_mle <- function(x, start = NULL) {
  x <- as.integer(x)
  m <- mean(x)
  v <- stats::var(x)
  
  if (is.null(start)) {
    rho0 <- max(m, 0.2)
    theta0 <- max(0.05, min(1.5, ifelse(m > 0, (m - min(v, m)) / max(m^2, 0.2), 0.1)))
    start_mat <- rbind(
      c(log(rho0), log(theta0)),
      c(log(max(0.3, m + 0.5)), log(0.15)),
      c(log(max(0.3, m)), log(0.5))
    )
  } else {
    start_mat <- matrix(start, ncol = 2)
  }
  
  negll <- function(par) {
    rho <- exp(par[1])
    theta <- exp(par[2])
    val <- -cdp_loglik(x, rho, theta)
    if (!is.finite(val)) val <- 1e20
    val
  }
  
  fits <- vector("list", nrow(start_mat))
  
  for (i in seq_len(nrow(start_mat))) {
    fit_i <- try(
      optim(
        par = start_mat[i, ],
        fn = negll,
        method = "BFGS",
        hessian = TRUE,
        control = list(maxit = 500, reltol = 1e-10)
      ),
      silent = TRUE
    )
    fits[[i]] <- fit_i
  }
  
  ok <- sapply(fits, function(z) !inherits(z, "try-error"))
  if (!any(ok)) {
    return(data.frame(
      rho_hat = NA_real_, theta_hat = NA_real_, logLik = NA_real_,
      convergence = 999, stringsAsFactors = FALSE
    ))
  }
  
  vals <- sapply(fits[ok], function(z) z$value)
  best <- fits[ok][[which.min(vals)]]
  
  data.frame(
    rho_hat = exp(best$par[1]),
    theta_hat = exp(best$par[2]),
    logLik = -best$value,
    convergence = best$convergence,
    stringsAsFactors = FALSE
  )
}

# ----------------------------
# 4. Queueing / OR stationary verification via CTMC
# ----------------------------
# Birth rate at state k: lambda_k = rho * exp(-theta * k)
# Death rate at state k: mu_k = k
# This has the CDP stationary law.

simulate_cdp_ctmc_stationary <- function(rho, theta, t_max = 5000, burn_in = 500, x0 = 0) {
  stopifnot(t_max > burn_in, rho > 0, theta >= 0)
  
  t <- 0
  x <- x0
  state_times <- numeric(100)
  
  add_time <- function(state_times, x, dt) {
    idx <- x + 1
    if (idx > length(state_times)) {
      length(state_times) <- max(idx, length(state_times) * 2)
      state_times[is.na(state_times)] <- 0
    }
    state_times[idx] <- state_times[idx] + dt
    state_times
  }
  
  while (t < t_max) {
    birth_rate <- rho * exp(-theta * x)
    death_rate <- x
    total_rate <- birth_rate + death_rate
    
    if (total_rate <= 0) break
    
    dt <- rexp(1, rate = total_rate)
    t_next <- t + dt
    
    # accumulate occupation time only after burn-in
    start_obs <- max(t, burn_in)
    end_obs <- min(t_next, t_max)
    if (end_obs > start_obs) {
      state_times <- add_time(state_times, x, end_obs - start_obs)
    }
    
    if (t_next >= t_max) break
    
    if (runif(1) < birth_rate / total_rate) {
      x <- x + 1
    } else {
      x <- max(0, x - 1)
    }
    
    t <- t_next
  }
  
  obs_time <- sum(state_times)
  k_vals <- 0:(length(state_times) - 1)
  emp_pmf <- state_times / obs_time
  
  out <- data.frame(
    k = k_vals,
    stationary_time = state_times,
    emp_pmf = emp_pmf
  ) %>%
    dplyr::filter(stationary_time > 0)
  
  out
}

# ----------------------------
# 5. Main parameter set for demonstration
# ----------------------------
rho_true <- 6.0
theta_true <- 0.35

dist_true <- cdp_distribution(rho_true, theta_true)
stats_true <- cdp_stats(rho_true, theta_true)

cat("True parameter set used for main study:\n")
print(stats_true)

write_table_csv(stats_true, "table_01_theoretical_checks")

# Save exact distribution object
readr::write_csv(dist_true, file.path(dirs$data, "cdp_exact_distribution_main_case.csv"))

# ----------------------------
# 6. Theorem / identity checks
# ----------------------------
ratio_check <- dist_true %>%
  mutate(
    ratio_from_pmf = dplyr::lead(pmf) / pmf,
    ratio_formula = rho_true * exp(-theta_true * k) / (k + 1)
  ) %>%
  slice(1:min(15, n())) %>%
  mutate(abs_diff = abs(ratio_from_pmf - ratio_formula))

write_table_csv(ratio_check, "table_02_recursion_ratio_check")

# ----------------------------
# 7. One large sample: empirical vs exact pmf
# ----------------------------
n_big <- 6000
x_big <- rcdp(n_big, rho_true, theta_true, dist_true)

sample_tab_big <- data.frame(k = 0:max(c(max(x_big), 15))) %>%
  left_join(
    as.data.frame(table(x_big)) %>%
      mutate(k = as.integer(as.character(x_big)),
             emp_count = Freq) %>%
      select(k, emp_count),
    by = "k"
  ) %>%
  mutate(emp_count = ifelse(is.na(emp_count), 0, emp_count),
         emp_pmf = emp_count / sum(emp_count),
         theo_pmf = cdp_pmf(k, rho_true, theta_true, dist_true),
         abs_diff = abs(emp_pmf - theo_pmf))

write_table_csv(sample_tab_big, "table_03_empirical_vs_theory_pmf_large_sample", n_print = 20)

p_pmf_overlay <- ggplot(sample_tab_big, aes(x = k)) +
  geom_col(aes(y = emp_pmf, fill = "Empirical PMF"), alpha = 0.70, width = 0.75) +
  geom_line(aes(y = theo_pmf, color = "Theoretical PMF"), linewidth = 1.2) +
  geom_point(aes(y = theo_pmf, color = "Theoretical PMF"), size = 2.2) +
  scale_fill_manual(values = c("Empirical PMF" = "#56B4E9")) +
  scale_color_manual(values = c("Theoretical PMF" = "#D55E00")) +
  labs(
    title = "CDP: Empirical vs Theoretical PMF",
    subtitle = paste0("rho = ", rho_true, ", theta = ", theta_true, ", n = ", n_big),
    x = "k",
    y = "Probability",
    fill = NULL,
    color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_pmf_overlay, "plot_01_empirical_vs_theoretical_pmf")

# Empirical CDF vs exact CDF
cdf_df <- data.frame(
  k = dist_true$k,
  theo_cdf = dist_true$cdf
)

ecdf_vals <- sapply(cdf_df$k, function(kk) mean(x_big <= kk))
cdf_df$emp_cdf <- ecdf_vals
cdf_df$abs_diff <- abs(cdf_df$emp_cdf - cdf_df$theo_cdf)

write_table_csv(cdf_df, "table_04_empirical_vs_theory_cdf", n_print = 20)

p_cdf_overlay <- ggplot(cdf_df, aes(x = k)) +
  geom_step(aes(y = theo_cdf, color = "Theoretical CDF"), linewidth = 1.2) +
  geom_point(aes(y = emp_cdf, color = "Empirical CDF"), size = 1.8, alpha = 0.8) +
  scale_color_manual(values = c("Theoretical CDF" = "#009E73", "Empirical CDF" = "#CC79A7")) +
  labs(
    title = "CDP: Empirical vs Theoretical CDF",
    subtitle = paste0("rho = ", rho_true, ", theta = ", theta_true, ", n = ", n_big),
    x = "k",
    y = "Cumulative probability",
    color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_cdf_overlay, "plot_02_empirical_vs_theoretical_cdf")

# ----------------------------
# 8. Monte Carlo verification of moments
# ----------------------------
# Increase B_moment for final paper if desired.
B_moment <- 400
n_moment <- 300

cat("\nRunning Monte Carlo moment verification ...\n")

mc_moment <- purrr::map_dfr(seq_len(B_moment), function(b) {
  x <- rcdp(n_moment, rho_true, theta_true, dist_true)
  data.frame(
    rep = b,
    sample_mean = mean(x),
    sample_var = var(x),
    p0 = mean(x == 0),
    sample_dispersion = var(x) / mean(x)
  )
})

readr::write_csv(mc_moment, file.path(dirs$data, "mc_moment_raw.csv"))

mc_summary <- data.frame(
  quantity = c("Mean", "Variance", "P(X=0)", "Dispersion index"),
  theoretical = c(
    stats_true$mean_formula,
    stats_true$var_formula,
    stats_true$idle_prob,
    stats_true$dispersion_index
  ),
  monte_carlo_average = c(
    mean(mc_moment$sample_mean),
    mean(mc_moment$sample_var),
    mean(mc_moment$p0),
    mean(mc_moment$sample_dispersion)
  ),
  monte_carlo_sd = c(
    sd(mc_moment$sample_mean),
    sd(mc_moment$sample_var),
    sd(mc_moment$p0),
    sd(mc_moment$sample_dispersion)
  )
) %>%
  mutate(bias = monte_carlo_average - theoretical)

write_table_csv(mc_summary, "table_05_monte_carlo_moment_verification", n_print = 10)

mc_long <- mc_moment %>%
  select(sample_mean, sample_var, p0, sample_dispersion) %>%
  tidyr::pivot_longer(
    cols = everything(),
    names_to = "statistic",
    values_to = "value"
  ) %>%
  mutate(
    statistic = factor(
      statistic,
      levels = c("sample_mean", "sample_var", "p0", "sample_dispersion"),
      labels = c("Sample mean", "Sample variance", "Sample P(X=0)", "Sample dispersion index")
    )
  )

truth_lines <- data.frame(
  statistic = factor(
    c("Sample mean", "Sample variance", "Sample P(X=0)", "Sample dispersion index"),
    levels = levels(mc_long$statistic)
  ),
  truth = c(
    stats_true$mean_formula,
    stats_true$var_formula,
    stats_true$idle_prob,
    stats_true$dispersion_index
  )
)

p_mc_hist <- ggplot(mc_long, aes(x = value, fill = statistic)) +
  geom_histogram(bins = 32, alpha = 0.75, color = "white") +
  geom_vline(data = truth_lines, aes(xintercept = truth), linewidth = 1.1, linetype = "dashed", color = "black") +
  facet_wrap(~ statistic, scales = "free", ncol = 2) +
  scale_fill_manual(values = c("#E69F00", "#56B4E9", "#009E73", "#CC79A7")) +
  labs(
    title = "Monte Carlo verification of key CDP moments",
    subtitle = paste0("B = ", B_moment, " replications, n = ", n_moment, " per replication"),
    x = "Monte Carlo estimate",
    y = "Frequency",
    fill = NULL
  ) +
  theme(legend.position = "none")

save_plot_both(p_mc_hist, "plot_03_monte_carlo_moment_histograms", width = 10, height = 7)

# ----------------------------
# 9. Underdispersion verification on a parameter grid
# ----------------------------
rho_grid <- seq(1, 10, by = 1)
theta_grid <- c(0, 0.05, 0.10, 0.20, 0.35, 0.50, 0.80, 1.20)

cat("\nComputing parameter-grid properties ...\n")

grid_results <- expand.grid(rho = rho_grid, theta = theta_grid) %>%
  arrange(rho, theta) %>%
  mutate(
    mean = NA_real_,
    variance = NA_real_,
    dispersion_index = NA_real_,
    idle_prob = NA_real_,
    underdispersed = NA
  )

for (i in seq_len(nrow(grid_results))) {
  ss <- cdp_stats(grid_results$rho[i], grid_results$theta[i])
  grid_results$mean[i] <- ss$mean_formula
  grid_results$variance[i] <- ss$var_formula
  grid_results$dispersion_index[i] <- ss$dispersion_index
  grid_results$idle_prob[i] <- ss$idle_prob
  grid_results$underdispersed[i] <- ss$underdispersed
}

write_table_csv(grid_results, "table_06_parameter_grid_underdispersion", n_print = 20)

p_heat_disp <- ggplot(grid_results, aes(x = factor(rho), y = factor(theta), fill = dispersion_index)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", dispersion_index)), size = 3.2) +
  scale_fill_gradientn(
    colors = c("#3B4CC0", "#78B7C5", "#FDE725"),
    limits = c(min(grid_results$dispersion_index), 1)
  ) +
  labs(
    title = "CDP dispersion index over parameter grid",
    subtitle = "Values <= 1 verify underdispersion relative to Poisson",
    x = expression(rho),
    y = expression(theta),
    fill = "Var/Mean"
  )

save_plot_both(p_heat_disp, "plot_04_dispersion_heatmap", width = 10, height = 6)

# ----------------------------
# 10. Limiting regime verification
# ----------------------------
rho_lim <- 4
theta_small <- 0.02
theta_large <- 4.0

dist_small <- cdp_distribution(rho_lim, theta_small)
dist_large <- cdp_distribution(rho_lim, theta_large)

k_small <- 0:max(dist_small$k)
pois_pmf <- dpois(k_small, lambda = rho_lim)

tv_small <- tv_distance(dist_small$pmf, pois_pmf)

limit_small_df <- data.frame(
  k = k_small,
  cdp_pmf = dist_small$pmf,
  poisson_pmf = pois_pmf
)

p_limit_small <- ggplot(limit_small_df, aes(x = k)) +
  geom_col(aes(y = cdp_pmf, fill = "CDP"), alpha = 0.70, width = 0.75) +
  geom_line(aes(y = poisson_pmf, color = "Poisson"), linewidth = 1.2) +
  geom_point(aes(y = poisson_pmf, color = "Poisson"), size = 2) +
  scale_fill_manual(values = c("CDP" = "#56B4E9")) +
  scale_color_manual(values = c("Poisson" = "#D55E00")) +
  labs(
    title = "Limit check: CDP approaches Poisson as theta -> 0",
    subtitle = paste0("rho = ", rho_lim, ", theta = ", theta_small,
                      ", TV distance = ", round(tv_small, 6)),
    x = "k", y = "Probability", fill = NULL, color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_limit_small, "plot_05_limit_to_poisson")

bern_p1 <- rho_lim / (1 + rho_lim)
bern_pmf <- c(1 - bern_p1, bern_p1, rep(0, max(dist_large$k) - 1))
tv_large <- tv_distance(dist_large$pmf, bern_pmf)

limit_large_df <- data.frame(
  k = 0:max(dist_large$k),
  cdp_pmf = dist_large$pmf,
  bernoulli_limit = bern_pmf
)

p_limit_large <- ggplot(limit_large_df, aes(x = k)) +
  geom_col(aes(y = cdp_pmf, fill = "CDP"), alpha = 0.70, width = 0.75) +
  geom_line(aes(y = bernoulli_limit, color = "Bernoulli limit"), linewidth = 1.2) +
  geom_point(aes(y = bernoulli_limit, color = "Bernoulli limit"), size = 2.2) +
  scale_fill_manual(values = c("CDP" = "#009E73")) +
  scale_color_manual(values = c("Bernoulli limit" = "#CC79A7")) +
  labs(
    title = "Limit check: CDP approaches Bernoulli as theta becomes large",
    subtitle = paste0("rho = ", rho_lim, ", theta = ", theta_large,
                      ", TV distance = ", round(tv_large, 6)),
    x = "k", y = "Probability", fill = NULL, color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_limit_large, "plot_06_limit_to_bernoulli")

limit_table <- data.frame(
  regime = c("theta very small", "theta very large"),
  rho = c(rho_lim, rho_lim),
  theta = c(theta_small, theta_large),
  reference_distribution = c("Poisson(rho)", "Bernoulli(rho/(1+rho))"),
  tv_distance = c(tv_small, tv_large)
)

write_table_csv(limit_table, "table_07_limit_regime_verification")

# ----------------------------
# 11. CTMC stationary-law verification
# ----------------------------
cat("\nRunning CTMC stationary verification ...\n")

ctmc_emp <- simulate_cdp_ctmc_stationary(
  rho = rho_true,
  theta = theta_true,
  t_max = 6000,
  burn_in = 800,
  x0 = 0
)

ctmc_compare <- full_join(
  dist_true %>% select(k, theo_pmf = pmf),
  ctmc_emp %>% select(k, emp_pmf),
  by = "k"
) %>%
  mutate(
    theo_pmf = ifelse(is.na(theo_pmf), 0, theo_pmf),
    emp_pmf = ifelse(is.na(emp_pmf), 0, emp_pmf),
    abs_diff = abs(emp_pmf - theo_pmf)
  )

write_table_csv(ctmc_compare, "table_08_ctmc_stationary_vs_exact", n_print = 20)

p_ctmc <- ggplot(ctmc_compare, aes(x = k)) +
  geom_col(aes(y = emp_pmf, fill = "CTMC stationary empirical"), alpha = 0.70, width = 0.75) +
  geom_line(aes(y = theo_pmf, color = "Exact CDP stationary law"), linewidth = 1.2) +
  geom_point(aes(y = theo_pmf, color = "Exact CDP stationary law"), size = 2) +
  scale_fill_manual(values = c("CTMC stationary empirical" = "#F0E442")) +
  scale_color_manual(values = c("Exact CDP stationary law" = "#0072B2")) +
  labs(
    title = "CTMC stationary verification of the CDP law",
    subtitle = paste0("Birth rate = rho * exp(-theta * k), death rate = k;  rho = ",
                      rho_true, ", theta = ", theta_true),
    x = "State k",
    y = "Stationary probability",
    fill = NULL, color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_ctmc, "plot_07_ctmc_stationary_verification")

# ----------------------------
# 12. MLE recovery study
# ----------------------------
# Increase B_mle for final paper if needed.
cat("\nRunning MLE recovery study ...\n")

sample_sizes <- c(100, 300, 500, 1000)
B_mle <- 40

mle_raw <- purrr::map_dfr(sample_sizes, function(n_now) {
  purrr::map_dfr(seq_len(B_mle), function(b) {
    x <- rcdp(n_now, rho_true, theta_true, dist_true)
    fit <- fit_cdp_mle(x)
    data.frame(
      n = n_now,
      rep = b,
      rho_true = rho_true,
      theta_true = theta_true,
      rho_hat = fit$rho_hat,
      theta_hat = fit$theta_hat,
      logLik = fit$logLik,
      convergence = fit$convergence
    )
  })
})

readr::write_csv(mle_raw, file.path(dirs$data, "mle_recovery_raw.csv"))

mle_summary <- mle_raw %>%
  group_by(n) %>%
  summarise(
    mean_rho_hat = mean(rho_hat, na.rm = TRUE),
    sd_rho_hat = sd(rho_hat, na.rm = TRUE),
    bias_rho_hat = mean(rho_hat - rho_true, na.rm = TRUE),
    rmse_rho_hat = sqrt(mean((rho_hat - rho_true)^2, na.rm = TRUE)),
    mean_theta_hat = mean(theta_hat, na.rm = TRUE),
    sd_theta_hat = sd(theta_hat, na.rm = TRUE),
    bias_theta_hat = mean(theta_hat - theta_true, na.rm = TRUE),
    rmse_theta_hat = sqrt(mean((theta_hat - theta_true)^2, na.rm = TRUE)),
    convergence_failures = sum(convergence != 0, na.rm = TRUE),
    .groups = "drop"
  )

write_table_csv(mle_summary, "table_09_mle_recovery_summary", n_print = 20)

mle_long <- mle_raw %>%
  select(n, rho_hat, theta_hat) %>%
  pivot_longer(cols = c(rho_hat, theta_hat), names_to = "parameter", values_to = "estimate") %>%
  mutate(
    parameter = factor(parameter, levels = c("rho_hat", "theta_hat"),
                       labels = c(expression(hat(rho)), expression(hat(theta))))
  )

truth_df <- data.frame(
  parameter = factor(c(expression(hat(rho)), expression(hat(theta))),
                     levels = c(expression(hat(rho)), expression(hat(theta)))),
  truth = c(rho_true, theta_true)
)

# Safer way for labels in ggplot
mle_long$parameter_lab <- ifelse(mle_long$parameter == expression(hat(rho)), "rho_hat", "theta_hat")
truth_plot_df <- data.frame(
  parameter_lab = c("rho_hat", "theta_hat"),
  truth = c(rho_true, theta_true)
)

p_mle_rho <- ggplot(subset(mle_raw, !is.na(rho_hat)), aes(x = factor(n), y = rho_hat, fill = factor(n))) +
  geom_boxplot(alpha = 0.75, outlier.alpha = 0.5) +
  geom_hline(yintercept = rho_true, linetype = "dashed", linewidth = 1.1, color = "black") +
  scale_fill_manual(values = c("#56B4E9", "#009E73", "#E69F00", "#CC79A7")) +
  labs(
    title = "MLE recovery for rho",
    subtitle = paste0("True rho = ", rho_true),
    x = "Sample size",
    y = expression(hat(rho)),
    fill = "n"
  ) +
  theme(legend.position = "none")

save_plot_both(p_mle_rho, "plot_08_mle_recovery_rho")

p_mle_theta <- ggplot(subset(mle_raw, !is.na(theta_hat)), aes(x = factor(n), y = theta_hat, fill = factor(n))) +
  geom_boxplot(alpha = 0.75, outlier.alpha = 0.5) +
  geom_hline(yintercept = theta_true, linetype = "dashed", linewidth = 1.1, color = "black") +
  scale_fill_manual(values = c("#56B4E9", "#009E73", "#E69F00", "#CC79A7")) +
  labs(
    title = "MLE recovery for theta",
    subtitle = paste0("True theta = ", theta_true),
    x = "Sample size",
    y = expression(hat(theta)),
    fill = "n"
  ) +
  theme(legend.position = "none")

save_plot_both(p_mle_theta, "plot_09_mle_recovery_theta")

# ----------------------------
# 13. One compact summary table for the paper
# ----------------------------
paper_summary <- data.frame(
  Verification = c(
    "PMF normalization",
    "Mean formula vs direct sum",
    "Second factorial moment formula vs direct sum",
    "Underdispersion",
    "Poisson limit check",
    "Bernoulli limit check",
    "CTMC stationary verification",
    "MLE recovery study"
  ),
  Result = c(
    paste0("Sum of PMF = ", round(stats_true$pmf_sum, 12)),
    paste0("Abs diff = ", format(stats_true$mean_abs_diff, scientific = TRUE)),
    paste0("Abs diff = ", format(stats_true$fact2_abs_diff, scientific = TRUE)),
    paste0("Var/Mean = ", round(stats_true$dispersion_index, 6), " <= 1"),
    paste0("TV distance = ", round(tv_small, 6)),
    paste0("TV distance = ", round(tv_large, 6)),
    paste0("Mean abs diff (CTMC vs exact) = ", round(mean(ctmc_compare$abs_diff), 6)),
    paste0("See table_09 and plots 08-09")
  )
)

write_table_csv(paper_summary, "table_10_paper_summary", n_print = 20)

# ----------------------------
# 14. Save session info and log
# ----------------------------
sink(file.path(dirs$logs, "sessionInfo.txt"))
print(sessionInfo())
sink()

sink(file.path(dirs$logs, "run_summary.txt"))
cat("CDP simulation-verification completed.\n")
cat("Output root:", dirs$root, "\n\n")
cat("Main parameter set:\n")
print(stats_true)
cat("\nMonte Carlo summary:\n")
print(round_df(mc_summary, 6))
cat("\nMLE summary:\n")
print(round_df(mle_summary, 6))
cat("\nPaper summary:\n")
print(paper_summary)
sink()

# ----------------------------
# 15. Zip the full output folder
# ----------------------------
zip_file <- file.path(dirname(dirs$root), paste0(basename(dirs$root), ".zip"))

old_wd <- getwd()
setwd(dirs$root)
zip::zipr(
  zipfile = zip_file,
  files = list.files(".", recursive = TRUE, full.names = FALSE)
)
setwd(old_wd)

cat("\n============================================================\n")
cat("ALL DONE.\n")
cat("Output folder:\n", dirs$root, "\n")
cat("Zip file:\n", zip_file, "\n")
cat("============================================================\n\n")

# ----------------------------
# 16. Final console prints
# ----------------------------
cat("Key theoretical check table:\n")
print(round_df(stats_true, 6))

cat("\nKey Monte Carlo summary table:\n")
print(round_df(mc_summary, 6))

cat("\nKey MLE recovery summary table:\n")
print(round_df(mle_summary, 6))

cat("\nCompact paper summary:\n")
print(paper_summary)