# ============================================================
# Real-data comparison for the Congestion-Discouraged Poisson (CDP)
# Dataset: WomenQueue from vcd (London Underground Queues)
# Models compared: CDP, Poisson, CMP
# Everything auto-saved to a timestamped folder and zipped
# ============================================================

# ----------------------------
# 0. Package setup
# ----------------------------
required_packages <- c(
  "ggplot2", "dplyr", "tidyr", "readr", "purrr", "scales", "zip", "vcd"
)

install_if_needed <- function(pkgs) {
  repos <- "https://cloud.r-project.org"
  to_install <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]
  if (length(to_install) > 0) {
    install.packages(to_install, dependencies = TRUE, repos = repos)
  }
}

install_if_needed(required_packages)
invisible(lapply(required_packages, library, character.only = TRUE))

options(scipen = 999)
theme_set(theme_minimal(base_size = 13))

# ----------------------------
# 1. Reproducibility + folders
# ----------------------------
set.seed(12345)

make_output_dirs <- function(base_name = "CDP_realdata_WomenQueue") {
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
  root <- file.path(getwd(), paste0(base_name, "_", ts))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  
  subdirs <- c("figures_png", "figures_pdf", "tables", "data", "logs")
  for (s in subdirs) dir.create(file.path(root, s), recursive = TRUE, showWarnings = FALSE)
  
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
cat("CDP real-data comparison started.\n")
cat("Output folder:\n", dirs$root, "\n")
cat("============================================================\n\n")

# ----------------------------
# 2. Helper utilities
# ----------------------------
round_df <- function(df, digits = 6) {
  out <- df
  num_cols <- sapply(out, is.numeric)
  out[num_cols] <- lapply(out[num_cols], round, digits = digits)
  out
}

write_table_csv <- function(df, filename, digits = 6, print_head = TRUE, n_print = 20) {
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

# ----------------------------
# 3. Load the real dataset
# ----------------------------
# Load the classic WomenQueue dataset. 
# It represents the number of women in queues of length 10.
data("WomenQueue", package = "vcd")

# Convert frequency table to raw data frame format
y_vals <- as.integer(names(WomenQueue))
counts <- as.vector(WomenQueue)
raw_data <- data.frame(NUM_WOMEN = rep(y_vals, counts))

# Shuffle for realistic raw data appearance
set.seed(42)
raw_data <- raw_data[sample(nrow(raw_data)), , drop = FALSE]
rownames(raw_data) <- NULL

y <- as.integer(raw_data$NUM_WOMEN)
n <- length(y)

cat("Dataset loaded successfully.\n")
cat("n =", n, "\n")
cat("Response variable = NUM_WOMEN (London Underground Queues)\n\n")

readr::write_csv(raw_data, file.path(dirs$data, "women_queue_raw_data.csv"))

# ----------------------------
# 4. Empirical data summary
# ----------------------------
emp_summary <- data.frame(
  n = n,
  min = min(y),
  max = max(y),
  mean = mean(y),
  variance = var(y),
  sd = sd(y),
  dispersion_index = var(y) / mean(y),
  underdispersed = var(y) < mean(y)
)

write_table_csv(emp_summary, "table_01_empirical_data_summary", n_print = 10)

freq_table <- data.frame(
  k = 0:max(y),
  count = as.integer(table(factor(y, levels = 0:max(y)))),
  emp_pmf = as.integer(table(factor(y, levels = 0:max(y)))) / n,
  emp_cdf = cumsum(as.integer(table(factor(y, levels = 0:max(y)))) / n)
)

write_table_csv(freq_table, "table_02_empirical_frequency_table", n_print = 20)

# ----------------------------
# 5. CDP distribution functions
# ----------------------------
# PMF proportional to:
#   rho^k / k! * exp[-theta * k(k-1)/2], k = 0,1,2,...

cdp_distribution <- function(rho, theta, tol = 1e-13, max_k = 10000) {
  stopifnot(rho > 0, theta >= 0)
  
  terms <- numeric(max_k + 1)
  terms[1] <- 1
  cum_sum <- 1
  last_k <- max_k
  
  for (k in 0:(max_k - 1)) {
    ratio <- rho * exp(-theta * k) / (k + 1)
    next_term <- terms[k + 1] * ratio
    terms[k + 2] <- next_term
    cum_sum <- cum_sum + next_term
    
    next_ratio <- rho * exp(-theta * (k + 1)) / (k + 2)
    
    if (k > 20 && next_ratio < 1) {
      tail_bound <- next_term / max(1 - next_ratio, 1e-15)
      if (tail_bound < tol * cum_sum) {
        last_k <- k + 1
        break
      }
    }
  }
  
  if (last_k == max_k) {
    warning("cdp_distribution: max_k reached; consider increasing max_k.")
  }
  
  terms <- terms[1:(last_k + 1)]
  k_vals <- 0:last_k
  Z <- sum(terms)
  pmf <- terms / Z
  
  data.frame(
    k = k_vals,
    unnorm = terms,
    pmf = pmf,
    cdf = cumsum(pmf),
    Z = Z
  )
}

cdp_loglik <- function(x, rho, theta) {
  dist_obj <- cdp_distribution(rho, theta)
  Z <- dist_obj$Z[1]
  sum(x) * log(rho) -
    theta * sum(x * (x - 1) / 2) -
    length(x) * log(Z) -
    sum(lgamma(x + 1))
}

fit_cdp_mle <- function(x) {
  x <- as.integer(x)
  m <- mean(x)
  v <- var(x)
  
  start_grid <- rbind(
    c(log(max(0.2, m)), log(0.05)),
    c(log(max(0.3, m + 0.25)), log(0.10)),
    c(log(max(0.3, m + 0.50)), log(0.20)),
    c(log(max(0.3, m + 1.00)), log(0.35)),
    c(log(max(0.3, m + 1.50)), log(0.60))
  )
  
  negll <- function(par) {
    rho <- exp(par[1])
    theta <- exp(par[2])   # keeps theta > 0
    val <- -cdp_loglik(x, rho, theta)
    if (!is.finite(val)) val <- 1e25
    val
  }
  
  fits <- vector("list", nrow(start_grid))
  
  for (i in seq_len(nrow(start_grid))) {
    fits[[i]] <- try(
      optim(
        par = start_grid[i, ],
        fn = negll,
        method = "BFGS",
        hessian = TRUE,
        control = list(maxit = 1000, reltol = 1e-12)
      ),
      silent = TRUE
    )
  }
  
  ok <- sapply(fits, function(z) !inherits(z, "try-error"))
  if (!any(ok)) stop("CDP MLE failed for all starting values.")
  
  vals <- sapply(fits[ok], function(z) z$value)
  best <- fits[ok][[which.min(vals)]]
  
  data.frame(
    model = "CDP",
    rho_hat = exp(best$par[1]),
    theta_hat = exp(best$par[2]),
    logLik = -best$value,
    convergence = best$convergence
  )
}

# ----------------------------
# 6. CMP distribution functions
# ----------------------------
# Standard CMP pmf proportional to:
#   lambda^k / (k!)^nu, k = 0,1,2,...

cmp_distribution <- function(lambda, nu, tol = 1e-13, max_k = 10000) {
  stopifnot(lambda > 0, nu > 0)
  
  terms <- numeric(max_k + 1)
  terms[1] <- 1
  cum_sum <- 1
  last_k <- max_k
  
  for (k in 0:(max_k - 1)) {
    ratio <- lambda / ((k + 1)^nu)
    next_term <- terms[k + 1] * ratio
    terms[k + 2] <- next_term
    cum_sum <- cum_sum + next_term
    
    next_ratio <- lambda / ((k + 2)^nu)
    
    if (k > 20 && next_ratio < 1) {
      tail_bound <- next_term / max(1 - next_ratio, 1e-15)
      if (tail_bound < tol * cum_sum) {
        last_k <- k + 1
        break
      }
    }
  }
  
  if (last_k == max_k) {
    warning("cmp_distribution: max_k reached; consider increasing max_k.")
  }
  
  terms <- terms[1:(last_k + 1)]
  k_vals <- 0:last_k
  Z <- sum(terms)
  pmf <- terms / Z
  
  data.frame(
    k = k_vals,
    unnorm = terms,
    pmf = pmf,
    cdf = cumsum(pmf),
    Z = Z
  )
}

cmp_loglik <- function(x, lambda, nu) {
  dist_obj <- cmp_distribution(lambda, nu)
  Z <- dist_obj$Z[1]
  sum(x) * log(lambda) -
    nu * sum(lgamma(x + 1)) -
    length(x) * log(Z)
}

fit_cmp_mle <- function(x) {
  x <- as.integer(x)
  m <- mean(x)
  
  start_grid <- rbind(
    c(log(max(0.3, m)), log(1.0)),
    c(log(max(0.3, m + 0.5)), log(1.2)),
    c(log(max(0.3, m + 1.0)), log(1.5)),
    c(log(max(0.3, m + 0.5)), log(2.0)),
    c(log(max(0.3, m + 1.5)), log(3.0))
  )
  
  negll <- function(par) {
    lambda <- exp(par[1])
    nu <- exp(par[2])
    val <- -cmp_loglik(x, lambda, nu)
    if (!is.finite(val)) val <- 1e25
    val
  }
  
  fits <- vector("list", nrow(start_grid))
  
  for (i in seq_len(nrow(start_grid))) {
    fits[[i]] <- try(
      optim(
        par = start_grid[i, ],
        fn = negll,
        method = "BFGS",
        hessian = TRUE,
        control = list(maxit = 1000, reltol = 1e-12)
      ),
      silent = TRUE
    )
  }
  
  ok <- sapply(fits, function(z) !inherits(z, "try-error"))
  if (!any(ok)) stop("CMP MLE failed for all starting values.")
  
  vals <- sapply(fits[ok], function(z) z$value)
  best <- fits[ok][[which.min(vals)]]
  
  data.frame(
    model = "CMP",
    lambda_hat = exp(best$par[1]),
    nu_hat = exp(best$par[2]),
    logLik = -best$value,
    convergence = best$convergence
  )
}

# ----------------------------
# 7. Poisson fit
# ----------------------------
fit_poisson_mle <- function(x) {
  lambda_hat <- mean(x)
  logLik <- sum(dpois(x, lambda = lambda_hat, log = TRUE))
  data.frame(
    model = "Poisson",
    lambda_hat = lambda_hat,
    logLik = logLik,
    convergence = 0
  )
}

# ----------------------------
# 8. Fit all models
# ----------------------------
cat("\nFitting Poisson...\n")
fit_pois <- fit_poisson_mle(y)

cat("Fitting CDP...\n")
fit_cdp <- fit_cdp_mle(y)

cat("Fitting CMP...\n")
fit_cmp <- fit_cmp_mle(y)

# unify fit table
fit_summary <- bind_rows(
  fit_pois %>% mutate(rho_hat = NA_real_, theta_hat = NA_real_, nu_hat = NA_real_),
  fit_cdp %>% mutate(lambda_hat = NA_real_, nu_hat = NA_real_),
  fit_cmp %>% mutate(rho_hat = NA_real_, theta_hat = NA_real_)
) %>%
  mutate(
    npar = c(1, 2, 2),
    AIC = -2 * logLik + 2 * npar,
    BIC = -2 * logLik + log(n) * npar
  ) %>%
  select(model, lambda_hat, rho_hat, theta_hat, nu_hat, logLik, AIC, BIC, convergence)

write_table_csv(fit_summary, "table_03_model_fit_summary", n_print = 10)

# ----------------------------
# 9. Build fitted pmfs/cdfs on a common support
# ----------------------------
K_data <- max(y)

# grouped support = 0,1,...,K_data, and one tail cell (>K_data)
obs_grouped_counts <- c(as.integer(table(factor(y, levels = 0:K_data))), 0)
obs_grouped_pmf <- obs_grouped_counts / n
obs_grouped_cdf <- cumsum(obs_grouped_pmf)[1:(K_data + 1)]

# exact fitted distributions
dist_pois <- data.frame(
  k = 0:K_data,
  pmf = dpois(0:K_data, lambda = fit_pois$lambda_hat),
  cdf = ppois(0:K_data, lambda = fit_pois$lambda_hat)
)

dist_cdp <- cdp_distribution(fit_cdp$rho_hat, fit_cdp$theta_hat)
dist_cmp <- cmp_distribution(fit_cmp$lambda_hat, fit_cmp$nu_hat)

pmf_on_0K <- function(dist_df, K) {
  out <- numeric(K + 1)
  idx <- dist_df$k <= K
  out[dist_df$k[idx] + 1] <- dist_df$pmf[idx]
  out
}

cdf_on_0K <- function(dist_df, K) {
  pmf_vec <- pmf_on_0K(dist_df, K)
  cumsum(pmf_vec)
}

grouped_probs_with_tail <- function(dist_df, K) {
  p_main <- pmf_on_0K(dist_df, K)
  p_tail <- max(0, 1 - sum(p_main))
  c(p_main, p_tail)
}

pois_grouped <- c(dpois(0:K_data, lambda = fit_pois$lambda_hat),
                  max(0, 1 - ppois(K_data, lambda = fit_pois$lambda_hat)))

cdp_grouped <- grouped_probs_with_tail(dist_cdp, K_data)
cmp_grouped <- grouped_probs_with_tail(dist_cmp, K_data)

plot_df <- data.frame(
  k = 0:K_data,
  empirical_count = obs_grouped_counts[1:(K_data + 1)],
  empirical_pmf = obs_grouped_pmf[1:(K_data + 1)],
  empirical_cdf = obs_grouped_cdf,
  poisson_pmf = pois_grouped[1:(K_data + 1)],
  poisson_cdf = cumsum(pois_grouped)[1:(K_data + 1)],
  cdp_pmf = cdp_grouped[1:(K_data + 1)],
  cdp_cdf = cumsum(cdp_grouped)[1:(K_data + 1)],
  cmp_pmf = cmp_grouped[1:(K_data + 1)],
  cmp_cdf = cumsum(cmp_grouped)[1:(K_data + 1)]
)

write_table_csv(plot_df, "table_04_empirical_and_fitted_probabilities", n_print = 20)
readr::write_csv(plot_df, file.path(dirs$data, "plot_data_empirical_vs_fitted.csv"))

# ----------------------------
# 10. Goodness-of-fit comparison
# ----------------------------
compute_gof <- function(model_name, grouped_probs, logLik, npar, y, K) {
  n <- length(y)
  obs_counts <- c(as.integer(table(factor(y, levels = 0:K))), 0)
  obs_pmf <- obs_counts / n
  exp_counts <- n * grouped_probs
  
  pearson_X2 <- sum((obs_counts - exp_counts)^2 / pmax(exp_counts, 1e-10))
  rmse_pmf <- sqrt(mean((obs_pmf - grouped_probs)^2))
  cdf_emp <- cumsum(obs_pmf)[1:(K + 1)]
  cdf_fit <- cumsum(grouped_probs)[1:(K + 1)]
  ks_like_cdf_distance <- max(abs(cdf_emp - cdf_fit))
  tail_expected_count <- exp_counts[K + 2]
  
  data.frame(
    model = model_name,
    logLik = logLik,
    AIC = -2 * logLik + 2 * npar,
    BIC = -2 * logLik + log(n) * npar,
    Pearson_X2 = pearson_X2,
    PMF_RMSE = rmse_pmf,
    KS_like_CDF_distance = ks_like_cdf_distance,
    expected_tail_count_gt_maxobs = tail_expected_count
  )
}

gof_table <- bind_rows(
  compute_gof("Poisson", pois_grouped, fit_pois$logLik, 1, y, K_data),
  compute_gof("CDP", cdp_grouped, fit_cdp$logLik, 2, y, K_data),
  compute_gof("CMP", cmp_grouped, fit_cmp$logLik, 2, y, K_data)
) %>%
  arrange(AIC)

write_table_csv(gof_table, "table_05_goodness_of_fit_comparison", n_print = 10)

# winner table
winner_table <- data.frame(
  criterion = c("Highest logLik", "Lowest AIC", "Lowest BIC", "Lowest Pearson_X2", "Lowest PMF_RMSE", "Lowest KS_like_CDF_distance"),
  winner = c(
    gof_table$model[which.max(gof_table$logLik)],
    gof_table$model[which.min(gof_table$AIC)],
    gof_table$model[which.min(gof_table$BIC)],
    gof_table$model[which.min(gof_table$Pearson_X2)],
    gof_table$model[which.min(gof_table$PMF_RMSE)],
    gof_table$model[which.min(gof_table$KS_like_CDF_distance)]
  )
)

write_table_csv(winner_table, "table_06_winner_by_criterion", n_print = 20)

# ----------------------------
# 11. Plots
# ----------------------------
# Plot 1: Empirical PMF with fitted PMFs
pmf_long <- plot_df %>%
  select(k, empirical_pmf, poisson_pmf, cdp_pmf, cmp_pmf) %>%
  pivot_longer(
    cols = c(poisson_pmf, cdp_pmf, cmp_pmf),
    names_to = "model",
    values_to = "fitted_pmf"
  ) %>%
  mutate(
    model = recode(
      model,
      poisson_pmf = "Poisson",
      cdp_pmf = "CDP",
      cmp_pmf = "CMP"
    )
  )

p_pmf <- ggplot() +
  geom_col(data = plot_df, aes(x = k, y = empirical_pmf, fill = "Empirical"), alpha = 0.70, width = 0.75) +
  geom_line(data = pmf_long, aes(x = k, y = fitted_pmf, color = model, group = model), linewidth = 1.15) +
  geom_point(data = pmf_long, aes(x = k, y = fitted_pmf, color = model, group = model), size = 2) +
  scale_fill_manual(values = c("Empirical" = "#56B4E9")) +
  scale_color_manual(values = c("Poisson" = "#D55E00", "CDP" = "#009E73", "CMP" = "#CC79A7")) +
  labs(
    title = "London Underground Queues: empirical PMF vs fitted distributions",
    subtitle = "Models: Poisson, CDP, CMP",
    x = "Number of women in queue",
    y = "Probability",
    fill = NULL,
    color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_pmf, "plot_01_empirical_vs_fitted_pmf", width = 10, height = 6)

# Plot 2: Empirical CDF with fitted CDFs
cdf_long <- plot_df %>%
  select(k, empirical_cdf, poisson_cdf, cdp_cdf, cmp_cdf) %>%
  pivot_longer(
    cols = c(poisson_cdf, cdp_cdf, cmp_cdf),
    names_to = "model",
    values_to = "fitted_cdf"
  ) %>%
  mutate(
    model = recode(
      model,
      poisson_cdf = "Poisson",
      cdp_cdf = "CDP",
      cmp_cdf = "CMP"
    )
  )

p_cdf <- ggplot() +
  geom_step(data = plot_df, aes(x = k, y = empirical_cdf, color = "Empirical"), linewidth = 1.2) +
  geom_line(data = cdf_long, aes(x = k, y = fitted_cdf, color = model, group = model), linewidth = 1.1) +
  scale_color_manual(values = c("Empirical" = "black", "Poisson" = "#D55E00", "CDP" = "#009E73", "CMP" = "#CC79A7")) +
  labs(
    title = "London Underground Queues: empirical CDF vs fitted distributions",
    subtitle = "Discrete CDF comparison on observed support",
    x = "Number of women in queue",
    y = "Cumulative probability",
    color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_cdf, "plot_02_empirical_vs_fitted_cdf", width = 10, height = 6)

# Plot 3: Rootogram-like residual comparison
rootogram_df <- plot_df %>%
  select(k, empirical_count, poisson_pmf, cdp_pmf, cmp_pmf) %>%
  pivot_longer(
    cols = c(poisson_pmf, cdp_pmf, cmp_pmf),
    names_to = "model",
    values_to = "fit_pmf"
  ) %>%
  mutate(
    model = recode(
      model,
      poisson_pmf = "Poisson",
      cdp_pmf = "CDP",
      cmp_pmf = "CMP"
    ),
    expected_count = n * fit_pmf,
    root_residual = sqrt(empirical_count) - sqrt(expected_count),
    sign_group = ifelse(root_residual >= 0, "Positive", "Negative")
  )

p_root <- ggplot(rootogram_df, aes(x = factor(k), y = root_residual, fill = sign_group)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  facet_wrap(~ model, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Positive" = "#E69F00", "Negative" = "#0072B2")) +
  labs(
    title = "Rootogram-like residual comparison",
    subtitle = "sqrt(observed count) - sqrt(expected count)",
    x = "Number of women in queue",
    y = "Root residual",
    fill = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_root, "plot_03_rootogram_residuals", width = 10, height = 9)

# Plot 4: AIC/BIC comparison
ic_long <- gof_table %>%
  select(model, AIC, BIC) %>%
  pivot_longer(cols = c(AIC, BIC), names_to = "criterion", values_to = "value")

p_ic <- ggplot(ic_long, aes(x = model, y = value, fill = criterion)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, alpha = 0.85) +
  scale_fill_manual(values = c("AIC" = "#009E73", "BIC" = "#CC79A7")) +
  labs(
    title = "Information-criterion comparison",
    subtitle = "Lower is better",
    x = "Model",
    y = "Criterion value",
    fill = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_ic, "plot_04_aic_bic_comparison", width = 8, height = 5)

# Plot 5: PMF absolute error by k
abs_err_df <- plot_df %>%
  transmute(
    k = k,
    Poisson = abs(empirical_pmf - poisson_pmf),
    CDP = abs(empirical_pmf - cdp_pmf),
    CMP = abs(empirical_pmf - cmp_pmf)
  ) %>%
  pivot_longer(cols = c(Poisson, CDP, CMP), names_to = "model", values_to = "abs_error")

p_abs_err <- ggplot(abs_err_df, aes(x = k, y = abs_error, color = model)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  scale_color_manual(values = c("Poisson" = "#D55E00", "CDP" = "#009E73", "CMP" = "#CC79A7")) +
  labs(
    title = "Absolute PMF fit error by count level",
    subtitle = "Smaller is better",
    x = "Number of women in queue",
    y = "|Empirical PMF - Fitted PMF|",
    color = NULL
  ) +
  theme(legend.position = "top")

save_plot_both(p_abs_err, "plot_05_absolute_pmf_error", width = 10, height = 6)

# ----------------------------
# 12. Fitted parameter interpretation table
# ----------------------------
parameter_interpretation <- tibble::tribble(
  ~model,    ~parameter,     ~estimate,
  "Poisson", "lambda",       fit_pois$lambda_hat,
  "CDP",     "rho",          fit_cdp$rho_hat,
  "CDP",     "theta",        fit_cdp$theta_hat,
  "CMP",     "lambda",       fit_cmp$lambda_hat,
  "CMP",     "nu",           fit_cmp$nu_hat
)

write_table_csv(parameter_interpretation, "table_07_parameter_estimates_long", n_print = 20)

# ----------------------------
# 13. Compact paper-ready summary
# ----------------------------
paper_summary <- data.frame(
  Item = c(
    "Dataset",
    "Sample size",
    "Empirical mean",
    "Empirical variance",
    "Empirical dispersion index",
    "Underdispersed?",
    "Best model by AIC",
    "Best model by BIC",
    "Best model by logLik",
    "Best model by PMF_RMSE",
    "Best model by KS-like CDF distance"
  ),
  Value = c(
    "vcd::WomenQueue (NUM_WOMEN)",
    n,
    round(mean(y), 6),
    round(var(y), 6),
    round(var(y) / mean(y), 6),
    ifelse(var(y) < mean(y), "Yes", "No"),
    gof_table$model[which.min(gof_table$AIC)],
    gof_table$model[which.min(gof_table$BIC)],
    gof_table$model[which.max(gof_table$logLik)],
    gof_table$model[which.min(gof_table$PMF_RMSE)],
    gof_table$model[which.min(gof_table$KS_like_CDF_distance)]
  )
)

write_table_csv(paper_summary, "table_08_paper_ready_summary", n_print = 20)

# ----------------------------
# 14. Console-friendly final printouts
# ----------------------------
cat("\n============================================================\n")
cat("EMPIRICAL DATA SUMMARY\n")
cat("============================================================\n")
print(round_df(emp_summary, 6))

cat("\n============================================================\n")
cat("MODEL FIT SUMMARY\n")
cat("============================================================\n")
print(round_df(fit_summary, 6))

cat("\n============================================================\n")
cat("GOODNESS-OF-FIT COMPARISON\n")
cat("============================================================\n")
print(round_df(gof_table, 6))

cat("\n============================================================\n")
cat("WINNER BY CRITERION\n")
cat("============================================================\n")
print(winner_table)

# ----------------------------
# 15. Save session info and log
# ----------------------------
sink(file.path(dirs$logs, "sessionInfo.txt"))
print(sessionInfo())
sink()

sink(file.path(dirs$logs, "run_summary.txt"))
cat("CDP real-data comparison completed.\n")
cat("Output root:", dirs$root, "\n\n")
cat("Empirical summary:\n")
print(round_df(emp_summary, 6))
cat("\nFit summary:\n")
print(round_df(fit_summary, 6))
cat("\nGoodness-of-fit table:\n")
print(round_df(gof_table, 6))
cat("\nWinner table:\n")
print(winner_table)
sink()

# ----------------------------
# 16. Zip everything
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

