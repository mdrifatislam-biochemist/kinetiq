# Independent reference fits with R's nls() (Gauss-Newton algorithm).
#
# kinetiq uses SciPy's trust-region reflective algorithm and its own starting
# values. Here, R fits the same models with a different algorithm and R's own
# self-starting models (SSmicmen), so agreement between the two is a genuine
# cross-check of kinetiq's fitting.
#
# Profile-likelihood confidence intervals come from confint() (MASS profiling).
#
# Usage (from the repository root):  Rscript validation/scripts/r_reference.R

files <- list.files("validation/data", pattern = "\\.csv$", full.names = TRUE)
rows <- list()

for (f in files) {
  d <- read.csv(f, comment.char = "#", check.names = FALSE)
  name <- sub("\\.csv$", "", basename(f))
  x <- d[[1]]; y <- d[[2]]

  if (grepl("^ryegrass", name)) {
    model <- "dose_response"
    fit <- nls(y ~ bottom + (top - bottom) / (1 + (x / IC50)^hill_slope),
               start = c(bottom = min(y), top = max(y), IC50 = median(x[x > 0]), hill_slope = 1),
               # bounded PORT algorithm: plain Gauss-Newton can step to a negative IC50
               algorithm = "port", lower = c(-Inf, -Inf, 1e-12, -10), upper = c(Inf, Inf, Inf, 10))
  } else {
    model <- "michaelis_menten"
    fit <- nls(y ~ SSmicmen(x, Vmax, Km))
  }

  s <- summary(fit)$coefficients
  # Profile-likelihood 95% confidence intervals (NA where R cannot compute them)
  prof <- tryCatch(suppressMessages(confint(fit, level = 0.95)), error = function(e) NULL)
  for (p in rownames(s)) {
    rows[[length(rows) + 1]] <- data.frame(
      dataset = name, model = model, parameter = p,
      r_estimate = s[p, "Estimate"], r_std_error = s[p, "Std. Error"],
      r_rss = sum(residuals(fit)^2),
      r_profile_low = if (is.null(prof)) NA else prof[p, 1],
      r_profile_high = if (is.null(prof)) NA else prof[p, 2])
  }
}

out <- do.call(rbind, rows)
write.csv(out, "validation/results/r_reference.csv", row.names = FALSE)
cat(sprintf("R %s; %d parameters from %d datasets written to validation/results/r_reference.csv\n",
            getRversion(), nrow(out), length(files)))
