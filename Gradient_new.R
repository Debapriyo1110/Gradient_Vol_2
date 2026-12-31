
# ============================================================
# ESTIMATION OF SCALE PARAMETER OF CAUCHY DISTRIBUTION
# FRACTIONAL MOMENT-BASED APPROACH
# ============================================================

set.seed(2025)

# 1. Required Packages
library(psych)
library(cauchypca)

# 2. Theoretical g(alpha) Function
g <- function(a) {
  1 / cos(pi * a / 2)
}

# 3. Proposed Fractional Moment Estimator
f1 <- function(x, a) {
  y <- abs(x - median(x))
  
  if (any(y == 0)) return(NA_real_)
  
  (mean(y^a) / g(a))^(1 / a)
}

# 4. Geometric Mean Estimator (alpha = 0)
f3 <- function(x) {
  y <- abs(x - median(x))
  
  if (any(y == 0)) return(NA_real_)
  
  geometric.mean(y)
}

# 5. Maximum Likelihood Estimator
m1 <- function(x) {
  mle <- cauchy.mle(x)
  
  if ("scale" %in% names(mle$param)) {
    return(as.numeric(mle$param["scale"]))
  } else {
    stop("MLE scale parameter could not be identified.")
  }
}

# Negative and positive fractional orders
alpha <- c(
  seq(-0.99, -0.01, by = 0.01),
  seq(0.01, 0.99, by = 0.01)
)

q <- length(alpha)

# Include alpha = 0 separately
alpha_all <- c(alpha, 0)

# 7. Storage
x <- matrix(0, runs, n)
sig_hat1 <- matrix(NA_real_, runs, q)

est0_1 <- rep(NA_real_, runs)
qd <- rep(NA_real_, runs)
mle_sc <- rep(NA_real_, runs)
med <- rep(NA_real_, runs)

# 8. Main Simulation Loop
for (k in 1:runs) {
  
  x[k, ] <- rcauchy(n, location = mu, scale = sigma)
  
  med[k] <- median(x[k, ])
  
  qd[k] <- (
    quantile(x[k, ], 0.75) -
      quantile(x[k, ], 0.25)
  ) / 2
  
  mle_sc[k] <- m1(x[k, ])
  
  est0_1[k] <- f3(x[k, ])
  
  for (i in 1:q) {
    sig_hat1[k, i] <- f1(x[k, ], alpha[i])
  }
}

# 9. Bias, Variance and MSE
sig_est1 <- colMeans(sig_hat1, na.rm = TRUE)

bias1 <- sig_est1 - sigma
abs_bias1 <- abs(bias1)

v1 <- apply(sig_hat1, 2, var, na.rm = TRUE)

MSE1 <- colMeans(
  sweep(sig_hat1, 2, sigma, "-")^2,
  na.rm = TRUE
)

# 10. Special Case: alpha = 0
sig_est0 <- mean(est0_1, na.rm = TRUE)

bias0_1 <- sig_est0 - sigma
abs_bias0_1 <- abs(bias0_1)

v0_1 <- var(est0_1, na.rm = TRUE)

MSE0_1 <- mean(
  (est0_1 - sigma)^2,
  na.rm = TRUE
)

# 11. QD and MLE Performance
bias_qd <- mean(qd - sigma)
abs_bias_qd <- abs(bias_qd)
MSE_qd <- mean((qd - sigma)^2)

bias_mle <- mean(mle_sc - sigma)
abs_bias_mle <- abs(bias_mle)
MSE_mle <- mean((mle_sc - sigma)^2)

# 12. Combined Results Including alpha = 0
bias_all <- c(bias1, bias0_1)
abs_bias_all <- abs(bias_all)

MSE_all <- c(MSE1, MSE0_1)
variance_all <- c(v1, v0_1)

ord <- order(alpha_all)

alpha_all <- alpha_all[ord]
bias_all <- bias_all[ord]
abs_bias_all <- abs_bias_all[ord]
MSE_all <- MSE_all[ord]
variance_all <- variance_all[ord]

# 13. Minimum Absolute Bias
idx_bias <- which.min(abs_bias_all)

alpha_min_bias <- alpha_all[idx_bias]
min_abs_bias <- abs_bias_all[idx_bias]
mse_at_min_bias <- MSE_all[idx_bias]

# 14. Minimum MSE
idx_mse <- which.min(MSE_all)

alpha_min_mse <- alpha_all[idx_mse]
min_mse <- MSE_all[idx_mse]
abs_bias_at_min_mse <- abs_bias_all[idx_mse]

# 15. Comparison Table
comparison <- data.frame(
  
  Estimator = c(
    "Proposed: Minimum Absolute Bias",
    "Proposed: Minimum MSE",
    "Geometric Mean (alpha = 0)",
    "Quartile Deviation",
    "Maximum Likelihood"
  ),
  
  Alpha = c(
    alpha_min_bias,
    alpha_min_mse,
    0,
    NA,
    NA
  ),
  
  Absolute_Bias = c(
    min_abs_bias,
    abs_bias_at_min_mse,
    abs_bias0_1,
    abs_bias_qd,
    abs_bias_mle
  ),
  
  Variance = c(
    variance_all[idx_bias],
    variance_all[idx_mse],
    v0_1,
    var(qd),
    var(mle_sc)
  ),
  
  MSE = c(
    mse_at_min_bias,
    min_mse,
    MSE0_1,
    MSE_qd,
    MSE_mle
  )
)

cat("\n========== COMPARISON TABLE ==========\n")
print(comparison, digits = 5)

# 16. Additional Numerical Results
cat("\n========== MINIMUM ABSOLUTE BIAS ==========\n")
cat("Optimal alpha:", alpha_min_bias, "\n")
cat("Minimum absolute bias:", min_abs_bias, "\n")
cat("MSE at minimum absolute bias:", mse_at_min_bias, "\n")

cat("\n========== MINIMUM MSE ==========\n")
cat("Optimal alpha:", alpha_min_mse, "\n")
cat("Minimum MSE:", min_mse, "\n")
cat("Absolute bias at minimum MSE:", abs_bias_at_min_mse, "\n")

cat("\n========== QD AND MLE ==========\n")
cat("QD absolute bias:", abs_bias_qd, "\n")
cat("QD MSE:", MSE_qd, "\n")
cat("MLE absolute bias:", abs_bias_mle, "\n")
cat("MLE MSE:", MSE_mle, "\n")

plot_data <- data.frame(
  alpha = alpha_all,
  abs_bias = abs_bias_all,
  MSE = MSE_all
)

# Display negative and positive fractional orders
plot_data <- subset(
  plot_data,
  alpha >= -0.5 & alpha <= 0.99
)



# Reset plotting layout: ONE PLOT AT A TIME
par(mfrow = c(1, 1))

# 18. Absolute Bias Curve

bias_max <- max(
  plot_data$abs_bias,
  abs_bias_qd,
  abs_bias_mle,
  na.rm = TRUE
)

plot(
  plot_data$alpha,
  plot_data$abs_bias,
  type = "l",
  col = "black",
  lwd = 2,
  xlim = c(-0.5, 0.99),
  ylim = c(0, bias_max * 1.10),
  xlab = expression(alpha),
  ylab = "Absolute Bias",
  main = expression(
    paste("Absolute Bias of ", hat(sigma)[alpha])
  )
)

abline(h = abs_bias_qd, lty = 2, lwd = 2)
abline(h = abs_bias_mle, lty = 3, lwd = 2)

legend(
  "topright",
  legend = c(
    expression(hat(sigma)[alpha]),
    "QD",
    "MLE"
  ),
  col = "black",
  lty = c(1, 2, 3),
  lwd = 2,
  bty = "n"
)


# 19. MSE Curve

mse_max <- max(
  plot_data$MSE,
  MSE_qd,
  MSE_mle,
  na.rm = TRUE
)

plot(
  plot_data$alpha,
  plot_data$MSE,
  type = "l",
  col = "black",
  lwd = 2,
  xlim = c(-0.5, 0.99),
  ylim = c(0, mse_max * 1.10),
  xlab = expression(alpha),
  ylab = "Mean Squared Error",
  main = expression(
    paste("MSE of ", hat(sigma)[alpha])
  )
)

abline(h = MSE_qd, lty = 2, lwd = 2)
abline(h = MSE_mle, lty = 3, lwd = 2)

legend(
  "topright",
  legend = c(
    expression(hat(sigma)[alpha]),
    "QD",
    "MLE"
  ),
  col = "black",
  lty = c(1, 2, 3),
  lwd = 2,
  bty = "n"
)


# 20. Select Estimators for Histograms
est_min_bias <- if (alpha_min_bias == 0) {
  est0_1
} else {
  sig_hat1[, match(alpha_min_bias, alpha)]
}

est_min_mse <- if (alpha_min_mse == 0) {
  est0_1
} else {
  sig_hat1[, match(alpha_min_mse, alpha)]
}


# 21. Four Individual Histograms
hist_data <- list(
  QD = qd,
  MLE = mle_sc,
  Proposed_Minimum_Absolute_Bias = est_min_bias,
  Proposed_Minimum_MSE = est_min_mse
)

all_estimates <- unlist(hist_data, use.names = FALSE)

common_breaks <- pretty(
  range(all_estimates, finite = TRUE),
  n = 30
)

# Display each histogram separately
for (i in seq_along(hist_data)) {
  
  par(mfrow = c(1, 1))
  
  hist(
    hist_data[[i]],
    breaks = common_breaks,
    probability = TRUE,
    col = "white",
    border = "black",
    lwd = 1,
    xlim = range(common_breaks),
    xlab = "Scale Estimate",
    ylab = "Density",
    main = names(hist_data)[i]
  )
  
  abline(
    v = sigma,
    col = "black",
    lty = 2,
    lwd = 2
  )
}

# Restore default single-plot layout
par(mfrow = c(1, 1))


# ============================================================
# SAVE SIX INDIVIDUAL DIAGRAMS IN HIGH-RESOLUTION JPG FORMAT
# ============================================================

# 1. Absolute Bias Curve
jpeg(
  "Bias_Curve.jpg",
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  quality = 100
)

par(mfrow = c(1, 1))

bias_max <- max(
  plot_data$abs_bias,
  abs_bias_qd,
  abs_bias_mle,
  na.rm = TRUE
)

plot(
  plot_data$alpha,
  plot_data$abs_bias,
  type = "l",
  col = "black",
  lwd = 2,
  xlim = c(-0.5, 0.99),
  ylim = c(0, bias_max * 1.10),
  xlab = expression(alpha),
  ylab = "Absolute Bias",
  main = expression(
    paste("Absolute Bias of ", hat(sigma)[alpha])
  )
)

abline(h = abs_bias_qd, lty = 2, lwd = 2)
abline(h = abs_bias_mle, lty = 3, lwd = 2)

legend(
  "topright",
  legend = c(
    expression(hat(sigma)[alpha]),
    "QD",
    "MLE"
  ),
  col = "black",
  lty = c(1, 2, 3),
  lwd = 2,
  bty = "n"
)

dev.off()


# 2. MSE Curve
jpeg(
  "MSE_Curve.jpg",
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  quality = 100
)

mse_max <- max(
  plot_data$MSE,
  MSE_qd,
  MSE_mle,
  na.rm = TRUE
)

plot(
  plot_data$alpha,
  plot_data$MSE,
  type = "l",
  col = "black",
  lwd = 2,
  xlim = c(-0.5, 0.99),
  ylim = c(0, mse_max * 1.10),
  xlab = expression(alpha),
  ylab = "Mean Squared Error",
  main = expression(
    paste("MSE of ", hat(sigma)[alpha])
  )
)

abline(h = MSE_qd, lty = 2, lwd = 2)
abline(h = MSE_mle, lty = 3, lwd = 2)

legend(
  "topright",
  legend = c(
    expression(hat(sigma)[alpha]),
    "QD",
    "MLE"
  ),
  col = "black",
  lty = c(1, 2, 3),
  lwd = 2,
  bty = "n"
)

dev.off()


# 3. Common Histogram Breaks
hist_data <- list(
  QD = qd,
  MLE = mle_sc,
  Minimum_Absolute_Bias = est_min_bias,
  Minimum_MSE = est_min_mse
)

all_estimates <- unlist(hist_data, use.names = FALSE)

common_breaks <- pretty(
  range(all_estimates, finite = TRUE),
  n = 30
)


# 4. Histogram of QD
jpeg(
  "Hist_QD.jpg",
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  quality = 100
)

hist(
  qd,
  breaks = common_breaks,
  probability = TRUE,
  col = "white",
  border = "black",
  lwd = 1,
  xlab = "Scale Estimate",
  ylab = "Density",
  main = "Histogram of QD Estimator"
)

abline(v = sigma, lty = 2, lwd = 2)

dev.off()


# 5. Histogram of MLE
jpeg(
  "Hist_MLE.jpg",
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  quality = 100
)

hist(
  mle_sc,
  breaks = common_breaks,
  probability = TRUE,
  col = "white",
  border = "black",
  lwd = 1,
  xlab = "Scale Estimate",
  ylab = "Density",
  main = "Histogram of MLE Estimator"
)

abline(v = sigma, lty = 2, lwd = 2)

dev.off()


# 6. Histogram of Minimum Absolute Bias
jpeg(
  "Hist_Min_Bias.jpg",
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  quality = 100
)

hist(
  est_min_bias,
  breaks = common_breaks,
  probability = TRUE,
  col = "white",
  border = "black",
  lwd = 1,
  xlab = "Scale Estimate",
  ylab = "Density",
  main = "Estimator with Minimum Absolute Bias"
)

abline(v = sigma, lty = 2, lwd = 2)

dev.off()


# 7. Histogram of Minimum MSE
jpeg(
  "Hist_Min_MSE.jpg",
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  quality = 100
)

hist(
  est_min_mse,
  breaks = common_breaks,
  probability = TRUE,
  col = "white",
  border = "black",
  lwd = 1,
  xlab = "Scale Estimate",
  ylab = "Density",
  main = "Estimator with Minimum MSE"
)

abline(v = sigma, lty = 2, lwd = 2)

dev.off()

