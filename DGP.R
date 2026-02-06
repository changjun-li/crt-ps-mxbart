#### DGP

simulate_dgp <- function(seed = 2025) {
  set.seed(seed)
  
  ## Cluster and covariates
  I <- 200
  n_per_cluster <- 6
  N <- I * n_per_cluster
  
  cluster_id <- rep(1:I, each = n_per_cluster)
  
  X <- matrix(NA, nrow = N, ncol = 5)
  colnames(X) <- paste0("X", 1:5)
  
  # X1, X2, X3 ~ N(0,1)
  X[, 1:3] <- matrix(rnorm(N * 3), nrow = N, ncol = 3)
  
  # X4, X5 ~ Bernoulli(0.5)
  X[, 4] <- rbinom(N, size = 1, prob = 0.5)
  X[, 5] <- rbinom(N, size = 1, prob = 0.5)
  
  X1 <- X[, 1]; X2 <- X[, 2]; X3 <- X[, 3]
  X4 <- X[, 4]; X5 <- X[, 5]
  
  ## Cluster-level treatment (balanced 1:1)
  treated_clusters <- sample(1:I, size = I / 2, replace = FALSE)
  Z_cluster <- rep(0, I)
  Z_cluster[treated_clusters] <- 1
  Z <- Z_cluster[cluster_id]
  
  ## Principal strata: Q, W, G
  sigma2_b_QW   <- 0.0204
  sigma2_eps_QW <- 1.0
  
  b_Q <- rnorm(I, sd = sqrt(sigma2_b_QW))
  b_W <- rnorm(I, sd = sqrt(sigma2_b_QW))
  
  b_Q_i <- b_Q[cluster_id]
  b_W_i <- b_W[cluster_id]
  
  m_Q <- 1.2 +
    0.6 * X1 -
    0.7 * cos(X2) +
    1.5 * (X3^2) +
    0.7 * X1 * X2 -                 
    0.5 * sin(pi * X1 * X3) -    
    0.3 * X4 +
    1.0 * X5 +
    b_Q_i
  
  m_W <- 0.9 +
    0.9 * plogis(1.5 * X1) -            
    0.6 * X2 +
    0.4 * X3 +
    0.5 * X1 * X3 -                     
    0.4 * cos(pi * X2) -     
    0.3 * X4 +
    0.9 * X5 +
    b_W_i
  
  
  eps_Q <- rnorm(N, sd = sqrt(sigma2_eps_QW))
  eps_W <- rnorm(N, sd = sqrt(sigma2_eps_QW))
  
  Q <- m_Q + eps_Q
  W <- m_W + eps_W
  
  G <- rep(NA_character_, N)
  G[Q <= 0]                 <- "00"
  G[Q > 0 & W <= 0]         <- "10"
  G[Q > 0 & W > 0]          <- "11"
  
  # numeric coding: 00 -> 0, 10 -> 1, 11 -> 2
  G_num <- rep(NA_integer_, N)
  G_num[G == "00"] <- 0L
  G_num[G == "10"] <- 1L
  G_num[G == "11"] <- 2L
  
  ## Potential survival S(0), S(1) and true s
  S0 <- S1 <- rep(NA_integer_, N)
  S0[G == "11"] <- 1; S1[G == "11"] <- 1   # always-survivor
  S0[G == "10"] <- 0; S1[G == "10"] <- 1   # protected
  S0[G == "00"] <- 0; S1[G == "00"] <- 0   # never-survivor
  
  s_true <- ifelse(Z == 1, S1, S0)  # survival under assigned treatment
  
  ## Potential QoL outcomes Y(0), Y(1)
  sigma2_b_Y   <- 0.02
  sigma2_eps_Y <- 0.98
  
  b_Y_cluster <- rnorm(I, sd = sqrt(sigma2_b_Y))
  b_Y_i       <- b_Y_cluster[cluster_id]
  eps_Y       <- rnorm(N, sd = sqrt(sigma2_eps_Y))
  
  Y0 <- rep(NA_real_, N)
  Y1 <- rep(NA_real_, N)
  tau <- rep(NA_real_, N)
  
  ## Always-survivor
  idx11 <- which(G == "11")
  log1p_X3 <- log1p(pmax(X3, -0.99))
  
  f0_11 <- 0.2 + 0.2 * X1[idx11] -
    0.6 * sin(X2[idx11]) +
    0.3 * (X1[idx11] * X2[idx11])+
    0.2 * (X3[idx11] - 0.5)^3 -
    0.3 * X5[idx11]
  
  tau_11 <- -0.3 +
    0.5 * plogis(2 * X1[idx11]) +
    0.7 * cos(pi * X2[idx11]*X3[idx11]) -
    0.4 * X4[idx11] +
    0.2 * X5[idx11]
  
  Y0[idx11]  <- f0_11 + b_Y_i[idx11] + eps_Y[idx11]
  Y1[idx11]  <- f0_11 + tau_11       + b_Y_i[idx11] + eps_Y[idx11]
  tau[idx11] <- tau_11
  
  ## Protected
  idx10 <- which(G == "10")
  
  f0_10 <- -1.5 + 0.5 * X1[idx10] +
    0.8 * (X2[idx10]^2) -
    0.6 * atan(X3[idx10]) -
    0.5 * X4[idx10]
  
  log_term <- log(abs(0.5 + X1[idx10]) + 1e-4)
  
  tau_10 <- 0.2 +
    0.15 * log_term -
    0.1 * X2[idx10]^2 +
    0.3 * sin(pi * X2[idx10] * X3[idx10]) -
    0.2 * X4[idx10] +
    0.05 * X5[idx10]
  
  Y1[idx10]  <- f0_10 + tau_10 + b_Y_i[idx10] + eps_Y[idx10]
  tau[idx10] <- tau_10
  # Y0[idx10] stays NA (S0=0)
  
  ## Never-survivor: Y0, Y1, tau remain NA
  
  ## Observed Y before extra missingness
  Y_obs_noMAR <- rep(NA_real_, N)
  Y_obs_noMAR[Z == 0 & s_true == 1] <- Y0[Z == 0 & s_true == 1]
  Y_obs_noMAR[Z == 1 & s_true == 1] <- Y1[Z == 1 & s_true == 1]
  
  ## Nested MAR missingness: R_S, R_Y
  # R_S: survival-status observed?
  eta_S <- 1.8 +
    0.4 * Z -
    0.3 * X1 +
    0.5 * X2 -
    0.2 * X3
  
  p_RS <- plogis(eta_S)
  R_S  <- rbinom(N, size = 1, prob = p_RS)
  
  s_obs <- s_true
  s_obs[R_S == 0] <- NA_integer_
  
  Y_obs <- Y_obs_noMAR
  Y_obs[R_S == 0] <- NA_real_
  
  # R_Y: outcome observed among survivors with R_S = 1
  eligible <- which(s_true == 1 & R_S == 1)
  
  eta_Y <- 2.5 +
    0.5 * Z[eligible] -
    0.2 * X2[eligible] -
    0.6 * X3[eligible] +
    0.3 * X5[eligible]
  
  p_RY <- plogis(eta_Y)
  R_Y  <- rep(NA_integer_, N)
  R_Y[eligible] <- rbinom(length(eligible), size = 1, prob = p_RY)
  
  Y_obs[eligible[R_Y[eligible] == 0]] <- NA_real_
  
  ## Missingness pattern classification
  pattern <- rep(NA_character_, N)
  pattern[R_S == 0]                             <- "Status+outcome missing"
  pattern[s_true == 0 & R_S == 1]              <- "Death truncation"
  pattern[s_true == 1 & R_S == 1 & R_Y == 1]   <- "Complete survivor"
  pattern[s_true == 1 & R_S == 1 & R_Y == 0]   <- "Survivor, outcome missing"
  
  # print check
  print(table(is.na(pattern)))
  print(prop.table(table(pattern)))
  print(table(G_num))
  
  ## Return dataset
  dat <- data.frame(
    id          = 1:N,
    cluster_id  = cluster_id,
    Z           = Z,
    X1 = X1, X2 = X2, X3 = X3, X4 = X4, X5 = X5,
    b_Q = b_Q_i, b_W = b_W_i, b_Y = b_Y_i,
    Q = Q, W = W,
    G_num = G_num,
    S0 = S0, S1 = S1,
    s_true = s_true,
    s_obs  = s_obs,
    Y0 = Y0,
    Y1 = Y1,
    Y_obs = Y_obs,
    tau = tau,
    R_S = R_S,
    R_Y = R_Y,
    pattern = pattern
  )
  
  return(dat)
}

#a <- simulate_dgp(200)
#hist(a$tau)
#mean(a$tau, na=TRUE)
#mean(a$Y1[a$G_num == 2])
# hist(a$Y1[a$G_num == 2])
#mean(a$Y1[a$G_num == 1])
# hist(a$Y1[a$G_num == 1])

######### Performance metrics
## 1. PEHE
compute_pehe <- function(est, tru) {
  if (length(est) != length(tru)) {
    stop("length of vector must same")
  }
  rmse <- sqrt(mean((est - tru)^2, na.rm = TRUE))
  return(rmse)
}

## 2. Absolute Bias
compute_abs_bias <- function(est, tru) {
  # length check
  if (length(est) != length(tru)) {
    stop("`est` and `tru` must have the same length.")
  }
  # keep complete pairs
  idx <- stats::complete.cases(est, tru)
  est <- est[idx]
  tru <- tru[idx]
  if (length(est) == 0L) {
    warning("No complete cases; returning NA.")
    return(NA_real_)
  }
  mean(abs(est - tru))
}

## 3. Regret
compute_expected_regret <- function(est, tru) {
  # check input lengths
  if (length(est) != length(tru)) {
    stop("Error: 'est' and 'tru' must have the same length.")
  }
  # oracle rule d* = 1{tau > 0}
  d_star <- as.numeric(tru > 0)
  # data-driven rule d^ = 1{est > 0}
  d_hat  <- as.numeric(est > 0)
  # unit-level regret: |tau| if rules disagree, else 0
  unit_regret <- abs(tru) * (d_star != d_hat)
  # average regret
  mean(unit_regret, na.rm = TRUE)
}

## 4. Coverage
compute_coverage_rate <- function(lower, upper, tru) {
  # All three vectors must have the same length
  if (!(length(lower) == length(upper) && length(upper) == length(tru))) {
    stop("Error: 'lower', 'upper', and 'tru' must all be the same length.")
  }
  # Logical vector: TRUE if the true effect lies within the interval
  is_covered <- (tru >= lower) & (tru <= upper)
  # Return the proportion of intervals covering the true effect
  mean(is_covered, na.rm = TRUE)
}

## 5. Power for identifying the always survivor stratum
##    true: 0/1 indicator (1 = true always survivor, 0 = otherwise)
##    est:  0/1 indicator OR probability in [0,1]
compute_stratum_power <- function(est, true, threshold = 0.8) {
  # length check
  if (length(est) != length(true)) {
    stop("`est` and `true` must have the same length.")
  }
  
  # keep complete pairs
  idx <- stats::complete.cases(est, true)
  est  <- est[idx]
  true <- true[idx]
  if (length(est) == 0L) {
    warning("No complete cases; returning NA.")
    return(NA_real_)
  }
  
  # binarize est: if not pure 0/1, treat as probability and threshold
  if (!all(est %in% c(0, 1))) {
    est_bin <- as.numeric(est >= threshold)
  } else {
    est_bin <- as.numeric(est)
  }
  
  # sanity check for true
  if (!all(true %in% c(0, 1))) {
    warning("`true` is expected to be 0/1 indicator; results may be unreliable.")
  }
  
  n_true_as <- sum(true == 1)
  if (n_true_as == 0L) {
    warning("No true always survivors in `true`; power undefined, returning NA.")
    return(NA_real_)
  }
  
  tp <- sum(est_bin[true == 1] == 1)
  power <- tp / n_true_as
  
  return(power)
}

## 6. FDR for identifying the always survivor stratum
##    FDR = FP / (TP + FP)
compute_stratum_fdr <- function(est, true, threshold = 0.8) {
  # length check
  if (length(est) != length(true)) {
    stop("`est` and `true` must have the same length.")
  }
  
  # complete cases
  idx  <- stats::complete.cases(est, true)
  est  <- est[idx]
  true <- true[idx]
  if (length(est) == 0L) {
    warning("No complete cases; returning NA.")
    return(NA_real_)
  }
  
  # binarize est
  if (!all(est %in% c(0, 1))) {
    est_bin <- as.numeric(est >= threshold)
  } else {
    est_bin <- as.numeric(est)
  }
  
  if (!all(true %in% c(0, 1))) {
    warning("`true` is expected to be 0/1 indicator; results may be unreliable.")
  }
  
  # indices declared as always survivor by the method
  est_pos_idx <- which(est_bin == 1)
  n_disc <- length(est_pos_idx)
  
  if (n_disc == 0L) {
    warning("No estimated always survivors; FDR set to 0 by convention.")
    return(0)
  }
  
  # false positives: estimated 1 but actually 0
  fp  <- sum(true[est_pos_idx] == 0)
  fdr <- fp / n_disc
  
  return(fdr)
}

compute_interval_length <- function(lower, upper) {
  # Ensure inputs have the same length
  if (length(lower) != length(upper)) {
    stop("Error: 'lower' and 'upper' must be the same length.")
  }
  # Calculate each interval's length
  interval_lengths <- upper - lower
  # Return the mean interval length
  mean(interval_lengths, na.rm = TRUE)
}

compute_rel_bias <- function(est, tru) {
  if (length(est) != length(tru)) {
    stop("`est` and `tru` must have the same length.")
  }
  num <- mean(est - tru, na.rm = TRUE)
  den <- mean(tru, na.rm = TRUE)
  if (den == 0) {
    warning("Mean of `tru` is zero; relative bias is undefined or infinite.")
    return(NA_real_)
  }
  rel_bias <- num / den
  return(rel_bias)
}


