args <- commandArgs(trailingOnly=TRUE)
options(stringsAsFactors=FALSE)
i <- as.numeric(args)[1]

pkgs_cran <- c("lme4")
pkgs_git  <- c("BART3", "mxBART")

if (!requireNamespace("remotes", quietly=TRUE)) {
  install.packages("remotes",
                   repos="https://mirror.las.iastate.edu/CRAN/")
}

if (!requireNamespace("BART3", quietly=TRUE)) {
  remotes::install_github("rsparapa/bnptools/BART3")
}

if (!requireNamespace("mxBART", quietly=TRUE)) {
  remotes::install_github("rsparapa/bnptools/mxBART")
}

installed <- rownames(installed.packages())
missing_cran <- setdiff(pkgs_cran, installed)
if (length(missing_cran) > 0) {
  install.packages(missing_cran,
                   repos="https://mirror.las.iastate.edu/CRAN/",
                   dependencies=c("Depends","Imports"))
}

all_pkgs <- c(pkgs_git, pkgs_cran)
invisible(lapply(all_pkgs, function(p) {
  suppressPackageStartupMessages(
    library(p, character.only=TRUE)
  )
}))

library(mxBART)
library(lme4)
library(mvtnorm) 
source("/home/cl2667/WSD/Functions/DGP.R")
source("/home/cl2667/WSD/Functions/Gibbs.R")

print(paste0("######################################### iteration ", i, "  ######################################### "))
##################### Data generation
seed <- 100 * i
#outcome.model <- "mxbart"
#stratum.model <- "mxbart"
#outcome.model <- "LMM"
#stratum.model <- "LMM"

for (outcome.model in c("mxbart", "LMM")){
  for (stratum.model in c("mxbart", "LMM")){
    
    dat <- simulate_dgp(seed = seed)
    mean(dat$tau, na.rm = TRUE)
    
    #####################
    set.seed(seed)
    dat$G = sample(0:2,1200,replace=T)
    df <- data.frame(
      Y = dat$Y_obs,
      d = dat$Z,
      G = dat$G,
      id = dat$id,
      cluster = dat$cluster_id,
      s = dat$s_obs,
      X1= dat$X1,
      X2= dat$X2,
      X3= dat$X3,
      X4= dat$X4,
      X5= dat$X5
    )
    
    n_burn = 5000
    n_iter = 5000
    
    set.seed(seed)
    start <- Sys.time()
    res <- CRT.Gibbs(
      df = df, S = n_burn+n_iter,
      outcome.model = outcome.model,
      stratum.model = stratum.model
    )
    
    end <- Sys.time()
    cat("Elapsed time:", as.numeric(end - start), "seconds\n")
    
    keep_idx <- (n_burn + 1):(n_burn + n_iter)
    
    mean(res$GV[, keep_idx] == 2)
    mean(res$GV[, keep_idx] == 1)
    mean(res$GV[, keep_idx] == 0)
    
    
    S1 = intersect(which(df$s==1), which(df$d==0))
    G11_fr <- sapply(1:nrow(df), function(x) {
      mean(res$GV[x, -(1:n_burn)] == 2)
    })
    sum(G11_fr >= 0.8)/nrow(df) # 0.8 is the cut-off point for q
    S1Sp = which(G11_fr >= 0.8)
    Sp = setdiff(S1Sp, S1)
    IE_S1Sp = res$IE[S1Sp,-(1:n_burn)]
    IE_mean_S1Sp = apply(res$IE[S1Sp,-(1:n_burn)], 1, mean)
    ub = apply(IE_S1Sp, 1, function(x) quantile(x, 0.975))
    est = apply(IE_S1Sp, 1, mean)
    lb = apply(IE_S1Sp, 1, function(x) quantile(x, 0.025))
    
    ### CSACE
    pehe <- compute_pehe(est = est, tru = dat$tau[S1Sp])
    absbias <- compute_abs_bias(est = est, tru = dat$tau[S1Sp])
    relbias <- compute_rel_bias(est = est, tru = dat$tau[S1Sp])
    Regret <- compute_expected_regret(est = est, tru = dat$tau[S1Sp])
    IntervalL <- compute_interval_length(lower = lb, upper = ub)
    coverage <- compute_coverage_rate(lower = lb, upper = ub, tru = dat$tau[S1Sp])
    
    ### Stratum
   stratum_power <- compute_stratum_power(est = G11_fr, true = ifelse(dat$G_num==2,1,0))
   stratum_fdr <- compute_stratum_fdr(est = G11_fr, true = ifelse(dat$G_num==2,1,0))
    
    result = list(tau = dat$tau,
                  CATE_mat = IE_S1Sp,
                  CATE = est,
                  CATE_lower = lb,
                  CATE_upper = ub,
                  pehe = pehe,
                  absbias = absbias,
                  relbias = relbias,
                  Regret = Regret,
                  IntervalL = IntervalL,
                  coverage = coverage,
                  stratum_power = stratum_power,
                  stratum_fdr = stratum_fdr,
                  G11_fr = G11_fr,
                  G_num = dat$G_num,
                  pattern = dat$pattern)
    path <- paste0(
      "/gpfs/gibbs/project/li_fan/cl2667/WSD/EG/simu/",
      "Outcome_",  outcome.model,
      "_Stratum_", stratum.model,
      "_burn_",    n_burn,
      "_iter_",    n_iter,
      "_",         i,
      ".RData"
    )
    
    dir <- dirname(path)
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE)
    }
    
    if (file.exists(path) && file.info(path)$isdir) {
      unlink(path, recursive = TRUE)
    }
    
    if (file.exists(path) && !file.info(path)$isdir) {
      file.remove(path)
    }
    
    save(result, file = path)
    
    print(path)
    
  }
  
}