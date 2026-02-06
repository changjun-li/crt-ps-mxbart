################## Combined simulation Gibbs sampler
CRT.Gibbs = function(df, S, # S is the number of iterations
                     outcome.model = c("mxbart", "LMM"),
                     stratum.model = c("mxbart", "LMM")){ 
  # model information
  N = nrow(df)
  exclude_vars <- c("id", "d", "Y", "G", "s", "cluster")
  
  include_vars <- names(df)[!names(df) %in% exclude_vars]
  
  X <- as.matrix(df[, include_vars])
  
  FL = df$s ## survival status 1 survive 0 died
  Missing = ifelse(is.na(FL), 1, 0) ## Missing indicator for survival status
  SL = ifelse(FL == 1,0,1) ## Event indicator 1 died 0 survive
  ID = df$id
  Y = df$Y
  Y <- as.numeric(Y) 
  D = df$d  ## d is the treatment
  CL = df$cluster
  J = 50
  w = 4
  
  ## initial survival status
  out <- impute_SL_bart(df, covariate_names = c("X1", "X2", "X3", 
                                                "X4", "X5"))
  SL_raw <- out$SL    
  SL_all <- ifelse(is.na(SL_raw), NA_integer_, 1L - SL_raw)
  SL[Missing == 1] <- SL_all[Missing == 1]
  
  ## initial values
  # outcome model
  library(BayesTree, quietly=T)
  m.oc.11.1 = rep(NA,N)
  m.oc.fit = bart(x.train=X[!is.na(Y),], y.train=Y[!is.na(Y)], x.test=X[is.na(Y),], ndpost=200, verbose=F)
  m.oc.11.1[!is.na(Y)] = m.oc.fit$yhat.train.mean
  m.oc.11.1[is.na(Y)] = m.oc.fit$yhat.test.mean
  m.oc.11.0 = m.oc.11.1
  m.oc.10.1 = m.oc.11.1
  sigma2 = m.oc.fit$sigest
  
  df$G = NA
  for (i in 1:nrow(df)) {
    if (df$d[i]==0 & SL[i]==0) {df$G[i] = 2} # control but survived
    if (df$d[i]==1 & SL[i]==1) {df$G[i] = 0} # treatment but died
    if (df$d[i]==0 & SL[i]==1) {df$G[i] = rbinom(1,1,0.5)} # control and died
    if (df$d[i]==1 & SL[i]==0) {df$G[i] = 1+rbinom(1,1,0.5)} # treatment and survived
  }
  G = df$G # from the truth
  
  # strata model
  library(geepack, quietly=T)
  library(geepack)
  
  df_m <- cbind(G, ID, X)
  as.data.frame(df_m)
  lmm1 <- geeglm((G == 0) ~ 
                   X1 + X2 + X3 + X4 + X5 - 1 
                 ,family = binomial, id = id, data = df)
  m.Z = lmm1$fitted.values[,1]
  
  # primary
  lmm2 <- geeglm((G == 1) ~ 
                   X1 + X2 + X3 + X4 + X5  - 1 
                 ,family = binomial, id = id, data=df[G!=0,])
  m.W = (X%*% lmm2$coefficients)[,1]
  df$s <- NULL
  
  ## priors 
  # outcome model
  cc = 0.001  # prior variance terms
  dd = 0.001
  
  ## priors for LMM
  ### for outcome model
  p <- 5
  alpha11 <- rep(0, p)   
  alpha10 <- rep(0, p)
  alpha01 <- rep(0, p)
  u       <- rep(0, length(unique(df$cluster)))
  tau2    <- 1
  
  Lambda0_inv <- diag(1e-4, p)
  a_sigma <- b_sigma <- 0.001
  a_tau   <- b_tau   <- 0.001
  
  ## For statum model
  pW <- 5
  gamma_W <- rep(0, pW)
  chi_W   <- rep(0, length(unique(df$cluster)))
  phi_W   <- 1
  
  LambdaW_inv <- diag(1e-4, pW) 
  a_phiW <- b_phiW <- 0.001 
  
  pZ <- 5
  beta_Z <- rep(0, pZ)
  chi_Z  <- rep(0, length(unique(df$cluster)))
  phi_Z  <- 1
  LambdaZ_inv <- diag(1e-4, pZ)     
  a_phiZ <- b_phiZ <- 0.001 
  
  
  library(truncnorm, quietly=T)
  # every individual has a Z (actually W in our main paper)
  Z <- rep(NA_real_, N)
  Z[G < 1]  <- rtruncnorm(sum(G < 1),  a = 0, mean = 0, sd = 1)  
  Z[G >= 1] <- rtruncnorm(sum(G >= 1), b = 0, mean = 0, sd = 1)  
  
  # every individual in strata 10 & 11 has a W
  W = rep(NA,N)
  W[G==1] = rtruncnorm(sum(G==1), a=0, mean=0, sd=sqrt(1))
  W[G==2] = rtruncnorm(sum(G==2), b=0, mean=0, sd=sqrt(1))
  W[G==0] = NA
  
  Y_hat = Y
  ## store chain S
  SIGMA = rep(0,S)
  TE = rep(0,S) # sample TE by estimating the potential outcomes of G=11
  IE = array(NA, dim=c(N, S))
  
  M.oc.11.1 = matrix(NA, nrow=N, ncol=S) # BART means for G=11 & D=1
  M.oc.11.0 = matrix(NA, nrow=N, ncol=S) # BART means for G=11 & D=0
  M.oc.10.1 = matrix(NA, nrow=N, ncol=S) # BART means for G=10 & D=1
  
  GF = matrix(NA, nrow=3, ncol=S)
  GV = matrix(NA, nrow=N, ncol=S)
  SG_SACE_diff = matrix(NA, nrow=6, ncol=S)
  M.Z = matrix(NA, nrow=N, ncol=S) # BART means for Z
  M.W = matrix(NA, nrow=N, ncol=S) # BART means for W
  
  library(dbarts, quietly=T)
  db.control.1 = dbartsControl(updateState=F, verbose=F, n.burn=0L, n.samples=1L, 
                               n.trees=J, n.thin=1L, n.chains=1L)
  db.control.2 = dbartsControl(updateState=F, verbose=F, n.burn=0L, n.samples=1L, 
                               n.trees=J, n.thin=1L, n.chains=1L)
  for(i in 1:S){
    # update outcome BART means, m.oc.11.1, m.oc.11.0, m.oc.10.1
    # use df[(G==g)&(D==d),] to train, and df[!((G==g)&(D==d)),] to test and predict
    # have to save all BART means, because G may change after each iteration
    if (sum((G==2)&(D==1)) > ncol(X)+1) {
      m.oc.11.1.train = na.omit(df[(G==2)&(D==1), !(names(df) %in% c('d','G','id', "s"))])
      m.oc.11.1.test = df[!(complete.cases(df) & (G==2) & (D==1)), !(names(df) %in% c('d','G','id', "s"))]
      if (outcome.model == "mxbart"){
        # primary
        y.train <- m.oc.11.1.train$Y
        cl.train <- m.oc.11.1.train$cluster
        x.train <- as.matrix(
          m.oc.11.1.train[, !(names(m.oc.11.1.train) %in% c("Y", "cluster"))]
        )
        x.test <- as.matrix(
          m.oc.11.1.test[, !(names(m.oc.11.1.test) %in% c("Y", "cluster"))]
        )
        
        m.oc.11.1.samples <- quiet_mxbart(
          x.train  = x.train,
          y.train  = y.train,
          id.train = cl.train,
          x.test    = x.test, 
          ntree    = 200L,
          nskip    = 0L,
          ndpost   = 1L,
          keepevery= 1L
        )
        
        re_cluster <- m.oc.11.1.samples$re.train.mean[[1]]
        cl_unique <- sort(unique(cl.train))
        m.oc.11.1.re <- re_cluster[ match(cl.train, cl_unique) ]
        
        m.oc.11.1 = rep(NA,N)
        valid_idx <- which(complete.cases(df) & (G == 2) & (D == 1))
        m.oc.11.1[valid_idx] <- m.oc.11.1.samples$fhat.train.mean - m.oc.11.1.re
        
        # For test data
        test_idx <- which(!(complete.cases(df) & (G == 2) & (D == 1)))
        m.oc.11.1[test_idx] <- m.oc.11.1.samples$fhat.test.mean
      }
    }
    if (outcome.model == "LMM"){
      upd <- update_lmm_block(
        Y      = Y, 
        X      = df[, c("X1","X2","X3","X4","X5")],
        cluster= df$cluster,
        G      = G,
        D      = D,
        alpha11= alpha11,
        alpha10= alpha10,
        alpha01= alpha01,
        u      = u,
        sigma2 = sigma2,
        tau2   = tau2,
        Lambda0_inv = Lambda0_inv,
        a_sigma = a_sigma, b_sigma = b_sigma,
        a_tau   = a_tau,   b_tau   = b_tau
      )
      
      alpha11 <- upd$alpha11
      alpha10 <- upd$alpha10
      alpha01 <- upd$alpha01
      u       <- upd$u
      sigma2  <- upd$sigma2
      tau2    <- upd$tau2
      
      X_mat <- as.matrix(df[, c("X1","X2","X3","X4","X5")])
      cl_vec <- df$cluster
      
      m.oc.11.1 <- as.numeric(X_mat %*% alpha11) + u[cl_vec]  # (G=2, D=1)
      m.oc.11.0 <- as.numeric(X_mat %*% alpha10) + u[cl_vec]  # (G=2, D=0)
      m.oc.10.1 <- as.numeric(X_mat %*% alpha01) + u[cl_vec]  # (G=1, D=1)
    }
    
    M.oc.11.1[,i] = m.oc.11.1
    
    m.oc.11.0.train <- na.omit(df[(G == 2) & (D == 0), !(names(df) %in% c('d', 'G', 'id', "s"))])
    
    m.oc.11.0.test <- df[!(complete.cases(df) & (G == 2) & (D == 0)), !(names(df) %in% c('d', 'G', 'id', "s"))]
    
    y.train <- m.oc.11.0.train$Y
    cl.train <- m.oc.11.0.train$cluster
    x.train <- as.matrix(
      m.oc.11.0.train[, !(names(m.oc.11.0.train) %in% c("Y", "cluster"))]
    )
    x.test <- as.matrix(
      m.oc.11.0.test[, !(names(m.oc.11.0.test) %in% c("Y", "cluster"))]
    )
    
    if (outcome.model == "mxbart"){
      m.oc.11.0.samples <- quiet_mxbart(
        x.train  = x.train,
        y.train  = y.train,
        id.train = cl.train,
        x.test    = x.test, 
        ntree    = 200L,
        nskip    = 0L,
        ndpost   = 1L,
        keepevery= 1L
      )
      
      re_cluster <- unlist(m.oc.11.0.samples$re.train.mean)
      cl_unique <- sort(unique(cl.train))
      m.oc.11.0.re <- re_cluster[ match(cl.train, cl_unique) ]
      m.oc.11.0 <- rep(NA, N)
      valid_idx_11_0 <- which(complete.cases(df) & (G == 2) & (D == 0))
      m.oc.11.0[valid_idx_11_0] <- m.oc.11.0.samples$fhat.train.mean - m.oc.11.0.re
      
      test_idx_11_0 <- which(!(complete.cases(df) & (G == 2) & (D == 0)))
      m.oc.11.0[test_idx_11_0] <- m.oc.11.0.samples$fhat.test.mean
    }
    
    
    M.oc.11.0[,i] = m.oc.11.0
    
    subset_data <- df[(G == 1) & (D == 1), ]
    num_complete_rows <- sum(complete.cases(subset_data))
    if (num_complete_rows > ncol(X)+1) {
      m.oc.10.1.train <- na.omit(df[(G == 1) & (D == 1), !(names(df) %in% c('d', 'G', 'id', "s"))])
      m.oc.10.1.test <- df[!(complete.cases(df) & (G == 1) & (D == 1)), !(names(df) %in% c('d', 'G', 'id', "s"))]
      y.train <- m.oc.10.1.train$Y
      cl.train <- m.oc.10.1.train$cluster
      x.train <- as.matrix(
        m.oc.10.1.train[, !(names(m.oc.10.1.train) %in% c("Y", "cluster"))]
      )
      x.test <- as.matrix(
        m.oc.10.1.test[, !(names(m.oc.10.1.test) %in% c("Y", "cluster"))]
      )
      
      
      n_obs     <- length(y.train)
      n_clusters<- length(unique(cl.train))
      
      # If every cluster onlt have one observations(levels == observations)
      if (outcome.model == "mxbart"){
        if (n_clusters + 5 < n_obs) {
          #m.oc.10.1.train <- rbind(m.oc.10.1.train,m.oc.10.1.train)
          # primary
          m.oc.10.1.samples <- suppressWarnings(quiet_mxbart(
            x.train  = x.train,
            y.train  = y.train,
            id.train = cl.train,
            x.test    = x.test, 
            ntree    = 200L,
            nskip    = 0L,
            ndpost   = 1L,
            keepevery= 1L
          ))
          m.oc.10.1 <- rep(NA, N)
          valid_idx_10_1 <- which(complete.cases(df) & (G == 1) & (D == 1))
          m.oc.10.1[valid_idx_10_1] <- m.oc.10.1.samples$fhat.train.mean
          test_idx_10_1 <- which(!(complete.cases(df) & (G == 1) & (D == 1)))
          m.oc.10.1[test_idx_10_1] <- m.oc.10.1.samples$fhat.test.mean
        }
        if (n_clusters + 5 >= n_obs){
          
          #m.oc.10.1.train <- rbind(m.oc.10.1.train,m.oc.10.1.train)
          # primary
          m.oc.10.1.sampler = dbarts(Y ~ X1 +
                                       X2 +
                                       X3 +
                                       X4 +
                                       X5 , 
                                     m.oc.10.1.train, m.oc.10.1.test, node.prior = normal(w), control = db.control.1)
          
          m.oc.10.1.samples = m.oc.10.1.sampler$run()
          m.oc.10.1 <- rep(NA, N)
          valid_idx_10_1 <- which(complete.cases(df) & (G == 1) & (D == 1))
          m.oc.10.1[valid_idx_10_1] <- m.oc.10.1.samples$train[,1]
          test_idx_10_1 <- which(!(complete.cases(df) & (G == 1) & (D == 1)))
          m.oc.10.1[test_idx_10_1] <- m.oc.10.1.samples$test[,1]
          
          
          
        }
      }
      
    }
    M.oc.10.1[,i] = m.oc.10.1
    #Due with missing values to calculate p.
    if(i==1){
      Y_hat[(G==2)&(SL==0)&(D==1)]=m.oc.11.1[(G==2)&(SL==0)&(D==1)]
      Y_hat[(G==2)&(SL==0)&(D==0)]=m.oc.11.0[(G==2)&(SL==0)&(D==0)]
      Y_hat[(G==1)&(SL==0)&(D==1)]=m.oc.10.1[(G==1)&(SL==0)&(D==1)]
      non_missing_idx <- which(!is.na(Y))
      Y_hat[non_missing_idx]=Y[non_missing_idx]
    }
    
    # update sigma2
    if (outcome.model == "mxbart") {
      rate = dd + 0.5*(sum((Y_hat[(G==2)&(D==1)]-m.oc.11.1[(G==2)&(D==1)])**2)) +
        0.5*(sum((Y_hat[(G==1)&(D==1)]-m.oc.10.1[(G==1)&(D==1)])**2)) +
        0.5*(sum((Y_hat[(G==2)&(D==0)]-m.oc.11.0[(G==2)&(D==0)])**2))
      Nst = length(which(!is.na(Y_hat)))
      sigma2 = rgamma(1, shape=(cc+Nst/2), rate=rate)**(-1)
      SIGMA[i] = sigma2
    } else if (outcome.model == "LMM") {
      SIGMA[i] <- sigma2
    }
    
    
    # update Y_hat
    Y_hat[(G==2)&(SL==0)&(D==1)]=m.oc.11.1[(G==2)&(SL==0)&(D==1)]
    Y_hat[(G==2)&(SL==0)&(D==0)]=m.oc.11.0[(G==2)&(SL==0)&(D==0)]
    Y_hat[(G==1)&(SL==0)&(D==1)]=m.oc.10.1[(G==1)&(SL==0)&(D==1)]
    non_missing_idx <- which(!is.na(Y))
    Y_hat[non_missing_idx]=Y[non_missing_idx]
    
    # potential outcomes
    Y1 = m.oc.11.1[G==2]
    Y0 = m.oc.11.0[G==2]
    #mean(m.oc.11.1) - mean(m.oc.11.0)
    #mean(Y1-Y0) 
    
    te = mean(Y1-Y0)  
    TE[i] = te
    IE[,i] = m.oc.11.1 - m.oc.11.0
    
    # update outcome BART means, m.Z, m.W
    m.Z.train = cbind(Z=Z, df[, !(names(df) %in% c('d','G','id', "s"))])
    y.train <- m.Z.train$Z
    cl.train <- m.Z.train$cluster
    x.train <- as.matrix(
      m.Z.train[, !(names(m.Z.train) %in% c("Z", "Y", "cluster"))]
    )
    if (stratum.model == "mxbart") {
      m.Z.sampler = quiet_mxbart(
        x.train  = x.train,
        y.train  = y.train,
        id.train = cl.train,
        x.test   = x.train , 
        ntree    = 200L,
        nskip    = 0L,
        ndpost   = 1L,
        keepevery= 1L
      )
      
      m.Z = m.Z.sampler$fhat.train.mean
    }
    else if (stratum.model == "LMM") {
      upd_Z <- update_Z_lmm(
        Z       = Z,
        X       = df[, c("X1","X2","X3","X4","X5")],
        cluster = df$cluster,
        beta_Z  = beta_Z,
        chi_Z   = chi_Z,
        phi_Z   = phi_Z,
        LambdaZ_inv = LambdaZ_inv,
        a_phiZ  = a_phiZ,
        b_phiZ  = b_phiZ
      )
      
      beta_Z <- upd_Z$beta_Z
      chi_Z  <- upd_Z$chi_Z
      phi_Z  <- upd_Z$phi_Z
      m.Z    <- upd_Z$m.Z
    }
    
    
    M.Z[,i] = m.Z
    m.W.train = cbind(W=W[G!=0], df[G!=0, !(names(df) %in% c('d','G','id', "s"))])
    m.W.test = df[G==0, !(names(df) %in% c('d','G','id', "s"))]
    # primary
    y.train <- m.W.train$W
    cl.train <- m.W.train$cluster
    x.train <- as.matrix(
      m.W.train[, !(names(m.W.train) %in% c("W", "Y", "cluster"))]
    )
    x.test <- as.matrix(
      m.W.test[, !(names(m.W.test) %in% c("W", "Y", "cluster"))]
    )
    if (stratum.model == "mxbart") {
      m.W.sampler = quiet_mxbart(
        x.train  = x.train,
        y.train  = y.train,
        id.train = cl.train,
        x.test    = x.test, 
        ntree    = 200L,
        nskip    = 0L,
        ndpost   = 1L,
        keepevery= 1L
      )
      
      m.W = rep(NA, N)
      m.W[G!=0] = m.W.sampler$fhat.train.mean
      m.W[G==0] = m.W.sampler$fhat.test.mean
    }
    else if (stratum.model == "LMM") {
      upd_W <- update_W_lmm(
        W       = W,
        X       = df[, c("X1","X2","X3","X4","X5")],
        cluster = df$cluster,
        G       = G,
        gamma_W = gamma_W,
        chi_W   = chi_W,
        phi_W   = phi_W,
        LambdaW_inv = LambdaW_inv,
        a_phiW  = a_phiW,
        b_phiW  = b_phiW
      )
      gamma_W <- upd_W$gamma_W
      chi_W   <- upd_W$chi_W
      phi_W   <- upd_W$phi_W
      m.W     <- upd_W$m.W
    }
    
    
    M.W[,i] = m.W
    
    # update G
    #G = rep(NA,N)
    G[(SL==1)&(D==1)] = 0 # D = 1, S(1) = 0
    G[(SL==0)&(D==0)] = 2 # D = 0, S(0) = 1
    # D = 0, S(0) = 0
    tgt.D0S0 = intersect(which(is.na(Y_hat)), which(D==0))
    #tgt.D0S0 <- which(D == 0 & SL == 1) 
    p00.Z = pnorm(m.Z[tgt.D0S0])
    p10.Z = (1-pnorm(m.Z[tgt.D0S0])) * pnorm(m.W[tgt.D0S0])
    G[tgt.D0S0] = rep(1,length(tgt.D0S0)) - rbinom(length(tgt.D0S0),1,p00.Z/(p00.Z+p10.Z))
    # D = 1, S(1) = 1
    tgt.D1S1 = intersect(which(!is.na(Y_hat)), which(D==1))
    #tgt.D1S1 <- which(D == 1 & SL == 0) 
    # Y_hat
    p10.W = pnorm(m.W[tgt.D1S1]) * dnorm(Y_hat[tgt.D1S1], m.oc.10.1[tgt.D1S1], sqrt(sigma2))
    p11.W = (1-pnorm(m.W[tgt.D1S1])) * dnorm(Y_hat[tgt.D1S1], m.oc.11.1[tgt.D1S1], sqrt(sigma2))
    G[tgt.D1S1] = rep(2,length(tgt.D1S1)) - rbinom(length(tgt.D1S1),1,p10.W/(p10.W+p11.W))
    GV[,i] = G
    GF[,i] = c(sum(G==0),sum(G==1),sum(G==2))/N
    
    # update Z & W
    Z = rep(NA,N)
    Z[G==0] = rtruncnorm(sum(G==0), a=0, mean=(m.Z[G==0]), sd=1)
    Z[G!=0] = rtruncnorm(sum(G!=0), b=0, mean=(m.Z[G!=0]), sd=1)
    W = rep(NA,N)
    if (sum(G==1) > 0) {
      W[G==1] = rtruncnorm(sum(G==1), a=0, mean=(m.W[G==1]), sd=1)
    }
    if (sum(G==2) > 0) {
      W[G==2] = rtruncnorm(sum(G==2), b=0, mean=(m.W[G==2]), sd=1)
    }
    W[G==0] = NA
    
    ## Missing update
    SL[(G==2)&(Missing == 1)] = 0  ## Always survivor, survival status(Event indicator) == 0
    SL[(G==1)&(D==1)&(Missing == 1)] = 0 ## Protected , Event == 0 under treatment 
    SL[(G==1)&(D==0)&(Missing == 1)] = 1 ## Protected , Event == 1 under control 
    SL[(G==0)&(Missing == 1)] = 1 ## Never survivor, Event == 1
    
    if (i%%10==0) {
      cat("\r", paste("sampling iteration", i, sep=" "))
      flush.console()
    }
    
  }   
  return(list(SIGMA=SIGMA, TE=TE, IE=IE, GV=GV, GF=GF,
              M.oc.11.1=M.oc.11.1, M.oc.11.0=M.oc.11.0, M.oc.10.1=M.oc.10.1,
              M.Z=M.Z, M.W=M.W))
}



impute_SL_bart <- function(df, covariate_names = NULL) {
  SL_obs <- with(df, ifelse(s == 1, 1L, ### survive
                            ifelse(s == 0, 0L, NA_integer_)))  ### died
  N <- nrow(df)
  
  if (is.null(covariate_names)) {
    exclude_vars <- c("id", "d", "Y", "G", "s", "cluster")
    covariate_names <- setdiff(names(df), exclude_vars)
  }
  covariate_names <- intersect(covariate_names, names(df))
  X_mat <- as.matrix(df[, covariate_names, drop = FALSE])
  
  train_idx   <- which(!is.na(SL_obs))
  predict_idx <- which(is.na(SL_obs))
  
  p_surv <- rep(NA_real_, N)
  SL_imputed <- SL_obs
  
  if (length(train_idx) <= 1) {
    stop("Observed SL too few to fit BART; need at least 2 observed survival statuses.")
  }
  
  x.train <- X_mat[train_idx, , drop = FALSE]
  x.test  <- if (length(predict_idx) > 0) X_mat[predict_idx, , drop = FALSE] else x.train
  
  bart_fit <- dbarts::bart(
    x.train = x.train,
    y.train = SL_obs[train_idx],
    x.test  = x.test,
    ntree   = 50L,
    nskip   = 50,
    ndpost  = 200,
    verbose = FALSE
  )
  
  if (!is.null(bart_fit$yhat.train)) {
    latent_train <- colMeans(bart_fit$yhat.train) 
    p_surv[train_idx] <- pnorm(latent_train)
  } else {
    stop("Expected bart_fit$yhat.train to exist.")
  }
  # test / missing part
  if (length(predict_idx) > 0) {
    if (!is.null(bart_fit$yhat.test)) {
      latent_test <- colMeans(bart_fit$yhat.test)
      p_surv[predict_idx] <- pnorm(latent_test)
    } else {
      stop("Expected bart_fit$yhat.test to exist for prediction indices.")
    }
  }
  
  if (length(predict_idx) > 0) {
    SL_imputed[predict_idx] <- rbinom(length(predict_idx), 1, p_surv[predict_idx])
  }
  
  list(SL = SL_imputed, p_surv = p_surv, bart_fit = bart_fit)
}

quiet_mxbart <- function(...) {
  res <- NULL
  invisible(
    capture.output(
      res <- mxBART::mxbart(...), 
      type = "output"
    )
  )
  res
}

update_lmm_block <- function(Y, X, cluster, G, D,
                             alpha11, alpha10, alpha01,
                             u, sigma2, tau2,
                             Lambda0_inv, a_sigma, b_sigma,
                             a_tau, b_tau) {
  N <- length(Y)
  I <- length(unique(cluster))
  X_mat <- as.matrix(X)  # N x p
  
  ## update alpha_11 (G=2, D=1)
  idx_11 <- which(G == 2 & D == 1 & !is.na(Y))
  if (length(idx_11) > 0) {
    X11 <- X_mat[idx_11, , drop = FALSE]
    y11 <- Y[idx_11] - u[cluster[idx_11]]
    XtX  <- crossprod(X11)              # p x p
    XtY  <- crossprod(X11, y11)         # p x 1
    V11  <- solve(XtX / sigma2 + Lambda0_inv)
    m11  <- V11 %*% (XtY / sigma2)
    alpha11 <- as.numeric(mvtnorm::rmvnorm(1, mean = m11, sigma = V11))
  }
  
  ## update alpha_10 (G=2, D=0)
  idx_10 <- which(G == 2 & D == 0 & !is.na(Y))
  if (length(idx_10) > 0) {
    X10 <- X_mat[idx_10, , drop = FALSE]
    y10 <- Y[idx_10] - u[cluster[idx_10]]
    XtX  <- crossprod(X10)
    XtY  <- crossprod(X10, y10)
    V10  <- solve(XtX / sigma2 + Lambda0_inv)
    m10  <- V10 %*% (XtY / sigma2)
    alpha10 <- as.numeric(mvtnorm::rmvnorm(1, mean = m10, sigma = V10))
  }
  
  ## update alpha_01 (G=1, D=1)
  idx_01 <- which(G == 1 & D == 1 & !is.na(Y))
  if (length(idx_01) > 0) {
    X01 <- X_mat[idx_01, , drop = FALSE]
    y01 <- Y[idx_01] - u[cluster[idx_01]]
    XtX  <- crossprod(X01)
    XtY  <- crossprod(X01, y01)
    V01  <- solve(XtX / sigma2 + Lambda0_inv)
    m01  <- V01 %*% (XtY / sigma2)
    alpha01 <- as.numeric(mvtnorm::rmvnorm(1, mean = m01, sigma = V01))
  }
  
  ## update cluster random effects u_i
  cl_levels <- sort(unique(cluster))
  for (kk in seq_along(cl_levels)) {
    i <- cl_levels[kk]
    idx_i <- which(cluster == i & !is.na(Y))
    if (length(idx_i) == 0) next
    
    mu_fixed <- numeric(length(idx_i))
    for (jj in seq_along(idx_i)) {
      j <- idx_i[jj]
      xj <- X_mat[j, ]
      if (G[j] == 2 && D[j] == 1) mu_fixed[jj] <- sum(xj * alpha11)
      if (G[j] == 2 && D[j] == 0) mu_fixed[jj] <- sum(xj * alpha10)
      if (G[j] == 1 && D[j] == 1) mu_fixed[jj] <- sum(xj * alpha01)
    }
    
    resid_i <- Y[idx_i] - mu_fixed
    n_i     <- length(idx_i)
    var_u   <- 1 / (n_i / sigma2 + 1 / tau2)
    mean_u  <- var_u * sum(resid_i) / sigma2
    u[i]    <- rnorm(1, mean = mean_u, sd = sqrt(var_u))
  }
  
  ## update sigma2
  mu_all <- numeric(N)
  for (j in 1:N) {
    if (is.na(Y[j])) next
    xj <- X_mat[j, ]
    if (G[j] == 2 && D[j] == 1) mu_all[j] <- sum(xj * alpha11) + u[cluster[j]]
    if (G[j] == 2 && D[j] == 0) mu_all[j] <- sum(xj * alpha10) + u[cluster[j]]
    if (G[j] == 1 && D[j] == 1) mu_all[j] <- sum(xj * alpha01) + u[cluster[j]]
  }
  resid_all <- Y[!is.na(Y)] - mu_all[!is.na(Y)]
  shape_sig <- a_sigma + length(resid_all) / 2
  rate_sig  <- b_sigma + sum(resid_all^2) / 2
  sigma2    <- 1 / rgamma(1, shape = shape_sig, rate = rate_sig)
  
  ## update tau2
  shape_tau <- a_tau + length(u) / 2
  rate_tau  <- b_tau + sum(u^2) / 2
  tau2      <- 1 / rgamma(1, shape = shape_tau, rate = rate_tau)
  
  list(
    alpha11 = alpha11,
    alpha10 = alpha10,
    alpha01 = alpha01,
    u       = u,
    sigma2  = sigma2,
    tau2    = tau2
  )
}

update_W_lmm <- function(W, X, cluster, G,
                         gamma_W, chi_W, phi_W,
                         LambdaW_inv, a_phiW, b_phiW) {
  # X: N x pW matrix (e.g. columns X1...X5)
  N <- length(W)
  X_mat <- as.matrix(X)
  
  ## update gamma_W using observations with G != 0
  idx_obs <- which(G != 0 & !is.na(W))
  if (length(idx_obs) > 0) {
    XW   <- X_mat[idx_obs, , drop = FALSE]
    W_t  <- W[idx_obs] - chi_W[cluster[idx_obs]]
    XtX  <- crossprod(XW)
    XtW  <- crossprod(XW, W_t)
    Vg   <- solve(XtX + LambdaW_inv)
    mg   <- Vg %*% XtW
    gamma_W <- as.numeric(mvtnorm::rmvnorm(1, mean = mg, sigma = Vg))
  }
  
  ## update cluster random effects chi_W
  cl_levels <- sort(unique(cluster))
  for (kk in seq_along(cl_levels)) {
    i <- cl_levels[kk]
    idx_i <- which(cluster == i & G != 0 & !is.na(W))
    if (length(idx_i) == 0) next
    
    Xi   <- X_mat[idx_i, , drop = FALSE]
    mui  <- as.numeric(Xi %*% gamma_W)
    resid_i <- W[idx_i] - mui
    n_i  <- length(idx_i)
    var_chi  <- 1 / (n_i + 1 / phi_W)  # residual var = 1
    mean_chi <- var_chi * sum(resid_i)
    chi_W[i] <- rnorm(1, mean_chi, sqrt(var_chi))
  }
  
  ## update phi_W
  shape_phi <- a_phiW + length(chi_W) / 2
  rate_phi  <- b_phiW + sum(chi_W^2) / 2
  phi_W     <- 1 / rgamma(1, shape = shape_phi, rate = rate_phi)
  
  ## compute m.W for all i
  m.W <- as.numeric(X_mat %*% gamma_W) + chi_W[cluster]
  
  list(
    gamma_W = gamma_W,
    chi_W   = chi_W,
    phi_W   = phi_W,
    m.W     = m.W
  )
}


update_Z_lmm <- function(Z, X, cluster,
                         beta_Z, chi_Z, phi_Z,
                         LambdaZ_inv, a_phiZ, b_phiZ) {
  N <- length(Z)
  X_mat <- as.matrix(X)
  
  ## update beta_Z  (Z ~ N(X beta_Z + chi_Z[cluster], 1))
  idx_obs <- which(!is.na(Z))
  if (length(idx_obs) > 0) {
    XZ   <- X_mat[idx_obs, , drop = FALSE]
    Z_t  <- Z[idx_obs] - chi_Z[cluster[idx_obs]]
    XtX  <- crossprod(XZ)
    XtZ  <- crossprod(XZ, Z_t)
    Vb   <- solve(XtX + LambdaZ_inv)
    mb   <- Vb %*% XtZ
    beta_Z <- as.numeric(mvtnorm::rmvnorm(1, mean = mb, sigma = Vb))
  }
  
  ## update cluster random effects chi_Z
  cl_levels <- sort(unique(cluster))
  for (kk in seq_along(cl_levels)) {
    i <- cl_levels[kk]
    idx_i <- which(cluster == i & !is.na(Z))
    if (length(idx_i) == 0) next
    
    Xi   <- X_mat[idx_i, , drop = FALSE]
    mui  <- as.numeric(Xi %*% beta_Z)
    resid_i <- Z[idx_i] - mui
    n_i  <- length(idx_i)
    var_chi  <- 1 / (n_i + 1 / phi_Z)   # residual var = 1
    mean_chi <- var_chi * sum(resid_i)
    chi_Z[i] <- rnorm(1, mean_chi, sqrt(var_chi))
  }
  
  ## update phi_Z
  shape_phi <- a_phiZ + length(chi_Z) / 2
  rate_phi  <- b_phiZ + sum(chi_Z^2) / 2
  phi_Z     <- 1 / rgamma(1, shape = shape_phi, rate = rate_phi)
  
  ## compute m.Z for all i
  m.Z <- as.numeric(X_mat %*% beta_Z) + chi_Z[cluster]
  
  list(
    beta_Z = beta_Z,
    chi_Z  = chi_Z,
    phi_Z  = phi_Z,
    m.Z    = m.Z
  )
}



