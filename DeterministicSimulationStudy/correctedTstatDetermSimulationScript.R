## script to loop through all simulation combinations
library(geex)

# set parameter options
Cor.structure = c("Observed(ish)", "X to C greater", "C to X greater", "Increasing", "Decreasing")
Gamma = c(0, 1, 2, 25)
X.hypothesis = c("x1", "x2", "x3", "A", "NULL")
X.direct.effect = c(0.1)
C.pathway = c("c1", "c2", "c3", "All", "None")
C.direct.effect = c(0.05, 0.1, 0.2, 0.5)
Sample.size = 1000

setwd("Documents/PhD/SLCMAwork/SimulationStudy/SimStudyQ2/FullSimulation/")

################################# functions ####################################

# function to simulate x and c for a given gamma
sim_xc = function(cov.matrix, gamma, sample.size = 100){
  
  n = sample.size
  
  Z <- matrix(rnorm(n*dim(cov.matrix)[1]), nrow=n)
  # Ensure these data are standardised and uncorrelated
  Z <- scale(Z)
  Z <- scale(Z)
  chol_decomp1 <- chol(var(Z))
  Z <-  Z %*% solve(chol_decomp1)
  
  # Generate data with the desired covariance structure
  chol_decomp2 <- chol(cov.matrix)
  gendata <- Z %*% chol_decomp2
  
  # Extract exposures and covariates
  X <- gendata[,c(1,3,5)]
  C <- gendata[,c(2,4,6)]
  
  # Generate new data with different correlation structure
  pred <- X %*% solve(t(X) %*% X) %*% t(X) %*% C # how does R read matrix multiplication?
  res <- C - pred
  chol_decomp3 <- chol(var(C))
  gamma_comb <- gamma * pred + res
  chol_decomp4 <- chol(var(gamma_comb))
  newC <- gamma_comb %*% solve(chol_decomp4) %*% chol_decomp3
  newdata <- cbind(X,newC)
  newdata <- newdata[,c(1,4,2,5,3,6)] # reorder columns to (x1,c1,x2,c2,x3,c3)
  
  return(data.frame(newdata))
}

# function to simulate outcome variable
# variable c.scale is NOT acting as a scale - is acting as c direct effect size - update variable names throughout!
simulate_outcome = function(xcdata, x.hypo = c(0,0,0,0,1), x.es, c.hypo = c(0,0,0,0,1), c.scale = 1){
  
  beta_x1 = x.hypo[1]*x.es + x.hypo[4]*x.es*(1/3)
  beta_x2 = x.hypo[2]*x.es + x.hypo[4]*x.es*(1/3)
  beta_x3 = x.hypo[3]*x.es + x.hypo[4]*x.es*(1/3)
  
  beta_c1 = c.hypo[1]*c.scale + c.hypo[4]*c.scale*(1/3)
  beta_c2 = c.hypo[2]*c.scale + c.hypo[4]*c.scale*(1/3)
  beta_c3 = c.hypo[3]*c.scale + c.hypo[4]*c.scale*(1/3)
  
  xcdata$y = beta_x1*xcdata$x1 + beta_x2*xcdata$x2 + beta_x3*xcdata$x3 + beta_c1*xcdata$c1 + beta_c2*xcdata$c2 + beta_c3*xcdata$c3
  
  return(xcdata)
}

# regular slcma
reg_SLCMA = function(slcma_df){
  
  e1 <- lm(y~x1, data=slcma_df)$coef[2]
  e2 <- lm(y~x2, data=slcma_df)$coef[2]
  e3 <- lm(y~x3, data=slcma_df)$coef[2]
  eA <- lm(y~I(x1+x2+x3), data=slcma_df)$coef[2]
  
  s1 <- e1 * sd(slcma_df$x1)
  s2 <- e2 * sd(slcma_df$x2)
  s3 <- e3 * sd(slcma_df$x3)
  sA <- eA * sd(slcma_df$x1+slcma_df$x2+slcma_df$x3)
  
  return(list(effects = c(e1, e2, e3, eA), standardised = c(s1, s2, s3, sA)))
}

# estimating functions
estFUN <- function(data) {
  
  function(theta) {
    
    # residualisation
    alpha10 <- theta[1]
    alpha11 <- theta[2]
    
    alpha20 <- theta[3]
    alpha21 <- theta[4]
    alpha22 <- theta[5]
    alpha23 <- theta[6]
    
    alpha30 <- theta[7]
    alpha31 <- theta[8]
    alpha32 <- theta[9]
    alpha33 <- theta[10]
    alpha34 <- theta[11]
    alpha35 <- theta[12]
    
    r1 <- data$c1 - alpha10 - alpha11 * data$x1
    
    r2 <- data$c2 - alpha20 - alpha21 * data$x1 -
      alpha22 * data$x2 - alpha23 * data$c1
    
    r3 <- data$c3 - alpha30 - alpha31 * data$x1 -
      alpha32 * data$x2 - alpha33 * data$x3 -
      alpha34 * data$c1 - alpha35 * data$c2
    
    # FWL
    gamma10 <- theta[13]
    gamma11 <- theta[14]
    gamma12 <- theta[15]
    gamma13 <- theta[16]
    
    gamma20 <- theta[17]
    gamma21 <- theta[18]
    gamma22 <- theta[19]
    gamma23 <- theta[20]
    
    gamma30 <- theta[21]
    gamma31 <- theta[22]
    gamma32 <- theta[23]
    gamma33 <- theta[24]
    
    gammaA0 <- theta[25]
    gammaA1 <- theta[26]
    gammaA2 <- theta[27]
    gammaA3 <- theta[28]
    
    delta0 <- theta[29]
    delta1 <- theta[30]
    delta2 <- theta[31]
    delta3 <- theta[32]
    
    tx1 <- data$x1 - gamma10 -
      gamma11 * r1 - gamma12 * r2 - gamma13 * r3
    
    tx2 <- data$x2 - gamma20 -
      gamma21 * r1 - gamma22 * r2 - gamma23 * r3
    
    tx3 <- data$x3 - gamma30 -
      gamma31 * r1 - gamma32 * r2 - gamma33 * r3
    
    txA <- (data$x1 + data$x2 + data$x3) - gammaA0 -
      gammaA1 * r1 - gammaA2 * r2 - gammaA3 * r3
    
    y_res <- data$y - delta0 -
      delta1 * r1 - delta2 * r2 - delta3 * r3
    
    # regressions
    eta1 <- theta[33]
    beta1 <- theta[34]
    
    eta2 <- theta[35]
    beta2 <- theta[36]
    
    eta3 <- theta[37]
    beta3 <- theta[38]
    
    etaA <- theta[39]
    betaA <- theta[40]
    
    eps1 <- y_res - eta1 - beta1 * tx1
    eps2 <- y_res - eta2 - beta2 * tx2
    eps3 <- y_res - eta3 - beta3 * tx3
    epsA <- y_res - etaA - betaA * txA
    
    # stack equations
    c(
      # residualisation
      r1,
      data$x1 * r1,
      
      r2,
      data$x1 * r2,
      data$x2 * r2,
      data$c1 * r2,
      
      r3,
      data$x1 * r3,
      data$x2 * r3,
      data$x3 * r3,
      data$c1 * r3,
      data$c2 * r3,
      
      # FWL
      tx1,
      r1 * tx1,
      r2 * tx1,
      r3 * tx1,
      
      tx2,
      r1 * tx2,
      r2 * tx2,
      r3 * tx2,
      
      tx3,
      r1 * tx3,
      r2 * tx3,
      r3 * tx3,
      
      txA,
      r1 * txA,
      r2 * txA,
      r3 * txA,
      
      y_res,
      r1 * y_res,
      r2 * y_res,
      r3 * y_res,
      
      # regressions
      eps1,
      tx1 * eps1,
      
      eps2,
      tx2 * eps2,
      
      eps3,
      tx3 * eps3,
      
      epsA,
      txA * epsA
    )
  }
}

# direct and mediated effects slcma
dm_SLCMA = function(data){
  
  # residualisation
  m1 = lm(c1 ~ x1, data=data)
  data$r1 = resid(m1)
  
  m2 = lm(c2 ~ x1 + x2 + c1, data=data)
  data$r2 = resid(m2)
  
  m3 = lm(c3 ~ x1 + x2 + x3 + c1 + c2, data=data)
  data$r3 = resid(m3)
  
  # FWL
  m4 = lm(x1 ~ r1 + r2 + r3, data=data)
  data$tx1 = resid(m4)
  
  m5 = lm(x2 ~ r1 + r2 + r3, data=data)
  data$tx2 = resid(m5)
  
  m6 = lm(x3 ~ r1 + r2 + r3, data=data)
  data$tx3 = resid(m6)
  
  m7 = lm(I(x1 + x2 + x3) ~ r1 + r2 + r3, data=data)
  data$txA = resid(m7)
  
  m8 = lm(y ~ r1 + r2 + r3, data=data)
  data$y_res = resid(m8)
  
  # Regressions
  m9 <- lm(y_res ~ tx1, data = data)
  m10 <- lm(y_res ~ tx2, data = data)
  m11 <- lm(y_res ~ tx3, data = data)
  m12 <- lm(y_res ~ txA, data = data)
  
  # Starting values for geex
  start <- c(
    coef(m1),
    coef(m2),
    coef(m3),
    coef(m4),
    coef(m5),
    coef(m6),
    coef(m7),
    coef(m8),
    coef(m9),
    coef(m10),
    coef(m11),
    coef(m12)
  )
  
  results <- m_estimate(
    estFUN = estFUN,
    data = data,
    root_control = setup_root_control(
      start = start
    )
  )
  
  sw.coefs = results@estimates[c(34,36,38,40)]
  n <- length(data$y_res)
  p <- 4 # number of xhypos
  d <- n - 4 -3 # 327: 336 - 5 xhypos - 4 covariates
  
  # obtain corrected t-statistics, "t_obs"
  t_obs = sw.coefs / sqrt(diag(vcov(results)[c(34,36,38,40),c(34,36,38,40)]))

  
  # out will be coefficients and t-statistics
  return(list(effects = sw.coefs, standardised = t_obs))
}

# can loop through this
full_sim_function = function(cov.matrix, gamma, sample.size, x.hypo = c(0,0,0,0,1), x.es, c.hypo = c(0,0,0,0,1), c.scale = 1){
  
  # sim exposure-covariate data
  xcdata = sim_xc(cov.matrix, gamma, sample.size)
  colnames(xcdata) = c("x1", "c1", "x2", "c2", "x3", "c3")
  
  # simulate outcome
  out.data = simulate_outcome(xcdata, x.hypo, x.es, c.hypo, c.scale)
  
  # covariance matrix
  #cov.matrix.fsim = cov(out.data)
  
  # run SLCMAs
  reg.list = reg_SLCMA(out.data)
  dm.list = dm_SLCMA(out.data)
  
  # SLCMA effects table
  effects.table = t(data.frame(
    regular = unname(reg.list$effects[1:4]),
    dm = unname(dm.list$effects[1:4])#,
  ))
  colnames(effects.table) = c("x1", "x2", "x3", "A")
  
  # SLCMA standardised table
  standardised.table = t(data.frame(
    regular = unname(reg.list$standardised[1:4]),
    dm = unname(dm.list$standardised[1:4])#,
  ))
  colnames(standardised.table) = c("x1", "x2", "x3", "A")
  
  
  return(list(effect.estimates = effects.table, selection = standardised.table))
}

# reads in covariance matrix for each structure
read_cov = function(cor.structure){
  # read in covariance matrix
  if(cor.structure == "Observed(ish)"){
    cov.matrix = read.csv("adj.obs.cov.matrix.csv", row.names = 1)
  }
  if(cor.structure == "X to C greater"){
    cov.matrix = read.csv("XgC.cov.matrix.csv", row.names = 1)
  }
  if(cor.structure == "C to X greater"){
    cov.matrix = read.csv("CgX.cov.matrix.csv", row.names = 1)
  }
  if(cor.structure == "Increasing"){
    cov.matrix = read.csv("Inc.cov.matrix.csv", row.names = 1)
  }
  if(cor.structure == "Decreasing"){
    cov.matrix = read.csv("Dec.cov.matrix.csv", row.names = 1)
  }
  
  return(cov.matrix)
}

# set up x.hypo
set_x.hypo = function(x.hypothesis){
  
  if(x.hypothesis == "x1"){
    x.hypo = c(1,0,0,0,0)
  }else{
    if(x.hypothesis == "x2"){
      x.hypo = c(0,1,0,0,0)
    }else{
      if(x.hypothesis == "x3"){
        x.hypo = c(0,0,1,0,0)
      }else{
        if(x.hypothesis == "A"){
          x.hypo = c(0,0,0,1,0)
        }else{
          x.hypo = c(0,0,0,0,1)
        }
      }
    }
  }
  
  return(x.hypo)
}

# set up c.hypo
set_c.hypo = function(c.pathway){
  
  if(c.pathway == "c1"){
    c.hypo = c(1,0,0,0,0)
  }else{
    if(c.pathway == "c2"){
      c.hypo = c(0,1,0,0,0)
    }else{
      if(c.pathway == "c3"){
        c.hypo = c(0,0,1,0,0)
      }else{
        if(c.pathway == "All"){
          c.hypo = c(0,0,0,1,0)
        }else{
          c.hypo = c(0,0,0,0,1)
        }
      }
    }
  }
  
  return(c.hypo)
}

################################# loops ########################################

# make empty output dataframe
out.df = data.frame(
  cor.structure = character(),
  x.hypothesis = character(),
  x.direct.effect = numeric(),
  c.pathway = character(),
  c.direct.effect = numeric(),
  gamma = numeric(),
  sample.size = numeric(),
  agree = character(),
  reg.choice = character(),
  dm.choice = character(),
  reg.sta.x1 = numeric(),
  reg.sta.x2 = numeric(),
  reg.sta.x3 = numeric(),
  reg.sta.A = numeric(),
  dm.sta.x1 = numeric(),
  dm.sta.x2 = numeric(),
  dm.sta.x3 = numeric(),
  dm.sta.A = numeric(),
  reg.estimate.x1 = numeric(),
  reg.estimate.x2 = numeric(),
  reg.estimate.x3 = numeric(),
  reg.estimate.A = numeric(),
  dm.estimate.x1 = numeric(),
  dm.estimate.x2 = numeric(),
  dm.estimate.x3 = numeric(),
  dm.estimate.A = numeric()
)

# top level cor structure
for(strct in Cor.structure){
  
  # read in required cov matrix
  cov.matrix = read_cov(strct)
  
  # next level x.hypo
  for(item in X.hypothesis){
    x.hypo = set_x.hypo(item)
    
    # check progress
    print(paste0(strct, "    -    ", item))
    
    # next level x effect size (only one level)
    for(x.effect in X.direct.effect){
      
        # next level c.hypo
      for(jtem in C.pathway){
        c.hypo = set_c.hypo(jtem)
        
        # next level c.direct.effect
        for(c.effect in C.direct.effect){
          
          # last level gamma
          for(gtem in Gamma){
            
            # run full sim function
            sim.out = full_sim_function(cov.matrix, gtem, Sample.size, x.hypo, x.effect, c.hypo, c.effect)
            
            # get selections
            choices = colnames(sim.out$selection)[max.col(sim.out$selection**2,ties.method="first")]
            
            
            # make output row
            out.df[nrow(out.df) + 1,] = c(strct, item, x.effect, jtem, c.effect, gtem, Sample.size,
                                          ifelse(choices[1] == choices[2], "yes", "no"),
                                          choices[1], choices[2],
                                          sim.out$selection[1,1], sim.out$selection[1,2], sim.out$selection[1,3], sim.out$selection[1,4],
                                          sim.out$selection[2,1], sim.out$selection[2,2], sim.out$selection[2,3], sim.out$selection[2,4],
                                          sim.out$effect.estimates[1,1], sim.out$effect.estimates[1,2], sim.out$effect.estimates[1,3], sim.out$effect.estimates[1,4],
                                          sim.out$effect.estimates[2,1], sim.out$effect.estimates[2,2], sim.out$effect.estimates[2,3], sim.out$effect.estimates[2,4]
                                          
                                          )
            
          }
        }
      }
    }
  }
}

write.csv(out.df, file = "tstat.corrected.out.df.csv", row.names = F)

out.df[out.df$agree == "no" & out.df$gamma != 25 & out.df$x.hypothesis != "NULL",1:10]

