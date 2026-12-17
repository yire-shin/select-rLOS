source("R/simul_median_mode_3cores.R")
simul.mode.parallel(path="R", n=c(50,150),nsim=100L,cores=3L,
  R=6L,rtrue=3L,mixp=.4,outdir="results/median_mode")
