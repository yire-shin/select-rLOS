# Run from repository root: Rscript scripts/run_baseline.R
source("R/simul_parallel_3cores_v2.R")
simul.parallel(path="R", n=c(50,100,150), nsim=200L, cores=3L,
  outdir="results/baseline", sig.ed=.05, num_inits=5L,
  seed.kap=20261211L, seed.wak=520261211L)
writeLines(capture.output(sessionInfo()), "results/baseline/sessionInfo.txt")
