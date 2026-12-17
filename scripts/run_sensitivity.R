# Candidate production driver; verify original run manifests before claiming exact replication.
source("R/simul_parallel_3cores_v4.R")
for (pp in c(.4,.7)) {
  simul.parallel(path="R", n=c(50,150), nsim=100L, cores=3L,
    outdir=sprintf("results/sensitivity_r6_p%02d",round(10*pp)),
    R=9L,rtrue=6L,mixp=pp)
}
simul.parallel(path="R",n=c(50,150),nsim=100L,cores=3L,
  kap.scenarios=c(1L,5L,9L),wak.scenarios=integer(0),
  outdir="results/sensitivity_r3_p07_rk4d",R=6L,rtrue=3L,mixp=.7)
simul.parallel(path="R",n=c(50,150),nsim=100L,cores=3L,
  kap.scenarios=integer(0),wak.scenarios=c(1L,3L,6L),
  outdir="results/sensitivity_r3_p07_wakeby",R=5L,rtrue=3L,mixp=.7)
