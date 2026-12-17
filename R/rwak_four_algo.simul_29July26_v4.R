# Wakeby Section 5.4 simulation, using the common engine in the companion file.
rwak_four_algo.simul <- function(path='.',n=c(100,150),nsim=1000,scenarios=NULL,
                                 sig.ed=.05,num_inits=5,dmin=.03,seed=20261212,
                                 outdir='sim_rwak_v4',trim=.02,wake.par=NULL,resume=TRUE,R=9L,rtrue=6L,mixp=.7) {
  engine <- new.env(parent=globalenv())
  sys.source(file.path(path,'four_algo.simul_29July26_v4.R'),engine)
  engine$.sim4_run(path,n,nsim,scenarios,sig.ed,num_inits,dmin,seed,outdir,'rwak',trim,wake.par,resume,R=R,rtrue=rtrue,mixp=mixp)
}
