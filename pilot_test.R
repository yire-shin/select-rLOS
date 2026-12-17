# UV17 reproducibility pilot. Run from the extracted repository root.
# Optional: Sys.setenv(RLOS_PILOT_MODE='all') before source() for 2 simulations.
# Modes: quick (syntax + saved results + tables/heatmaps), pohang (default: quick + Pohang), all (+ small simulation).
(function() {
  mode <- Sys.getenv('RLOS_PILOT_MODE', 'pohang')
  stopifnot(mode %in% c('quick','pohang','all'))
  root <- normalizePath('.', winslash='/', mustWork=TRUE)
  required <- c('R','scripts','data','reference-results')
  if (!all(dir.exists(required))) stop('Set working directory to the extracted UV17 repository root first.')
  dir.create('pilot_results', showWarnings=FALSE)
  work <- tempfile('pilot_', tmpdir=normalizePath('pilot_results',winslash='/'))
  dir.create(work)
  if (!all(file.copy(required, work, recursive=TRUE))) stop('Could not copy pilot inputs.')
  dir.create(file.path(work,'logs'))
  old <- setwd(work); on.exit(setwd(old), add=TRUE)
  rscript <- file.path(R.home('bin'), if (.Platform$OS.type=='windows') 'Rscript.exe' else 'Rscript')
  stopifnot(file.exists(rscript))
  pkgs <- c('lmomco','eva','Rsolnp','numDeriv','EnvStats')
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  writeLines(c(capture.output(sessionInfo()),'',paste('Missing packages:',paste(missing,collapse=', '))), 'logs/sessionInfo.txt')
  if(length(missing)) message('Missing packages: ',paste(missing,collapse=', '),'. Fitting steps may fail. No packages installed automatically.')
  report <- data.frame(step=character(),status=character(),seconds=numeric(),detail=character())
  run <- function(name, script, verify=function() TRUE) {
    logfile <- file.path('logs',paste0(name,'.log'))
    cat('\nStarting: ',name,'\n',sep=''); flush.console()
    t <- proc.time()[['elapsed']]
    result <- tryCatch({
      status <- suppressWarnings(system2(rscript,c('--vanilla',shQuote(script)),stdout=logfile,stderr=logfile))
      if(!identical(as.integer(status),0L)) stop('Rscript exit code ',status)
      if(!isTRUE(verify())) stop('Expected output check failed')
      'OK'
    }, error=function(e) conditionMessage(e))
    elapsed <- round(proc.time()[['elapsed']]-t,2)
    report <<- rbind(report,data.frame(step=name,status=if(result=='OK') 'PASS' else 'FAIL',seconds=elapsed,detail=result))
    write.csv(report,'pilot_status.csv',row.names=FALSE)
    cat(name,': ',result,' (',elapsed,' seconds)\n',sep=''); flush.console()
  }
  run('01_check_code','scripts/check_code.R')
  run('02_reference_results','scripts/verify_reference_results.R')
  run('03_heatmaps','scripts/render_simulation.R',function() length(list.files('results/figures',pattern='[.]png$'))==8L)
  run('04_tables','scripts/render_tables.R',function() length(list.files('results/tables',pattern='[.]tex$'))==6L)
  if(mode!='quick') {
    run('05_pohang_selection','scripts/run_pohang.R',function() {
      z <- read.csv('results/pohang/selections.csv'); stopifnot(nrow(z)==4L,all(is.finite(z$r))); print(z); TRUE
    })
    run('06_pohang_figures','scripts/render_pohang_figures.R',function() {
      stopifnot(all(file.exists(file.path('results/figures',c('qq_pohang.png','fig_proflike.png')))))
      z <- read.csv('results/figures/pohang_profile_results.csv'); stopifnot(nrow(z)==2L,all(is.finite(z$return_level)),all(is.finite(z$lower)),all(is.finite(z$upper)),all(z$lower<z$return_level),all(z$return_level<z$upper))
      ref <- read.csv('reference-results/pohang_fixed_h_verified.csv')
      target <- data.frame(method=ref$method,target_RL=ref$return_level,target_lower=ref$lower,target_upper=ref$upper)
      j <- match(target$method,z$method); stopifnot(!anyNA(j))
      out <- cbind(target,actual_RL=z$return_level[j],actual_lower=z$lower[j],actual_upper=z$upper[j]); out$diff_RL <- out$actual_RL-out$target_RL; out$diff_lower <- out$actual_lower-out$target_lower; out$diff_upper <- out$actual_upper-out$target_upper
      write.csv(out,'pohang_comparison.csv',row.names=FALSE); print(out)
      # Allow small platform-dependent floating-point differences.
      jj <- match(ref$method,z$method)
      stopifnot(all(z$failed[jj]==0L), all(abs(out$diff_RL)<0.01), all(abs(out$diff_lower)<0.01), all(abs(out$diff_upper)<0.01), all(abs(z$se_mu[jj]-ref$se_mu)<0.001), all(abs(z$se_sigma[jj]-ref$se_sigma)<0.001), all(abs(z$se_k[jj]-ref$se_k)<0.0001), all(abs(z$AIC[jj]-ref$AIC)<0.01))
      TRUE
    })
  }
  if(mode=='all') {
    writeLines(c("source('R/simul_parallel_3cores_v2.R')", "z <- simul.parallel(path='R',n=50L,nsim=2L,kap.scenarios=1L,wak.scenarios=1L,cores=1L,outdir='results/pilot_simulation',sig.ed=.05,num_inits=5L)", "stopifnot(isTRUE(z$all.completed),nrow(z$tasks)==2L,nrow(z$summary)==10L,all(z$summary$N==2L))"),'scripts/pilot_small_simulation.R')
    run('07_small_simulation','scripts/pilot_small_simulation.R')
  }
  print(report,row.names=FALSE)
  cat('\nPilot output folder:\n',normalizePath('.',winslash='/'),'\nSend pilot_status.csv, logs/, and results/ (or the entire pilot folder).\nPASS includes the fixed-h Pohang numerical tolerance check when run; it does not certify full historical Monte Carlo reruns.\n',sep='')
})()
