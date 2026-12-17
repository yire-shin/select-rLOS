# V4: live replication progress for Windows PSOCK; V5 simulation engines.
# Source this file; no simulation runs automatically.
# V2: nsim is a cumulative target; increase it in the SAME output root.
# Use different output roots for pilot and production. Do not launch two
# controllers against the same root simultaneously.
.sim_parallel_task <- function(job, cfg) {
  t0 <- proc.time()[['elapsed']]
  folder <- file.path(cfg$outdir, job$model,
                      sprintf('n%d_par%02d', job$n, job$scenario))
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
  logcon <- file(file.path(folder, 'worker.log'), open='at')
  sink(logcon, type='output'); sink(logcon, type='message')
  on.exit({sink(type='message'); sink(type='output'); close(logcon)}, add=TRUE)
  options(warn=1)
  cat('\nSTART', job$model, job$n, job$scenario, format(Sys.time()), '\n')
  ans <- tryCatch({
    # Fixed RNG type, with replication seeds set inside V3.
    RNGkind('Mersenne-Twister', 'Inversion', 'Rejection')
    eng <- new.env(parent=globalenv())
    sys.source(file.path(cfg$path,'median_mode_engine.R'), eng)
    fn <- eng$.sim4_run
    args <- list(path=cfg$path, n=job$n, nsim=cfg$nsim,
                 scenarios=job$scenario, sig.ed=cfg$sig.ed,
                 num_inits=cfg$num_inits, dmin=cfg$dmin,
                 seed=if(job$model=='rk4d') cfg$seed.kap else cfg$seed.wak,
                 outdir=folder, trim=cfg$trim, resume=TRUE, model=job$model,
                 R=if(job$model=='rk4d') 6L else 5L, rtrue=3L, mixp=.4)
    # V3 checks the entire scenario config, including nsim. Permit only a
    # monotone increase of that field; V3 still checks all other fields and
    # source hashes before reading the replication checkpoint.
    cf <- file.path(folder,'config.rds')
    if(file.exists(cf)) {
      old <- readRDS(cf)
      if(length(old$nsim)!=1L || !is.finite(old$nsim) || old$nsim>cfg$nsim)
        stop('Cannot decrease scenario replication target')
      if(old$nsim<cfg$nsim) {
        if(!identical(old$model,job$model) || !identical(old$n,job$n) ||
           !identical(old$scenarios,job$scenario)) stop('Scenario config identity mismatch')
        ck <- file.path(folder,sprintf('n%d_par%02d.rds',job$n,job$scenario))
        if(file.exists(ck)) {
          saved <- readRDS(ck)
          if(length(saved$rows)!=length(saved$timing) || length(saved$rows)>old$nsim)
            stop('Inconsistent saved checkpoint; inspect before extending')
        }
        backup <- paste0(cf,'.before_',cfg$nsim)
        if(!file.exists(backup) && !file.copy(cf,backup)) stop('Cannot back up scenario config')
        old$nsim <- cfg$nsim
        tmp <- paste0(cf,'.tmp'); saveRDS(old,tmp)
        if(!file.copy(tmp,cf,overwrite=TRUE)) stop('Cannot update scenario config')
        unlink(tmp)
      }
    }
    z <- do.call(fn,args)
    stopifnot(nrow(z$replications)==2L*cfg$nsim,
              nrow(z$timing)==cfg$nsim, nrow(z$summary)==2L,
              !anyDuplicated(z$replications[c('rep','method')]))
    list(ok=TRUE, error='', summary=z$summary, timing=z$timing,
         failures=z$failures)
  }, error=function(e) list(ok=FALSE,error=conditionMessage(e)))
  ans$job <- job; ans$folder <- folder
  ans$elapsed <- unname(proc.time()[['elapsed']]-t0)
  cat('END', ans$ok, ans$error, ans$elapsed, 'seconds\n')
  ans
}

simul.mode.parallel <- function(path='.', n=c(50,150), nsim=100L,
                           kap.scenarios=c(1L,5L,9L), wak.scenarios=c(1L,3L,6L),
                           cores=3L, outdir='sim_median_mode_p04',
                           sig.ed=.05, num_inits=5L, dmin=.03, trim=.02,
                           seed.kap=20261212L, seed.wak=520261212L,
                           R=6L, rtrue=3L, mixp=.4) {
  whole <- function(x) is.numeric(x) && all(is.finite(x)) && all(x==floor(x))
  stopifnot(length(n)>0, whole(n), all(n>=2), !anyDuplicated(n),
            length(nsim)==1, whole(nsim), nsim>=1,
            length(cores)==1, whole(cores), cores>=1,
            whole(kap.scenarios), all(kap.scenarios %in% 1:9), !anyDuplicated(kap.scenarios),
            whole(wak.scenarios), all(wak.scenarios %in% 1:6), !anyDuplicated(wak.scenarios),
            length(kap.scenarios)+length(wak.scenarios)>0,
            length(seed.kap)==1, length(seed.wak)==1,
            whole(c(seed.kap,seed.wak)), all(c(seed.kap,seed.wak)>=0),
            all(c(seed.kap,seed.wak)<1e9), seed.kap!=seed.wak)
  stopifnot(length(R)==1L, whole(R), R>=2L, R<=100L,
            length(rtrue)==1L, whole(rtrue), rtrue>=1L, rtrue<=R-2L,
            length(mixp)==1L, is.finite(mixp), mixp>0, mixp<1)
  path <- normalizePath(path,winslash='/',mustWork=TRUE)
  stopifnot(R==6L, rtrue==3L, mixp==.4)
  ff <- c('median_mode_engine.R','simul_median_mode_3cores.R',
          'contam_rlosr_18July26_v3.R','source_rlos_v4.R')
  if(any(!file.exists(file.path(path,ff)))) stop('Missing V3 files: ',paste(ff[!file.exists(file.path(path,ff))],collapse=', '))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  outdir <- normalizePath(outdir,winslash='/',mustWork=TRUE)
  makejobs <- function(m,s) {
    if(!length(s)) return(NULL)
    expand.grid(model=m,n=as.integer(n),scenario=as.integer(s),stringsAsFactors=FALSE)
  }
  design <- rbind(makejobs('rk4d',kap.scenarios),makejobs('rwak',wak.scenarios))
  # Larger sample sizes first, interleave families via scenario ordering.
  design <- design[order(-design$n,design$scenario,design$model),,drop=FALSE]
  rownames(design)<-NULL
  jobs <- lapply(seq_len(nrow(design)),function(i) as.list(design[i,,drop=FALSE]))
  cfg <- list(path=path,outdir=outdir,nsim=as.integer(nsim),sig.ed=sig.ed,
              num_inits=as.integer(num_inits),dmin=dmin,trim=trim,
              seed.kap=as.integer(seed.kap),seed.wak=as.integer(seed.wak),
              R=as.integer(R),rtrue=as.integer(rtrue),mixp=mixp)
  # Guard against mixing incompatible runs at the root. cores may change on resume.
  rootconfig <- list(config=cfg,design=design,
                     sources=tools::md5sum(file.path(path,ff)))
  cf <- file.path(outdir,'parallel_config.rds')
  if(file.exists(cf)) {
    previous <- readRDS(cf)
    oldtarget <- previous$config$nsim
    if(length(oldtarget)!=1L || !is.finite(oldtarget) || oldtarget>cfg$nsim)
      stop('Cannot decrease replication target; use the same or a larger nsim')
    previous$config$nsim <- cfg$nsim
    if(!identical(previous,rootconfig)) stop('Output root has different settings; use a new outdir')
    if(oldtarget<cfg$nsim) {
      backup <- paste0(cf,'.before_',cfg$nsim)
      if(!file.exists(backup) && !file.copy(cf,backup)) stop('Cannot back up root config')
      tmp <- paste0(cf,'.tmp'); saveRDS(rootconfig,tmp)
      if(!file.copy(tmp,cf,overwrite=TRUE)) stop('Cannot update root config')
      unlink(tmp)
    }
  } else saveRDS(rootconfig,cf)
  write.csv(cbind(design,R=ifelse(design$model=='rk4d',6L,5L),rtrue=cfg$rtrue,mixp=cfg$mixp),file.path(outdir,'parallel_design.csv'),row.names=FALSE)
  workers <- min(as.integer(cores),length(jobs))
  # Child processes inherit thread limits. Restore controller environment on exit.
  vars <- c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS')
  old <- Sys.getenv(vars,unset=NA_character_)
  on.exit({for(i in seq_along(vars)) if(is.na(old[i])) Sys.unsetenv(vars[i]) else do.call(Sys.setenv,setNames(list(old[i]),vars[i]))},add=TRUE)
  do.call(Sys.setenv,setNames(as.list(rep('1',length(vars))),vars))
  t0 <- proc.time()[['elapsed']]
  cat('Starting',nrow(design),'scenarios;',workers,'workers;',nsim,'replications each\n')
  cl <- parallel::makePSOCKcluster(workers,outfile=file.path(outdir,'cluster.log'))
  on.exit(parallel::stopCluster(cl),add=TRUE)
  # Set worker library locations to match the controller.
  parallel::clusterCall(cl,function(p) {.libPaths(p); NULL},.libPaths())
  # Dynamic scheduling, as in parLapplyLB, with live progress polling.
  # PSOCK worker stdout is still logged, so this also works when Windows
  # does not forward child-process stdout to the interactive R console.
  progress.files <- vapply(jobs,function(j) file.path(outdir,j$model,
      sprintf('n%d_par%02d',j$n,j$scenario),'progress.log'),character(1))
  seen <- vapply(progress.files,function(f) if(file.exists(f))
      length(readLines(f,warn=FALSE)) else 0L,integer(1))
  report <- function() {
    for(i in seq_along(progress.files)) {
      f <- progress.files[i]
      if(!file.exists(f)) next
      lines <- readLines(f,warn=FALSE)
      if(length(lines)>seen[i]) {
        for(line in lines[seq.int(seen[i]+1L,length(lines))]) cat(line,'\n',sep='')
        seen[i] <<- length(lines)
      }
    }
    flush.console()
  }
  ans <- vector('list',length(jobs))
  active <- rep(FALSE,workers)
  nextjob <- 1L
  submit <- function(w,j) {
    parallel:::sendCall(cl[[w]],.sim_parallel_task,list(jobs[[j]],cfg),tag=j)
    active[w] <<- TRUE
  }
  for(w in seq_len(workers)) {submit(w,nextjob); nextjob <- nextjob+1L}
  while(any(active)) {
    report()
    ids <- which(active)
    ready <- socketSelect(lapply(ids,function(w) cl[[w]]$con),timeout=1)
    if(any(ready)) {
      # recvOneResult identifies the actual worker and returns the job tag.
      result <- parallel:::recvOneResult(cl)
      if(inherits(result$value,'try-error')) stop(as.character(result$value))
      ans[[result$tag]] <- result$value
      w <- result$node
      active[w] <- FALSE
      if(nextjob<=length(jobs)) {submit(w,nextjob); nextjob <- nextjob+1L}
    }
  }
  report()
  wall <- unname(proc.time()[['elapsed']]-t0)
  stat <- do.call(rbind,lapply(ans,function(a) data.frame(
    model=a$job$model,n=a$job$n,scenario=a$job$scenario,ok=a$ok,
    elapsed=a$elapsed,error=a$error,folder=a$folder,stringsAsFactors=FALSE)))
  write.csv(stat,file.path(outdir,'task_status.csv'),row.names=FALSE)
  good <- Filter(function(a) isTRUE(a$ok),ans)
  combine <- function(key) {
    if(!length(good)) return(data.frame())
    d <- do.call(rbind,lapply(good,function(a) {
      v <- a[[key]]; v$model <- rep(a$job$model,nrow(v)); v
    }))
    rownames(d)<-NULL; d
  }
  summ <- combine('summary'); timing <- combine('timing'); failures <- combine('failures')
  write.csv(summ,file.path(outdir,'summary.csv'),row.names=FALSE)
  write.csv(timing,file.path(outdir,'timing.csv'),row.names=FALSE)
  write.csv(failures,file.path(outdir,'failures.csv'),row.names=FALSE)
  # Read per-task raw results after workers complete; avoid transferring them over sockets.
  reps <- if(length(good)) do.call(rbind,lapply(good,function(a) {
    d <- read.csv(file.path(a$folder,'replications.csv'),stringsAsFactors=FALSE)
    d$model <- rep(a$job$model,nrow(d)); d
  })) else data.frame()
  write.csv(reps,file.path(outdir,'replications.csv'),row.names=FALSE)
  if(nrow(reps)) {
    a <- reps[reps$method=='med_r',c('model','n','scenario','rep','r','valid','n.modes')]
    b <- reps[reps$method=='mode_r',c('model','n','scenario','rep','r','valid')]
    z <- merge(a,b,by=c('model','n','scenario','rep'),suffixes=c('.median','.mode'))
    z$both.valid <- z$valid.median & z$valid.mode
    z$different <- ifelse(z$both.valid,z$r.median!=z$r.mode,NA)
    write.csv(z,file.path(outdir,'paired_orders.csv'),row.names=FALSE)
  }
  # Projection to all 15 scenarios at each requested sample size, based on
  # per-replication elapsed times, not accumulated checkpoint/task times.
  projection <- data.frame()
  if(nrow(timing)) {
    projection <- aggregate(seconds~model+n,timing,mean)
    names(projection)[3]<-'seconds.per.rep'
    projection$full.scenarios <- ifelse(projection$model=='rk4d',9L,6L)
    projection$full.worker.hours <- projection$seconds.per.rep*projection$full.scenarios*1000/3600
    # Assumed 85% efficiency; pilot timings measured with concurrent workers.
    # Thus this is worker-time / workers (with an extra scheduling allowance),
    # NOT a measured single-core speedup.
    projection$full.parallel.hours <- projection$full.worker.hours/(workers*.85)
    projection$selected.scenarios <- ifelse(projection$model=='rk4d',length(kap.scenarios),length(wak.scenarios))
    projection$target.parallel.hours <- projection$seconds.per.rep*projection$selected.scenarios*nsim/(3600*workers*.85)
  }
  write.csv(projection,file.path(outdir,'projection.csv'),row.names=FALSE)
  cat('Completed',sum(stat$ok),'/',nrow(stat),'scenarios; wall seconds:',round(wall,1),'\n')
  if(any(!stat$ok)) warning('Some scenario jobs failed; inspect task_status.csv and worker.log; rerun same command to resume')
  invisible(list(summary=summ,replications=reps,failures=failures,timing=timing,
                 tasks=stat,projection=projection,wall.seconds=wall,cores=workers,
                 all.completed=all(stat$ok)))
}
