# End-to-end comparison of supplied original and revised batch implementations.
# Explicitly load source_rlos_v4.R from path. No fitting code is modified.
benchmark.rlos <- function(xdat=NULL,path='.',reps=10L,n=50L,R=10L,
                           k=-.25,h=-.5,sig.ed=.10,num_inits=5L,
                           retry.inits=0L,seed=20261211L,
                           outdir=file.path(path,'benchmark_pohang_final'),verbose=TRUE) {
  stopifnot(length(reps)==1L,is.finite(reps),reps>=1,reps==floor(reps),
            length(sig.ed)==1L,is.finite(sig.ed),sig.ed>0,sig.ed<1)
  if(!is.null(xdat)) {
    xdat <- as.matrix(xdat)
    stopifnot(is.numeric(xdat),nrow(xdat)>=2,ncol(xdat)>=2,all(is.finite(xdat)))
    n <- nrow(xdat); R <- ncol(xdat)
  }
  path <- normalizePath(path,winslash='/',mustWork=TRUE)
  loader <- new.env(parent=globalenv())
  sys.source(file.path(path,'source_rlos_v4.R'),loader)
  envs <- list(original=loader$rlos.source(path,'original'),revised=loader$rlos.source(path,'revised'))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  rows <- list(); saved <- list(); j <- 0L
  audits <- list(); cells <- list()
  time.call <- function(fun) {
    w <- character(); err <- ''; t <- proc.time()[['elapsed']]
    value <- tryCatch(withCallingHandlers(fun(),warning=function(c) {
      w <<- c(w,conditionMessage(c)); invokeRestart('muffleWarning')
    }),error=function(c) {err <<- conditionMessage(c); NULL})
    if(is.null(value) && !nzchar(err)) err <- 'Function returned NULL'
    list(value=value,seconds=unname(proc.time()[['elapsed']]-t),warnings=w,error=err)
  }
  field <- function(z,nm) if(length(z[[nm]])==1L) z[[nm]] else NA
  add <- function(i,v,stage,res,b=NULL) {
    z <- res$value; j <<- j+1L
    m <- field(z,'mstar'); r <- field(z,'rstar'); theta <- rep(NA_real_,4)
    aic <- NA_real_; model <- NA_character_
    if(!is.null(b)&&is.finite(m)&&is.finite(r)&&m>=1&&m<=length(b$redtest)) {
      tt <- b$redtest[[m]]; ii <- match(r,tt[,1]);
      if(!is.na(ii)) {theta <- as.numeric(unlist(tt[ii,c(4:6,10)],use.names=FALSE)); aic <- as.numeric(tt[ii,11])}
      model <- if(m<=6) c('rglo','rggd','rgev','rk4d','rld','rgd')[m] else 'rk3d'
    }
    selected.status <- NA_character_; estimation <- NA_character_; selected.valid <- NA
    h.fixed <- NA_real_
    if(!is.null(b)&&is.finite(m)&&is.finite(r)&&m>=1&&m<=length(b$redtest)) {
      if(m>6L) h.fixed <- b$h.fix[m-6L]
      selected.valid <- all(is.finite(theta)) && theta[2]>0 && is.finite(aic)
      if(v=='original') selected.valid <- selected.valid && aic<1e10
      if(!is.null(b$diagnostics)) {
        dd <- b$diagnostics[[m]]; di <- match(r,dd$r)
        if(!is.na(di)) {
          selected.status <- dd$status[di]; estimation <- dd$estimation[di]
          selected.valid <- selected.valid && !is.na(selected.status) && selected.status!='fit.failed' && selected.status!='inadmissible.r' && isTRUE(dd$conv[di]==0L)
        } else selected.valid <- FALSE
      }
    }
    d <- if(!is.null(z$diagnostics)) do.call(rbind,z$diagnostics) else NULL
    edfail <- NA_integer_
    if(!is.null(d)) edfail <- sum(d$r>=2 & d$status!='inadmissible.r' & (is.na(d$status)|d$status!='ok'),na.rm=TRUE)
    rows[[j]] <<- data.frame(rep=i,version=v,stage=stage,elapsed=res$seconds,
      ok=!is.null(z),error=res$error,warnings=paste(unique(res$warnings),collapse=' | '),
      model=model,m=m,r=r,mu=theta[1],sigma=theta[2],k=theta[3],h=theta[4],AIC=aic,
      h.fixed=h.fixed,selected.status=selected.status,estimation=estimation,selected.valid=selected.valid,
      convergence=as.character(field(z,'ifail')),candidates=if(stage=='batch'&&!is.null(z)) length(z$redtest) else NA_integer_,
      ED_fail=edfail,extra_attempt_cells=if(!is.null(d)) sum(d$attempts>1,na.rm=TRUE) else NA_integer_,
      MPLE_cells=if(!is.null(d)) sum(d$estimation=='MPLE',na.rm=TRUE) else NA_integer_)
  }
  for(i in seq_len(reps)) {
    set.seed(seed+i)
    x <- if(is.null(xdat)) envs$revised$rk4dr(n,R,shape1=k,shape2=h)$rmat else xdat
    # Alternate timing order to reduce systematic machine-load/order effects.
    vs <- if(i%%2L) names(envs) else rev(names(envs))
    for(v in vs) {
      e <- envs[[v]]; set.seed(seed+10000L+i)
      br <- time.call(function() if(v=='original') e$redtest.all(x,sig.ed=sig.ed) else
        e$redtest.all(x,sig.ed=sig.ed,num_inits=num_inits,retry.inits=retry.inits))
      b <- br$value; add(i,v,'batch',br)
      rr <- list(batch=br)
      if(v=='revised' && !is.null(b)) {
        dd <- do.call(rbind,lapply(seq_along(b$redtest),function(m) {
          d <- b$diagnostics[[m]]; t <- b$redtest[[m]]; ix <- match(d$r,t$r)
          stopifnot(!anyNA(ix))
          d$rep <- i; d$mid <- m; d$model <- b$model.names[m]
          d$h.fixed <- if(m>6L) b$h.fix[m-6L] else NA_real_
          d$AIC <- t$AIC[ix]; d$p <- t$p.values[ix]
          d$failed.fit <- !is.na(d$status)&d$status=='fit.failed'
          d$structural <- !is.na(d$status)&d$status=='inadmissible.r'
          d$ED.missing <- d$r>=2L & !d$structural & !is.finite(d$p)
          d$excluded <- is.infinite(d$AIC)&d$AIC>0
          d
        }))
        cells[[as.character(i)]] <- dd
        audits[[as.character(i)]] <- data.frame(rep=i,failed.fit=sum(dd$failed.fit),
          failed.not.excluded=sum(dd$failed.fit & !dd$excluded),
          failed.with.p=sum(dd$failed.fit & is.finite(dd$p)),
          ED.missing=sum(dd$ED.missing),structural.NA=sum(dd$structural),
          MPLE.attempt=sum(dd$estimation=='MPLE',na.rm=TRUE),
          MPLE.success=sum(dd$estimation=='MPLE' & !dd$failed.fit & dd$conv==0L,na.rm=TRUE),
          MLE.retries=sum(dd$attempts>1L & dd$estimation=='MLE',na.rm=TRUE))
      }
      if(!is.null(b)) {
        # Both algorithms use the same version-specific automatically generated grid.
        sr <- time.call(function() e$sel.surv(x,h.fix=b$h.fix,sig.ed=sig.ed,survtest=b,show=FALSE))
        mr <- time.call(function() e$sel.rmed(x,h.fix=b$h.fix,sig.ed=sig.ed,medtest=b))
        add(i,v,'surv',sr,b); add(i,v,'rmed',mr,b)
        rr$surv <- sr; rr$rmed <- mr
        for(s in c('surv','rmed')) {
          initial <- rr[[s]]$value
          ar <- if(is.null(initial)) list(value=NULL,seconds=NA_real_,warnings=character(),error='Initial selection failed') else
            time.call(function() e$Alteria.new(x,sig.ed=sig.ed,start=s,mid.best=initial$mstar,rhat.best=initial$rstar,altest=b))
          add(i,v,paste0('alt_',s),ar,b); rr[[paste0('alt_',s)]] <- ar
        }
      }
      if(is.null(b)) for(stage in c('surv','rmed','alt_surv','alt_rmed'))
        add(i,v,stage,list(value=NULL,seconds=NA_real_,warnings=character(),error='Batch failed'))
      saved[[paste(i,v,sep='_')]] <- rr
      if(verbose) {
        cat('rep',i,v,'batch elapsed',br$seconds,
            if(is.null(b)) paste('FAIL:',br$error) else 'OK','\n')
        for(stage in setdiff(names(rr),'batch')) {
          zz <- rr[[stage]]
          cat('  ',stage,zz$seconds,if(is.null(zz$value)) paste('FAIL:',zz$error) else 'OK','\n')
        }
      }
    }
    # Checkpoint at each completed pair.
    utils::write.csv(do.call(rbind,rows),file.path(outdir,'runs.csv'),row.names=FALSE)
    saveRDS(saved,file.path(outdir,'details.rds'))
    if(length(cells)) utils::write.csv(do.call(rbind,cells),file.path(outdir,'cells_revised.csv'),row.names=FALSE)
    if(length(audits)) utils::write.csv(do.call(rbind,audits),file.path(outdir,'audit.csv'),row.names=FALSE)
  }
  runs <- do.call(rbind,rows)
  # Paired timings ONLY where both versions returned a batch.
  bb <- subset(runs,stage=='batch' & ok,select=c(rep,version,elapsed))
  paired <- merge(subset(bb,version=='original',select=c(rep,elapsed)),
                  subset(bb,version=='revised',select=c(rep,elapsed)),by='rep',suffixes=c('.old','.new'))
  paired$speedup <- ifelse(paired$elapsed.new>0,paired$elapsed.old/paired$elapsed.new,NA_real_)
  utils::write.csv(paired,file.path(outdir,'paired_batch.csv'),row.names=FALSE)
  writeLines(c(capture.output(sessionInfo()),paste('sig.ed',sig.ed,'reps',reps,'n',n,'R',R,
    'num_inits revised',num_inits,'retry.inits revised',retry.inits,'seed',seed),
    'Original internal start budgets unchanged. Automatic grids may differ.',
    'Batch timing includes grid, fits, ED, AIC. Selection timing excludes batch.',
    'Original code may replace failed p-values with zero; failure counts not comparable.'),file.path(outdir,'session.txt'))
  # Compare final selections without assuming that equal candidate IDs imply equal h.
  sel <- subset(runs,stage!='batch')
  cc <- merge(subset(sel,version=='original'),subset(sel,version=='revised'),
              by=c('rep','stage'),suffixes=c('.old','.new'),all=TRUE)
  cc$same.family <- with(cc,model.old==model.new)
  cc$same.r <- with(cc,r.old==r.new)
  cc$fixed.h.diff <- with(cc,h.fixed.new-h.fixed.old)
  cc$same.candidate <- with(cc,same.family & ifelse(model.old=='rk3d',abs(fixed.h.diff)<=1e-8,TRUE))
  for(nm in c('mu','sigma','k','h','AIC')) cc[[paste0(nm,'.diff')]] <- cc[[paste0(nm,'.new')]]-cc[[paste0(nm,'.old')]]
  cc$AIC.diff.same.r <- ifelse(!is.na(cc$same.r)&cc$same.r,cc$AIC.diff,NA_real_)
  cc <- cc[,c('rep','stage','model.old','model.new','m.old','m.new','r.old','r.new',
      'same.family','same.r','same.candidate','h.fixed.old','h.fixed.new','fixed.h.diff',
      'mu.old','mu.new','mu.diff','sigma.old','sigma.new','sigma.diff','k.old','k.new','k.diff',
      'h.old','h.new','h.diff','AIC.old','AIC.new','AIC.diff','AIC.diff.same.r','selected.valid.old','selected.valid.new',
      'selected.status.new','estimation.new','convergence.old','convergence.new','error.old','error.new')]
  grid <- do.call(rbind,lapply(seq_len(reps),function(i) {
    a <- saved[[paste(i,'original',sep='_')]]$batch$value
    b <- saved[[paste(i,'revised',sep='_')]]$batch$value
    if(is.null(a)||is.null(b)) return(data.frame(rep=i,old.n=NA_integer_,new.n=NA_integer_,same.grid=NA,max.grid.diff=NA_real_))
    h1 <- as.numeric(a$h.fix); h2 <- as.numeric(b$h.fix)
    data.frame(rep=i,old.n=length(h1),new.n=length(h2),same.grid=isTRUE(all.equal(h1,h2,tolerance=1e-8)),
      max.grid.diff=if(length(h1)==length(h2)&&length(h1)>0L) max(abs(h1-h2)) else NA_real_)
  }))
  utils::write.csv(grid,file.path(outdir,'grid_comparison.csv'),row.names=FALSE)
  audit <- if(length(audits)) do.call(rbind,audits) else NULL
  cell <- if(length(cells)) do.call(rbind,cells) else NULL
  invalid <- subset(sel,version=='revised' & (is.na(selected.valid)|!selected.valid))
  timing <- if(nrow(paired)) data.frame(pairs=nrow(paired),old.mean=mean(paired$elapsed.old),
      new.mean=mean(paired$elapsed.new),old.median=median(paired$elapsed.old),new.median=median(paired$elapsed.new),
      mean.speedup=mean(paired$speedup),ratio.means=mean(paired$elapsed.old)/mean(paired$elapsed.new),
      reduction=1-mean(paired$elapsed.new)/mean(paired$elapsed.old)) else NULL
  utils::write.csv(cc,file.path(outdir,'selection_comparison.csv'),row.names=FALSE)
  utils::write.csv(invalid,file.path(outdir,'invalid_selections.csv'),row.names=FALSE)
  if(!is.null(timing)) utils::write.csv(timing,file.path(outdir,'timing_summary.csv'),row.names=FALSE)
  manifest <- do.call(rbind,lapply(names(envs),function(v) {
    f <- attr(envs[[v]],'rlos.files'); data.frame(version=v,file=f,md5=unname(tools::md5sum(file.path(path,f))))
  }))
  utils::write.csv(manifest,file.path(outdir,'source_manifest.csv'),row.names=FALSE)
  print(paired); print(timing)
  invisible(list(runs=runs,paired=paired,timing=timing,comparisons=cc,grid=grid,audit=audit,
                 cells=cell,invalid.selections=invalid,manifest=manifest,details=saved))
}
