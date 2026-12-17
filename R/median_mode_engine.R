# Compare existing r-Median and r-Mode using exactly one cached ED/AIC batch.
.mode_select <- function(batch) {
  r <- batch$opt_r[!is.na(batch$opt_r)]
  if(!length(r) || any(!is.finite(r) | r<1 | r>batch$R | r!=floor(r))) stop('Invalid selected orders')
  counts <- tabulate(as.integer(r), nbins=batch$R)
  modes <- which(counts==max(counts))
  common <- modes[which.min(abs(modes-stats::median(r)))]
  # which.min picks the smaller mode when distances tie (modes are sorted).
  aic <- vapply(batch$redtest,function(t) {
    j <- match(common,t[,'r'])
    if(is.na(j)) return(Inf)
    a <- as.numeric(t[j,'AIC'])
    th <- as.numeric(unlist(t[j,c('est.loc','est.scale','est.shape','est.shape2'),drop=FALSE],use.names=FALSE))
    if(is.finite(a) && all(is.finite(th)) && th[2]>0) a else Inf
  },numeric(1))
  if(!any(is.finite(aic))) stop('No valid finite AIC at modal r')
  list(mstar=which.min(aic),rstar=common)
}
# V4: additional robustness experiment; configurable R, rtrue and mixp.
# Source only; no automatic execution.
# Shared engine for rK4D and Wakeby; uses the verified source_rlos_v4.R.
.sim4_par <- function(model) {
  if(model == 'rk4d') {
    g <- expand.grid(k=c(-.25,0,.25),h=c(-1,-.5,0))
    return(cbind(mu=100,sigma=10,as.matrix(g)))
  }
  rbind(c(0,16,16,.8,.2),c(0,7.5,7.5,.6,.12),c(0,1,1,.6,.12),
        c(0,16,16,.4,.04),c(0,1,1,.4,.04),c(0,2.5,2.5,.2,.02))
}
# Stable K4D log-CDF, including exact zero shapes and support endpoints.
.sim4_logF <- function(x,p) {
  z <- (x-p[1])/p[2]; k <- p[3]; h <- p[4]
  if(k==0) ly <- -z else {
    w <- 1-k*z; ly <- rep(NA_real_,length(z)); ok <- w>0
    ly[ok] <- log1p(-k*z[ok])/k
    ly[!ok] <- if(k>0) -Inf else Inf
  }
  if(h==0) return(-exp(ly))
  if(h>0) {
    out <- rep(-Inf,length(ly)); ok <- ly+log(h)<0
    out[ok] <- log1p(-exp(ly[ok]+log(h)))/h
    return(out)
  }
  a <- ly+log(-h); v <- pmax(a,0)+log1p(exp(-abs(a)))
  v/h
}
.sim4_cond <- function(x, p, model, B=100L) {
  if(model=='rk4d') {
    if(any(1-(seq_len(ncol(x))-1)*p[4]<=0)) stop('inadmissible conditional order')
    L <- matrix(.sim4_logF(as.vector(x),p),nrow(x),ncol(x))
    rates <- 1-(seq_len(ncol(x))-1)*p[4]
  } else {
    wp <- lmomco::vec2par(p,'wak',paracheck=FALSE)
    L <- matrix(log(lmomco::cdfwak(as.vector(x),wp)),nrow(x),ncol(x))
    rates <- B-seq_len(ncol(x))+1
  }
  out <- L
  out[,1] <- exp(rates[1]*L[,1])
  if(ncol(x)>1) for(j in 2:ncol(x)) {
    out[,j] <- exp(rates[j]*pmin(0,L[,j]-L[,j-1]))
  }
  if(any(!is.finite(out))) stop('undefined conditional CDF at observed pair')
  out
}
.sim4_trim <- function(x,trim=.02) {
  x <- sort(x[is.finite(x)]); n <- length(x)
  if(!n) return(NA_real_)
  mean(x[seq_len(max(1L,n-ceiling(trim*n)))])
}
.sim4_summary <- function(d,trim=.02) {
  gr <- split(d,interaction(d$n,d$scenario,d$method,drop=TRUE))
  out <- do.call(rbind,lapply(gr,function(a) {
    okrl <- is.finite(a$Drl); okks <- is.finite(a$Dave)
    rate <- function(x,ok) if(any(ok)) mean(x[ok]) else NA_real_
    data.frame(n=a$n[1],scenario=a$scenario[1],method=a$method[1],
      N=nrow(a),valid=sum(a$valid),failed=sum(!a$valid),
      rate.rselect=sum(a$valid & a$r==a$rtrue,na.rm=TRUE)/nrow(a),
      rate.Drl=rate(a$Drl<a$cutoff,okrl),Drl=.sim4_trim(a$Drl,trim),
      rate.ksDave=rate(a$Dave<.1,okks),ksDmax=.sim4_trim(a$Dmax,trim),
      valid.RL=sum(okrl),valid.KS=sum(okks))
  }))
  rownames(out)<-NULL
  out[order(out$n,out$scenario,match(out$method,c('med_r','mode_r'))),]
}
.sim4_run <- function(path='.',n=c(100,150),nsim=1000,scenarios=NULL,
                       sig.ed=.05,num_inits=5,dmin=.03,seed=20261211,
                       outdir,model=c('rk4d','rwak'),trim=.02,
                       wake.par=NULL, resume=TRUE, R=9L, rtrue=6L, mixp=.7) {
  model <- match.arg(model); path <- normalizePath(path,winslash='/',mustWork=TRUE)
  stopifnot(length(n)>0,all(is.finite(n)),all(n>=2),all(n==as.integer(n)),
            length(nsim)==1,nsim>=1,nsim==as.integer(nsim),length(seed)==1,
            is.finite(seed),seed>=0,seed<1e9,trim>=0,trim<1)
  loader <- new.env(); sys.source(file.path(path,'source_rlos_v4.R'),loader)
  e <- loader$rlos.source(path,'revised')
  # Override only the data generator; retain the verified fitting stack.
  sys.source(file.path(path,'contam_rlosr_18July26_v3.R'),envir=e)
  parmat <- .sim4_par(model)
  if(model=='rwak' && !is.null(wake.par)) {stopifnot(is.matrix(wake.par),ncol(wake.par)==5); parmat<-wake.par}
  if(is.null(scenarios)) scenarios <- seq_len(nrow(parmat))
  stopifnot(length(scenarios)>0,all(scenarios %in% seq_len(nrow(parmat))),!anyDuplicated(scenarios),!anyDuplicated(n))
  stopifnot(length(R)==1L, is.finite(R), R==floor(R), R>=2L, R<=100L,
            length(rtrue)==1L, is.finite(rtrue), rtrue==floor(rtrue), rtrue>=1L, rtrue<=R-2L,
            length(mixp)==1L, is.finite(mixp), mixp>0, mixp<1)
  R <- as.integer(R); rtrue <- as.integer(rtrue)
  if(model=='rk4d' && any(1-(R-1)*parmat[scenarios,4]<=0)) stop('Inadmissible R for selected h')
  qq <- c(.9,.95,.98,.99)
  mids <- c(1,5,1,4,2,4,3,6,3)
  methods <- c('med_r','mode_r')
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE); outdir <- normalizePath(outdir,winslash='/',mustWork=TRUE)
  ff <- c('source_rlos_v4.R',attr(e,'rlos.files'),
          'contam_rlosr_18July26_v3.R','median_mode_engine.R')
  if(any(!file.exists(file.path(path,ff)))) stop('Missing simulation source files; put all V3 files in path')
  manifest <- data.frame(file=ff,md5=unname(tools::md5sum(file.path(path,ff))))
  config <- list(model=model,n=n,nsim=nsim,scenarios=scenarios,sig.ed=sig.ed,num_inits=num_inits,dmin=dmin,seed=seed,trim=trim,parmat=parmat,manifest=manifest,R=R,rtrue=rtrue,mixp=mixp)
  cfgfile <- file.path(outdir,'config.rds')
  if(file.exists(cfgfile)) {
    if(!resume || !identical(readRDS(cfgfile),config)) stop('Existing output configuration differs; use a new outdir')
  } else saveRDS(config,cfgfile)
  write.csv(manifest,file.path(outdir,'source_manifest.csv'),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(outdir,'session.txt'))
  design <- expand.grid(n=n,scenario=scenarios); design <- design[order(design$n,design$scenario),]
  write.csv(cbind(design,R=R,rtrue=rtrue,mixp=mixp,parmat[design$scenario,,drop=FALSE]),file.path(outdir,'design.csv'),row.names=FALSE)
  allres <- list(); allt <- list()
  for(ii in seq_len(nrow(design))) {
    nn <- design$n[ii]; kp <- design$scenario[ii]; p <- parmat[kp,]
    cutoff <- if(model=='rwak' || p[3]< -.2) .1 else .05
    rt0 <- if(model=='rk4d') e$qk4d(qq,p[1],p[2],p[3],p[4]) else lmomco::quawak(qq^(1/100),lmomco::vec2par(p,'wak',paracheck=FALSE),paracheck=FALSE)
    stopifnot(all(is.finite(rt0)),all(rt0!=0))
    true.mid <- if(model=='rk4d') mids[kp] else 3L
    ck <- file.path(outdir,sprintf('n%d_par%02d.rds',nn,kp))
    z <- if(resume && file.exists(ck)) readRDS(ck) else list(rows=list(),timing=list())
    if(length(z$rows)<nsim) for(b in seq.int(length(z$rows)+1L,nsim)) {
      # Separate deterministic data and fitting RNG streams; independent of resume.
      s <- as.integer((seed+1000003*nn+10007*kp+2*b) %% 2147483646)+1L
      set.seed(s); start <- proc.time()[3]
      x <- tryCatch(e$contam_rlosr(n=nn,maxr=R,rmodel=model,para=p,rcontam=rtrue,mixp=mixp)$cdata,error=identity)
      set.seed(s+1L)
      batch <- if(inherits(x,'error')) x else tryCatch(e$redtest.all(x,sig.ed=sig.ed,dmin=dmin,num_inits=num_inits,retry.inits=0,estimation='auto'),error=identity)
      batch.sec <- unname(proc.time()[3]-start)
      F0 <- if(inherits(x,'error')) x else tryCatch(.sim4_cond(x[,seq_len(rtrue),drop=FALSE],p,model),error=identity)
      rows <- lapply(methods,function(meth) {
        a <- data.frame(n=nn,scenario=kp,rep=b,method=meth,rtrue=rtrue,cutoff=cutoff,
          m=NA_integer_,r=NA_integer_,family=NA_character_,mu=NA_real_,sigma=NA_real_,k=NA_real_,h=NA_real_,
          AIC=NA_real_,estimation=NA_character_,valid=FALSE,Drl=NA_real_,Dave=NA_real_,Dmax=NA_real_,
          status='',metric.error='',candidate.orders=NA_character_,n.modes=NA_integer_,stringsAsFactors=FALSE)
        if(inherits(batch,'error')) {a$status<-conditionMessage(batch);return(a)}
        a$candidate.orders <- paste(batch$opt_r,collapse=';')
        rr <- batch$opt_r[is.finite(batch$opt_r)]
        if(length(rr)) { tt <- table(rr); a$n.modes <- sum(tt==max(tt)) }
        ans <- tryCatch(if(meth=='med_r') e$sel.rmed(x,medtest=batch,sig.ed=sig.ed) else .mode_select(batch),error=identity)
        if(inherits(ans,'error')) {a$status<-conditionMessage(ans);return(a)}
        m <- ans$mstar; r <- ans$rstar
        if(length(m)!=1L || length(r)!=1L || !is.finite(m) || !is.finite(r) || m<1 || m>length(batch$redtest) || r<1 || r>R) {a$status<-'no valid selected pair';return(a)}
        t <- batch$redtest[[m]]; j <- match(r,t$r)
        if(is.na(j)) {a$status<-'selected row absent';return(a)}
        th <- as.numeric(unlist(t[j,c('est.loc','est.scale','est.shape','est.shape2')],use.names=FALSE))
        a$m<-m;a$r<-r;a$family<-batch$model.names[m];a$AIC<-t$AIC[j]
        if(!all(is.finite(th)) || th[2]<=0 || !is.finite(a$AIC)) {a$status<-'invalid selected fit';return(a)}
        a$valid<-TRUE;a$status<-'ok';a$estimation<-batch$diagnostics[[m]]$estimation[j]
        a$mu<-th[1];a$sigma<-th[2];a$k<-th[3];a$h<-th[4]
        rt <- tryCatch(e$qk4d(qq,th[1],th[2],th[3],th[4]),error=identity)
        if(!inherits(rt,'error') && all(is.finite(rt))) a$Drl<-mean(abs(rt-rt0)/abs(rt0)) else a$metric.error<-'return level unavailable'
        D <- tryCatch({if(inherits(F0,'error')) stop(conditionMessage(F0)); apply(abs(.sim4_cond(x[,seq_len(rtrue),drop=FALSE],th,'rk4d')-F0),2,max)},error=identity)
        if(!inherits(D,'error') && all(is.finite(D))) {a$Dave<-mean(D);a$Dmax<-max(D)} else a$metric.error<-paste(a$metric.error,if(inherits(D,'error')) conditionMessage(D) else 'KS unavailable')
        a
      })
      z$rows[[b]] <- do.call(rbind,rows)
      z$timing[[b]] <- data.frame(n=nn,scenario=kp,rep=b,batch.seconds=batch.sec,seconds=unname(proc.time()[3]-start))
      # Save each replication; keep previous checkpoint until replacement succeeds.
      tmp <- paste0(ck,'.tmp'); saveRDS(z,tmp); if(!file.copy(tmp,ck,overwrite=TRUE)) stop('checkpoint write failed'); unlink(tmp)
      line <- sprintf('%s | n=%d | scenario=%d | rep=%d/%d | %.2f sec',
                      model, nn, kp, b, nsim, z$timing[[b]]$seconds)
      cat(line, '\n', sep='')
      flush.console()
      cat(line, '\n', sep='', file=file.path(outdir,'progress.log'), append=TRUE)
    }
    allres[[ii]]<-do.call(rbind,z$rows);allt[[ii]]<-do.call(rbind,z$timing)
    d<-do.call(rbind,allres); timing<-do.call(rbind,allt); summ<-.sim4_summary(d,trim)
    write.csv(d,file.path(outdir,'replications.csv'),row.names=FALSE)
    write.csv(summ,file.path(outdir,'summary.csv'),row.names=FALSE)
    write.csv(timing,file.path(outdir,'timing.csv'),row.names=FALSE)
    write.csv(d[!d$valid | nzchar(d$metric.error),],file.path(outdir,'failures.csv'),row.names=FALSE)
  }
  invisible(list(summary=summ,replications=d,failures=d[!d$valid | nzchar(d$metric.error),],timing=timing,design=design,config=config))
}
