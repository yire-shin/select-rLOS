# Alternating model/order selection using cached ED and AIC results.
# Original positional arguments retained. No refitting with a supplied batch.
.alt_valid_int <- function(x, upper) {
  length(x)==1L && is.numeric(x) && is.finite(x) && x==floor(x) && x>=1 && x<=upper
}
.alt_aic <- function(b,r) {
  vapply(b$redtest,function(t) {
    j <- match(r,t[, 'r']); if(is.na(j)) return(Inf)
    a <- t[j,'AIC']; if(!is.finite(a)) Inf else as.numeric(a)
  },numeric(1))
}
.alt_cycle_pairs <- function(xdat, pairs, h.fix, name.m, predt) {
  pairs <- unique(as.data.frame(pairs))
  pairs <- pairs[pairs$m>0 & pairs$r>0,,drop=FALSE]
  if(!nrow(pairs)) stop('No valid cycle candidates')
  a <- vapply(seq_len(nrow(pairs)),function(j)
    AIC1.model.rfix(xdat,h.fix=h.fix,r=pairs$r[j],mid=pairs$m[j],
                    name.m=name.m,edtest1=predt),numeric(1))
  a[!is.finite(a)] <- Inf
  pairs$AIC1 <- a
  if(!any(is.finite(a))) stop('All cycle AIC1 values are invalid')
  j <- which.min(a)
  list(mstar=pairs$m[j],rstar=pairs$r[j],ifail='cycle_solved',candidates=pairs)
}
# Compatibility entry point for the legacy cycle resolver. Retains the
# legacy comparison of all valid visited pairs, including intermediate steps.
solve.cycle <- function(xdat,start,h.fix=NULL,sig.ed=.10,dmin=.03,name.m,
                        rhat=NULL,model=NULL,iter.cy=NULL,predt=NULL) {
  if(!.alt_valid_int(iter.cy,min(length(rhat),length(model)))) stop('Invalid iter.cy')
  rfirst <- start %in% c('surv','rand_r','fix_r')
  pairs <- data.frame(m=model[1],r=rhat[1])
  if(iter.cy>=2) for(j in seq.int(2,iter.cy)) {
    p <- if(rfirst) c(model[j],rhat[j-1]) else c(model[j-1],rhat[j])
    pairs <- rbind(pairs,data.frame(m=p[1],r=p[2]),data.frame(m=model[j],r=rhat[j]))
  }
  pairs <- pairs[complete.cases(pairs),,drop=FALSE]
  .alt_cycle_pairs(as.matrix(xdat),pairs,h.fix,name.m,predt)
}
Alteria.new <- function(xdat,sig.ed=.10,
                        start=c('surv','rmed','rand_r','rand_m','fix_r','fix_m'),
                        mid.best=NULL,rhat.best=NULL,dmin=.03,h.fix=NULL,
                        altest=NULL,altering=TRUE,num_inits=5,retry.inits=20,
                        maxiter=15,details=FALSE) {
  sig.missing <- missing(sig.ed); start <- match.arg(start)
  x <- as.matrix(xdat)
  if(!is.numeric(x)) stop('xdat must be numeric')
  x <- x[complete.cases(x),,drop=FALSE]
  if(nrow(x)<2L || ncol(x)<1L || any(!is.finite(x))) stop('Invalid data')
  R <- ncol(x)
  if(!.alt_valid_int(maxiter,.Machine$integer.max) || maxiter<2L) stop('Invalid maxiter')
  if(length(sig.ed)!=1L || !is.finite(sig.ed) || sig.ed<0 || sig.ed>1) stop('Invalid sig.ed')
  reused <- !is.null(altest)
  if(!reused) altest <- redtest.all(x,h.fix=h.fix,sig.ed=sig.ed,dmin=dmin,
                                    num_inits=num_inits,retry.inits=retry.inits)
  if(!is.null(altest$sig.ed)) {
    if(!sig.missing && !isTRUE(all.equal(sig.ed,altest$sig.ed))) stop('sig.ed does not match cached batch')
    sig.ed <- altest$sig.ed
  }
  if(!is.null(h.fix) && !isTRUE(all.equal(as.numeric(h.fix),as.numeric(altest$h.fix)))) stop('h.fix does not match cached batch')
  h.fix <- as.numeric(altest$h.fix); M <- 6L+length(h.fix)
  if(any(!is.finite(h.fix)) || length(altest$redtest)!=M || length(altest$opt_r)!=M) stop('Invalid batch structure')
  if(!is.null(altest$R) && altest$R!=R || !is.null(altest$n) && altest$n!=nrow(x)) stop('Batch dimensions do not match xdat')
  for(t in altest$redtest) if(!all(c('r','AIC') %in% colnames(t)) || anyDuplicated(t[,'r'])) stop('Invalid ED table')
  name.m <- c('rglo','rggd','rgev','rk4d','rld','rgd',rep('rk3d',length(h.fix)))
  name.m2 <- name.m
  if(M>6L) name.m2[7:M] <- paste0('rk3d_(h=',round(h.fix,3),')')
  best.m <- function(r) {
    a <- .alt_aic(altest,r)
    if(!any(is.finite(a))) stop('No finite AIC at r=',r)
    which.min(a)
  }
  best.r <- function(m) {
    r <- altest$opt_r[m]
    if(!.alt_valid_int(r,R)) stop('No valid optimal r for model ',m)
    r
  }
  if(start %in% c('surv','rmed')) {
    if(is.null(mid.best) && is.null(rhat.best)) {
      s <- if(start=='surv') sel.surv(x,survtest=altest,show=FALSE) else sel.rmed(x,medtest=altest)
      mid.best <- s$mstar; rhat.best <- s$rstar
    }
    if(!.alt_valid_int(mid.best,M) || !.alt_valid_int(rhat.best,R)) stop('Invalid starting pair')
    m <- mid.best; r <- rhat.best
  } else if(start=='rand_r') {m <- 0L; r <- sample.int(R,1L)
  } else if(start=='fix_r') {m <- 0L; r <- round(R/2+.01)
  } else if(start=='rand_m') {m <- sample.int(M,1L); r <- 0L
  } else {m <- 4L; r <- 0L}
  rfirst <- start %in% c('surv','rand_r','fix_r')
  z <- list(algorithm=paste0('alt ',start),ifail='converge',h.fix=h.fix)
  trace <- data.frame(iter=1L,step='initial',m=m,r=r)
  states <- data.frame(m=m,r=r); cyc <- NULL
  finish <- function(status,m=NULL,r=NULL) {
    z$ifail <- status
    if(!is.null(m)) {z$mstar <- m; z$rstar <- r; z$model.names <- name.m2[m]}
    if(details) {
      z$trace <- trace; z$cycle <- cyc; z$reused.batch <- reused; z$sig.ed <- sig.ed
      if(!is.null(m) && m>0 && r>0) {
        t <- altest$redtest[[m]]; j <- match(r,t[,'r'])
        pc <- c('est.loc','est.scale','est.shape','est.shape2')
        if(!is.na(j) && all(pc %in% colnames(t))) z$theta <- as.numeric(unlist(t[j,pc,drop=FALSE],use.names=FALSE))
        z$aic <- .alt_aic(altest,r)[m]
      }
    }
    z
  }
  if(!altering) return(finish('converge',m,r))
  for(it in seq.int(2L,maxiter)) {
    old.m <- m; old.r <- r
    if(rfirst) {
      m <- best.m(r); trace <- rbind(trace,data.frame(iter=it,step='AIC',m=m,r=r))
      r <- best.r(m); trace <- rbind(trace,data.frame(iter=it,step='ED',m=m,r=r))
    } else {
      r <- best.r(m); trace <- rbind(trace,data.frame(iter=it,step='ED',m=m,r=r))
      m <- best.m(r); trace <- rbind(trace,data.frame(iter=it,step='AIC',m=m,r=r))
    }
    # Verify both coordinate conditions, not merely one unchanged coordinate.
    if(m==best.m(r) && r==best.r(m)) return(finish('converge',m,r))
    if(any(states$m==m & states$r==r)) {
      cyc <- .alt_cycle_pairs(x,trace[,c('m','r')],h.fix,name.m,altest)
      return(finish('cycle_solved',cyc$mstar,cyc$rstar))
    }
    states <- rbind(states,data.frame(m=m,r=r))
  }
  finish('No sol: reach max iteration')
}
