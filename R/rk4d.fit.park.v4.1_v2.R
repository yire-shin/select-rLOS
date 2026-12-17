# Fast defaults and fit-local exact-key objective cache.
# Version 4.1: general-purpose stationary rK4D MLE/MPLE and optional inference.
# ED tests are in rk4d.ed.park.R; no random number generator is included.
# Self-contained; v1/v2 are not required.
# Shape convention: xi = k (Hosking-Wallis). No change to penalty weight r.
# Original search bounds retained, including the fixed 0.01 h margin.

.rk4d_data_v1 <- function(xdat, r=NULL) {
  if (is.null(xdat)) stop('xdat is required')
  x <- if (is.null(dim(xdat))) matrix(xdat, ncol=1L) else as.matrix(xdat)
  if (is.null(r)) r <- ncol(x)
  if (length(r)!=1L || !is.finite(r) || r<1 || r!=floor(r) || r>ncol(x))
    stop('r must be an integer between 1 and ncol(xdat)')
  x <- x[,seq_len(r),drop=FALSE]
  if (!is.numeric(x) || nrow(x)<1L || any(!is.finite(x))) stop('xdat must be finite numeric data')
  if (r>1L && any(x[,-r,drop=FALSE] < x[,-1L,drop=FALSE]))
    stop('Each row must be in decreasing order (ties allowed)')
  x
}

# log(1+u)/u, including its limit at zero.
.rk4d_logratio_v1 <- function(u) {
  out <- u
  small <- abs(u)<1e-5
  v <- u[small]
  out[small] <- 1-v/2+v^2/3-v^3/4+v^4/5
  out[!small] <- log1p(u[!small])/u[!small]
  out
}

# Mathematical negative log likelihood; no empirical search restrictions.
# For h<0 use softplus in log space when |h|*exp(q) is large.
.rk4d_nll_v1 <- function(a,x,r=ncol(x),n=nrow(x),j=seq_len(r-1L)) {
  if (length(a)!=4L || any(!is.finite(a))) return(Inf)
  mu <- a[1]; sc <- a[2]; k <- a[3]; h <- a[4]
  if (sc<=0 || (r>1L && h>=1/(r-1))) return(Inf)
  z <- (x-mu)/sc
  if (any(!is.finite(z))) return(Inf)
  u <- -k*z
  if (any(!is.finite(u)) || any(u<=-1)) return(Inf)
  q <- -z*.rk4d_logratio_v1(u)
  qr <- q[,r]
  if (h==0) {
    b <- -exp(qr)
  } else if (h>0) {
    w <- log(h)+qr
    if (any(w>=0)) return(Inf)
    # log(1-exp(w)) accurate near support boundary
    lf <- ifelse(w < -log(2), log1p(-exp(w)), log(-expm1(w)))
    b <- lf/h
    small <- w < log(1e-5)
    if (any(small)) b[small] <- -exp(qr[small])*.rk4d_logratio_v1(-exp(w[small]))
  } else {
    w <- log(-h)+qr
    lf <- pmax(w,0)+log1p(exp(-abs(w)))
    b <- lf/h
    small <- w < log(1e-5)
    if (any(small)) b[small] <- -exp(qr[small])*.rk4d_logratio_v1(exp(w[small]))
  }
  ans <- n*r*log(sc)-n*sum(log1p(-j*h))
  if (k!=1) ans <- ans-(1-k)*sum(q)
  if (1-r*h!=0) ans <- ans-(1-r*h)*sum(b)
  if (is.finite(ans)) ans else Inf
}

.rk4d_logpen_v1 <- function(k,h,r,penk=NULL,penh=NULL,external=FALSE) {
  lp <- 0
  if (!is.null(penk)) {
    if (penk=='CD') {
      if (k<=-1) return(-Inf)
      if (k<0) lp <- lp + k/(1+k)
    } else if (penk=='MS') {
      if (abs(k)>=0.5) return(-Inf)
      lp <- lp+dbeta(k+0.5,6,9,log=TRUE)
    } else stop('Unknown penk')
  }
  if (!is.null(penh)) {
    if (penh=='MSa' || (!external && penh=='MS') || (external && penh=='MSo')) {
      A <- if (penh=='MSa') 1.2 else 0.5
      if (abs(h)>=A) return(-Inf)
      lp <- lp+dbeta((h+A)/(2*A),6,9,log=TRUE)-log(2*A)
    } else if (external && penh=='CDa') {
      if (abs(h)>=1.2) return(-Inf)
      if (h<0) lp <- lp-1/(1.5+h)+0.67
    } else stop('Unknown penh')
  }
  r*lp
}

# Analytic gradient of the mathematical NLL in original coordinates.
# Derivative of log1p(u)/u, with a series around zero.
.rk4d_ratio_deriv_v2 <- function(u) {
  out <- u; small <- abs(u)<1e-4; v <- u[small]
  out[small] <- -1/2+2*v/3-3*v^2/4+4*v^3/5-5*v^4/6
  v <- u[!small]
  out[!small] <- (v/(1+v)-log1p(v))/v^2
  out
}
.rk4d_grad_v2 <- function(a,x,r=ncol(x),n=nrow(x),j=seq_len(r-1L),checked=FALSE) {
  if(!isTRUE(checked) && !is.finite(.rk4d_nll_v1(a,x,r,n,j))) return(rep(NA_real_,4))
  sc<-a[2]; k<-a[3]; h<-a[4]; z<-(x-a[1])/sc; u<- -k*z
  q<- -z*.rk4d_logratio_v1(u); qr<-q[,r]; D<-1+u
  qm<-1/(sc*D); qs<-z/(sc*D); qk<-z^2*.rk4d_ratio_deriv_v2(u)
  if(h==0) { t<-exp(qr); b<- -t; bq<- -t; bh<- -t^2/2 }
  else {
    w<-log(abs(h))+qr
    lf<-if(h>0) { v<-w; i<-w < -log(2); v[i]<-log1p(-exp(w[i])); v[!i]<-log(-expm1(w[!i])); v } else pmax(w,0)+log1p(exp(-abs(w)))
    b<-lf/h; bq<- -exp(qr-lf); bh<-(bq-b)/h
    i<-w<log(1e-4)
    if(any(i)) { t<-exp(qr[i]); v<- -sign(h)*exp(w[i]); b[i]<- -t*.rk4d_logratio_v1(v); bh[i]<-t^2*.rk4d_ratio_deriv_v2(v) }
  }
  c(-(1-k)*sum(qm)-(1-r*h)*sum(bq*qm[,r]),
    n*r/sc-(1-k)*sum(qs)-(1-r*h)*sum(bq*qs[,r]),
    sum(q)-(1-k)*sum(qk)-(1-r*h)*sum(bq*qk[,r]),
    n*sum(j/(1-j*h))+r*sum(b)-(1-r*h)*sum(bh))
}
# Gradient of the fitting penalty (not the distinct external wrapper).
.rk4d_pen_grad_v2 <- function(k,h,r,penk,penh) {
  g<-numeric(4)
  if(!is.null(penk)) {
    if(penk=='CD' && k<0) g[3]<-1/(1+k)^2
    if(penk=='MS') g[3]<-5/(.5+k)-8/(.5-k)
  }
  if(!is.null(penh)) { A<-if(penh=='MS') .5 else 1.2; g[4]<-5/(A+h)-8/(A-h) }
  r*g
}

rk4d.fit.park <- function(xdat, r=NULL, penk=NULL, penh=NULL, ydat=NULL,
                          mul=NULL, sigl=NULL, shl=NULL, hl=NULL,
                          mulink=identity, siglink=identity, shlink=identity, hlink=identity,
                          num_inits=5, muinit=NULL, siginit=NULL, shinit=NULL, hinit=NULL,
                          show=TRUE, method='BFGS', maxit=300,
                          uph=1.50, reltol=1.e-5, low.xi=-0.7, start.para=NULL,
                          ..., hessian=FALSE, fallback=FALSE, diagnostics=FALSE,
                          standardize=TRUE, logscale=TRUE, gradient=TRUE,
                          nm.fallback=FALSE, adaptive=TRUE, min.starts=2L,
                          agree.starts=2L, objective.tol=1e-3,
                          parameter.tol=2e-3, gradient.tol=1e-4, add.starts=1L,
                          hessian.tol=1e-3, hessian.cond.max=1e10,
                          sandwich=FALSE, block.loglik=FALSE, block.score=FALSE, cache.objective=TRUE) {
  elapsed0 <- proc.time()[['elapsed']]
  for(flag in list(hessian,sandwich,block.loglik,block.score))
    if(!is.logical(flag) || length(flag)!=1L || is.na(flag)) stop('Inference options must be TRUE or FALSE')
  if (any(lengths(list(mul,sigl,shl,hl))>0L) ||
      !all(vapply(list(mulink,siglink,shlink,hlink), identical, logical(1), y=identity)))
    stop('Version 4.1 supports stationary models with identity links only')
  xdat <- .rk4d_data_v1(xdat,r); r <- ncol(xdat); n <- nrow(xdat)
  if (length(num_inits)!=1L || !is.finite(num_inits) || num_inits<1 || num_inits!=floor(num_inits)) stop('Invalid num_inits')
  checkint <- function(v) length(v)==1L && is.finite(v) && v>=1 && v==floor(v)
  if (!checkint(min.starts) || !checkint(agree.starts) || !checkint(add.starts)) stop('Invalid adaptive start counts')
  if (agree.starts<2L) stop('agree.starts must be at least 2')
  for(v in list(objective.tol,parameter.tol,gradient.tol))
    if(length(v)!=1L || !is.finite(v) || v<=0) stop('Invalid adaptive tolerance')
  if (!is.null(penk) && !penk %in% c('CD','MS')) stop('Unknown penk')
  if (!is.null(penh) && !penh %in% c('MS','MSa')) stop('Unknown penh')
  if (!is.finite(uph) || !is.finite(low.xi)) stop('Invalid search bounds')
  if (!requireNamespace('lmomco',quietly=TRUE)) stop('Install lmomco first')
  klmom <- lmomco::lmoms(xdat[,1])
  getpara <- function(expr) tryCatch(as.numeric(expr$para),error=function(e) numeric())
  gev <- getpara(lmomco::pargev(klmom))
  kappar <- getpara(lmomco::parkap(klmom,snap.tau4=TRUE,nudge.tau4=1.e-3))
  valid <- function(a,d) length(a)==d && all(is.finite(a)) && a[2]>0
  if (!valid(kappar,4L)) kappar <- c(gev,-0.01)
  if (!valid(kappar,4L)) stop('Unable to construct L-moment initial values')
  init <- c(if(is.null(muinit)) kappar[1] else muinit,
            if(is.null(siginit)) kappar[2] else siginit,
            if(is.null(shinit)) kappar[3] else shinit,
            if(is.null(hinit)) kappar[4] else hinit)
  if (!valid(init,4L)) stop('Invalid initial parameter vector')
  # Match original bounds, not the theoretical regularity region.
  upper <- if(r>=2L) 1/(r-1)-0.01 else uph
  kupper <- if(r==1L) 0.9999 else 0.999
  j <- seq_len(r-1L)
  raw <- function(a) .rk4d_nll_v1(a,xdat,r,n,j)
  feasible <- function(a) {
    if (length(a)!=4L || any(!is.finite(a))) return(FALSE)
    sc <- a[2]; k <- a[3]; h <- a[4]
    sc>0 && sc<=5*kappar[2] && (r==1L || sc>=0.001) &&
      k>low.xi && k<=kupper && h> -1.5 && h<=upper &&
      !(h<0 && k*h<= -1)
  }
  objective <- function(a) {
    if (!feasible(a)) return(Inf)
    v <- raw(a)-.rk4d_logpen_v1(a[3],a[4],r,penk,penh)
    if(is.finite(v)) v else Inf
  }
  # Preserve legacy random perturbations; user-supplied warm start replaces first.
  starts <- list(init)
  if(num_inits>=2L) starts[[2L]] <- if(valid(gev,3L)) c(gev,-0.1) else init
  if(num_inits>=3L) for(i in seq.int(3L,num_inits))
    starts[[i]] <- init+c(rnorm(1,0,1),abs(rnorm(1,0,1)),rnorm(1,0,0.1),rnorm(1,0,0.1))
  warm.used <- !is.null(start.para) && is.finite(objective(start.para))
  if(warm.used) {
    if(isTRUE(adaptive)) starts <- head(c(list(as.numeric(start.para)),starts),num_inits)
    else starts[[1L]] <- as.numeric(start.para)
  }
  # Repair infeasible starts only: try nested-model shapes and increased scale.
  repair <- function(a) {
    if(is.finite(objective(a))) return(a)
    hs <- unique(c(a[4],-0.1,-0.3,-0.7,0,min(-0.01,upper-0.01)))
    ks <- unique(c(a[3],if(valid(gev,3L)) gev[3] else 0,0,-0.1,0.1))
    for(h in hs) for(k in ks) for(mult in c(1,1.5,2,4)) {
      b <- c(a[1],min(5*kappar[2],max(0.001,a[2]*mult)),k,h)
      if(is.finite(objective(b))) return(b)
    }
    NULL
  }
  # Optimize on standardized coordinates; retain original starts and bounds.
  center <- if(isTRUE(standardize)) mean(xdat[,1]) else 0
  scale <- if(isTRUE(standardize)) stats::sd(xdat[,1]) else 1
  if(!is.finite(scale) || scale<=0) scale <- kappar[2]
  if(!is.finite(center) || !is.finite(scale) || scale<=0) stop('Invalid standardization')
  xs <- (xdat-center)/scale
  encode <- function(a) c((a[1]-center)/scale,if(isTRUE(logscale)) log(a[2]/scale) else a[2]/scale,a[3:4])
  decode <- function(b) c(center+scale*b[1],scale*(if(isTRUE(logscale)) exp(b[2]) else b[2]),b[3:4])
  last.b <- NULL; last.value <- NULL
  objective.calls <- cache.hits <- gradient.calls <- 0L
  obj2.raw <- function(b) {
    objective.calls <<- objective.calls+1L
    a<-decode(b); if(!feasible(a)) return(Inf)
    sc<-if(isTRUE(logscale)) exp(b[2]) else b[2]
    v<-.rk4d_nll_v1(c(b[1],sc,b[3:4]),xs,r,n,j)-.rk4d_logpen_v1(b[3],b[4],r,penk,penh)
    if(is.finite(v)) v else Inf
  }
  obj2 <- function(b) {
    if(isTRUE(cache.objective) && identical(b,last.b)) {cache.hits <<- cache.hits+1L; return(last.value)}
    v <- obj2.raw(b)
    if(isTRUE(cache.objective)) {last.b <<- b + 0; last.value <<- v}
    v
  }
  grad2 <- function(b) {
    gradient.calls <<- gradient.calls+1L
    if(!is.finite(obj2(b))) return(rep(NA_real_,4))
    sc<-if(isTRUE(logscale)) exp(b[2]) else b[2]
    g<-.rk4d_grad_v2(c(b[1],sc,b[3:4]),xs,r,n,j,checked=isTRUE(cache.objective))-.rk4d_pen_grad_v2(b[3],b[4],r,penk,penh)
    if(isTRUE(logscale)) g[2]<-g[2]*sc
    g
  }
  runone <- function(b,meth) {
    f <- if(meth=='L-BFGS-B') function(v) {q<-obj2(v); if(is.finite(q)) q else 1e100} else obj2
    gr <- if(isTRUE(gradient) && meth %in% c('BFGS','CG','L-BFGS-B')) grad2 else NULL
    tryCatch({
      res<-stats::optim(b,f,gr=gr,method=meth,hessian=FALSE,
                        control=list(maxit=maxit,reltol=reltol))
      res$internal.par<-res$par; res$par<-decode(res$par)
      res$value<-objective(res$par); res$method<-meth; res$attempted<-TRUE
      gg <- if(is.finite(res$value)) grad2(res$internal.par) else rep(NA_real_,4)
      res$gradnorm <- if(all(is.finite(gg))) max(abs(gg)) else Inf
      res
    },error=function(e) list(error=conditionMessage(e),attempted=TRUE,method=meth))
  }
  fitone <- function(a) {
    b<-repair(a)
    if(is.null(b)) return(list(error='No feasible initial value',attempted=FALSE,noptim=0L))
    first<-runone(encode(b),method); chosen<-first
    # Retry failed/nonconvergent gradient runs; no adaptive reduction in starts.
    retry<-isTRUE(nm.fallback) && method!='Nelder-Mead' &&
      (is.null(first$par) || !is.finite(first$value) || !isTRUE(first$convergence==0L) ||
       (method %in% c('BFGS','CG','L-BFGS-B') && first$gradnorm>1e-3*max(1,n*r)))
    if(retry) {
      second<-runone(if(!is.null(first$par) && is.finite(first$value)) encode(first$par) else encode(b),'Nelder-Mead')
      if(!is.null(second$par) && is.finite(second$value) &&
         (is.null(first$par) || !is.finite(first$value) || second$value<=first$value)) chosen<-second
      chosen$counts<-c('function'=sum(first$counts[1],second$counts[1],na.rm=TRUE),
                       'gradient'=sum(first$counts[2],second$counts[2],na.rm=TRUE))
      chosen$retry<-TRUE
    }
    chosen$noptim<-1L+as.integer(retry)
    chosen$initial.par <- b
    chosen
  }
  # Conservative heuristic: agreement in objective AND internal parameters,
  # independent feasible starts, convergence and small gradient per observation.
  # Never claim global optimality; adaptive=FALSE reproduces V2 start strategy.
  runs <- list(); early <- FALSE; agreement <- 0L
  attempted <- 0L; next.check <- min.starts
  eligible <- function(v) !is.null(v$par) && is.finite(v$value) &&
    isTRUE(v$convergence==0L) && is.finite(v$gradnorm) &&
    v$gradnorm <= gradient.tol*max(1,n) &&
    !(identical(penk,'CD') && abs(v$par[3])<1e-5)
  distinct <- function(a,b) max(abs(encode(a)-encode(b)))>1e-6
  for(i in seq_along(starts)) {
    runs[[i]] <- fitone(starts[[i]])
    attempted <- attempted + as.integer(isTRUE(runs[[i]]$attempted))
    if(!isTRUE(adaptive) || attempted<next.check || i==length(starts)) next
    next.check <- next.check + add.starts
    good <- which(vapply(runs,function(v) !is.null(v$par) && is.finite(v$value),logical(1)))
    if(!length(good)) next
    best.now <- runs[[good[which.min(vapply(runs[good],function(v) v$value,numeric(1)))]]]
    if(!eligible(best.now)) next
    # Compare absolute NLL differences; tolerance does not depend on data units.
    matches <- Filter(function(v) eligible(v) &&
      abs(v$value-best.now$value)<=objective.tol &&
      max(abs(v$internal.par-best.now$internal.par))<=parameter.tol,runs)
    unique.starts <- list()
    for(v in matches) {
      if(!length(unique.starts) || all(vapply(unique.starts,function(a) distinct(a,v$initial.par),logical(1))))
        unique.starts[[length(unique.starts)+1L]] <- v$initial.par
    }
    agreement <- length(unique.starts)
    if(agreement>=agree.starts && sum(vapply(runs,function(v) isTRUE(v$attempted),logical(1)))>=min.starts) {
      early <- TRUE; break
    }
  }
  ok <- vapply(runs,function(v) !is.null(v$par) && is.finite(v$value),logical(1))
  ids <- which(ok)
  best <- if(length(ids)) runs[[ids[which.min(vapply(runs[ids],function(v) v$value,numeric(1)))]]] else NULL
  z <- list(trans=FALSE,model=list(mul,sigl,shl,hl),
            link=deparse(substitute(c(mulink,siglink,shlink,hlink))),r=r,
            conv=99L,data=xdat,mle=rep(NA_real_,4L),nllh=Inf)
  penalized <- !is.null(penk) || !is.null(penh)
  if(penalized) z$nllh.pen <- Inf
  z$status <- 'failed'; z$boundary <- NA
  if(!is.null(best)) {
    z$mle <- best$par; z$conv <- best$convergence; z$nllh <- raw(best$par)
    if(penalized) z$nllh.pen <- best$value
    a <- best$par; zz <- (xdat-a[1])/a[2]
    margins <- c(a[2],a[3]-low.xi,kupper-a[3],a[4]+1.5,upper-a[4],5*kappar[2]-a[2],min(1-a[3]*zz))
    if(a[4]<0) margins <- c(margins,1+a[3]*a[4])
    if(r>=2L) margins <- c(margins,a[2]-0.001)
    if(!is.null(penk) && penk=='MS') margins <- c(margins,0.5-abs(a[3]))
    if(!is.null(penh)) margins <- c(margins,(if(penh=='MS') 0.5 else 1.2)-abs(a[4]))
    if(a[4]>0) margins <- c(margins,-expm1(log(a[4])-zz[,r]*.rk4d_logratio_v1(-a[3]*zz[,r])))
    z$boundary <- any(margins<=1e-5)
    z$status <- if(z$conv!=0L) 'nonconverged' else if(z$boundary) 'boundary' else 'converged'
  } else if(isTRUE(fallback)) {
    # Never present the nested model as a successful four-parameter fit.
    ff <- if(exists('rgev.fit.park',mode='function',inherits=TRUE))
      tryCatch(rgev.fit.park(xdat,r=r,num_inits=30,show=FALSE),error=function(e) NULL) else NULL
    if(!is.null(ff) && length(ff$mle)>=3L) {
      a <- c(ff$mle[1:3],0); val <- objective(a)
      if(is.finite(val) && isTRUE(ff$conv==0)) {
        z$mle <- a; z$nllh <- raw(a); z$conv <- 10L; z$status <- 'fallback'
        if(penalized) z$nllh.pen <- val
      }
    }
  }
  z$adaptive <- isTRUE(adaptive)
  z$early.stop <- early
  z$stop.reason <- if(early) 'agreement' else if(isTRUE(adaptive)) 'budget_exhausted' else 'adaptive_disabled'
  z$agreement <- agreement
  z$start.budget <- num_inits
  z$min.starts <- min.starts
  z$add.starts <- add.starts
  z$starts.examined <- length(runs)
  z$warm.used <- warm.used
  z$nstarts <- sum(vapply(runs,function(v) isTRUE(v$attempted),logical(1)))
  z$counts <- c('function'=sum(vapply(runs,function(v) if(is.null(v$counts)) 0 else unname(v$counts[1]),numeric(1)),na.rm=TRUE),
                'gradient'=sum(vapply(runs,function(v) if(is.null(v$counts)) 0 else unname(v$counts[2]),numeric(1)),na.rm=TRUE))
  z$noptim <- sum(vapply(runs,function(v) as.integer(v$noptim),integer(1)))
  z$gradnorm.internal <- if(is.null(best)) NA_real_ else best$gradnorm
  z$optimizer <- if(is.null(best)) NA_character_ else best$method
  z$standardization <- c(center=center,scale=scale)
  if(hessian || sandwich || block.loglik || block.score) {
    inf <- rk4d.inference.park(z$mle,xdat,r,penk,penh,status=z$status,
                               tol=hessian.tol,cond.max=hessian.cond.max,
                               hessian=hessian,sandwich=sandwich,
                               block.loglik=block.loglik,block.score=block.score)
    for(nm in names(inf)) z[[nm]] <- inf[[nm]]
  }
  if(isTRUE(diagnostics)) z$diagnostics <- runs
  z$objective.calls <- objective.calls; z$cache.hits <- cache.hits; z$gradient.calls <- gradient.calls
  z$elapsed <- proc.time()[['elapsed']]-elapsed0
  class(z) <- 'rk4d.fit'
  invisible(z)
}

# Legacy public likelihood wrapper: retain its distinct empirical bounds,
# penalty labels and invalid-value sentinel for callers (e.g. profile code).
rk4d.lik.cvnll.park <- function(a,r=NULL,xdat=NULL,penk=NULL,penh=NULL,penalty=0) {
  x <- .rk4d_data_v1(xdat,r); r <- ncol(x)
  if(length(a)!=4L || any(!is.finite(a))) return(1e6)
  k <- a[3]; h <- a[4]
  if(k< -0.4999 || k>0.999 || h< -1.2 || h>1.2) return(1e6)
  v <- .rk4d_nll_v1(a,x)-.rk4d_logpen_v1(k,h,r,penk,penh,external=TRUE)
  if(is.finite(v)) v else 1e6
}


# ---- V4: statistical inference ----
# Each row of the returned matrix is the unpenalized log-likelihood score.
# Parameters are in original data units; xi = k (Hosking-Wallis convention).
.rk4d_scores_v4 <- function(a,x) {
  n <- nrow(x); r <- ncol(x); j <- seq_len(r-1L)
  if(!is.finite(.rk4d_nll_v1(a,x))) return(matrix(NA_real_,n,4L))
  sc <- a[2]; k <- a[3]; h <- a[4]; z <- (x-a[1])/sc; u <- -k*z
  q <- -z*.rk4d_logratio_v1(u); qr <- q[,r]; D <- 1+u
  qm <- 1/(sc*D); qs <- z/(sc*D); qk <- z^2*.rk4d_ratio_deriv_v2(u)
  if(h==0) { t <- exp(qr); b <- -t; bq <- -t; bh <- -t^2/2 }
  else {
    w <- log(abs(h))+qr
    lf <- if(h>0) { v <- w; i <- w < -log(2); v[i] <- log1p(-exp(w[i])); v[!i] <- log(-expm1(w[!i])); v } else pmax(w,0)+log1p(exp(-abs(w)))
    b <- lf/h; bq <- -exp(qr-lf); bh <- (bq-b)/h
    i <- w<log(1e-4)
    if(any(i)) {t <- exp(qr[i]); v <- -sign(h)*exp(w[i]); b[i] <- -t*.rk4d_logratio_v1(v); bh[i] <- t^2*.rk4d_ratio_deriv_v2(v)}
  }
  out <- cbind((1-k)*rowSums(qm)+(1-r*h)*bq*qm[,r],
    -r/sc+(1-k)*rowSums(qs)+(1-r*h)*bq*qs[,r],
    -rowSums(q)+(1-k)*rowSums(qk)+(1-r*h)*bq*qk[,r],
    -sum(j/(1-j*h))-r*b+(1-r*h)*bh)
  colnames(out) <- c('mu','sigma','k','h'); out
}

# Central differences of analytic gradients, in affine scaled coordinates.
# Two consecutive step sizes must agree; no finite barrier or eigenvalue repair.
.rk4d_hess_v4 <- function(a,x,penk=NULL,penh=NULL,tol=1e-3,cond.max=1e10) {
  r <- ncol(x); d <- c(a[2],a[2],1,1)
  empty <- list(H=matrix(NA_real_,4,4),V=matrix(NA_real_,4,4),
                status='unstable_differences',condition=NA_real_,error=NA_real_,step=NA_real_)
  grad <- function(b) {
    v <- a+d*b
    if(!is.finite(.rk4d_nll_v1(v,x)) || !is.finite(.rk4d_logpen_v1(v[3],v[4],r,penk,penh))) return(rep(NA_real_,4))
    d*(.rk4d_grad_v2(v,x)-.rk4d_pen_grad_v2(v[3],v[4],r,penk,penh))
  }
  prev <- NULL
  for(step in 1e-3*2^-(0:15)) {
    H <- matrix(NA_real_,4,4)
    for(j in 1:4) {
      v <- numeric(4); v[j] <- step
      # Never differentiate through the CD kink.
      if(identical(penk,'CD') && j==3 && abs(a[3])<=step) next
      H[,j] <- (grad(v)-grad(-v))/(2*step)
    }
    if(any(!is.finite(H))) {prev <- NULL; next}
    asym <- max(abs(H-t(H)))/max(1,max(abs(H)))
    if(!is.null(prev)) {
      err <- max(abs(H-prev))/max(1,max(abs(H)))
      if(err<=tol && asym<=tol) {
        H <- (H+t(H))/2; E <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
        out <- empty; out$H <- H/outer(d,d); out$error <- max(err,asym); out$step <- step
        out$condition <- if(min(E)>0) max(E)/min(E) else Inf
        out$status <- if(min(E)<=0) 'nonpositive' else if(out$condition>cond.max) 'ill_conditioned' else 'ok'
        if(out$status=='ok') {
          V <- tryCatch(chol2inv(chol(H))*outer(d,d),error=function(e) NULL)
          if(is.null(V) || any(!is.finite(V)) || any(diag(V)<=0)) out$status <- 'inverse_failed' else out$V <- V
        }
        return(out)
      }
    }
    prev <- H
  }
  empty
}

# Per-block mathematical log likelihood, independent of empirical search bounds.
.rk4d_block_loglik_v41 <- function(a,x) {
  n <- nrow(x); r <- ncol(x); j <- seq_len(r-1L)
  if(!is.finite(.rk4d_nll_v1(a,x))) return(rep(NA_real_,n))
  sc <- a[2]; k <- a[3]; h <- a[4]
  z <- (x-a[1])/sc; q <- -z*.rk4d_logratio_v1(-k*z); qr <- q[,r]
  if(h==0) b <- -exp(qr) else {
    w <- log(abs(h))+qr
    if(h>0) {
      lf <- w; i <- w < -log(2)
      lf[i] <- log1p(-exp(w[i])); lf[!i] <- log(-expm1(w[!i]))
    } else lf <- pmax(w,0)+log1p(exp(-abs(w)))
    b <- lf/h; i <- w < log(1e-5)
    if(any(i)) b[i] <- -exp(qr[i])*.rk4d_logratio_v1(-sign(h)*exp(w[i]))
  }
  out <- rep(-r*log(sc)+sum(log1p(-j*h)),n)
  if(k!=1) out <- out+(1-k)*rowSums(q)
  if(1-r*h!=0) out <- out+(1-r*h)*b
  out
}

# Public block contributions at any feasible supplied parameter (no fitting).
rk4d.block.loglik.park <- function(a,xdat,r=NULL) {
  .rk4d_block_loglik_v41(a,.rk4d_data_v1(xdat,r))
}
rk4d.block.score.park <- function(a,xdat,r=NULL) {
  .rk4d_scores_v4(a,.rk4d_data_v1(xdat,r))
}

# Standalone inference for an existing fit: no optimization.
# sandwich=TRUE necessarily computes Hessian curvature as well.
# Blocks are unpenalized and returned in original parameter units.
# A feasible boundary or nonconverged fit can still have block contributions;
# these are diagnostic only, not valid inferential standard errors.
rk4d.inference.park <- function(a,xdat,r=NULL,penk=NULL,penh=NULL,
                                status='converged',tol=1e-3,cond.max=1e10,
                                hessian=TRUE,sandwich=FALSE,
                                block.loglik=FALSE,block.score=FALSE) {
  x <- .rk4d_data_v1(xdat,r); r <- ncol(x); n <- nrow(x)
  for(flag in list(hessian,sandwich,block.loglik,block.score))
    if(!is.logical(flag) || length(flag)!=1L || is.na(flag)) stop('Inference options must be TRUE or FALSE')
  if(length(tol)!=1L || !is.finite(tol) || tol<=0 || length(cond.max)!=1L || !is.finite(cond.max) || cond.max<=1) stop('Invalid Hessian controls')
  if(!is.null(penk) && !penk %in% c('CD','MS')) stop('Unknown penk')
  if(!is.null(penh) && !penh %in% c('MS','MSa')) stop('Unknown penh')
  M <- matrix(NA_real_,4,4); v <- rep(NA_real_,4)
  out <- list(); S <- NULL
  if(block.loglik) out$block.loglik <- .rk4d_block_loglik_v41(a,x)
  if(block.score) {
    S <- .rk4d_scores_v4(a,x); colnames(S) <- c('mu','sigma','k','h')
    out$block.score <- S
  }
  if(!hessian && !sandwich) return(out)
  penalized <- !is.null(penk) || !is.null(penh)
  out <- c(out,list(hessian=M,cov=M,se=v,gradient=v,hessian.status='not_available',
    hessian.type=if(penalized) 'penalized objective (inverse curvature only)' else 'unpenalized negative log likelihood',
    hessian.unpen=M,hessian.unpen.status='not_available',hessian.condition=NA_real_,
    hessian.error=NA_real_,hessian.step=NA_real_,
    inference.note='Conditional on fixed r and model; regularity and coverage are not certified.'))
  if(sandwich) {
    out$cov.sandwich <- M; out$se.sandwich <- v
    out$sandwich.status <- 'not_available'
  }
  if(!identical(status,'converged') || !is.finite(.rk4d_nll_v1(a,x))) return(out)
  H0 <- .rk4d_hess_v4(a,x,tol=tol,cond.max=cond.max)
  out$hessian.unpen <- H0$H; out$hessian.unpen.status <- H0$status
  if(identical(penk,'CD') && abs(a[3])<1e-5) {out$hessian.status <- 'penalty_kink'; return(out)}
  H <- if(penalized) .rk4d_hess_v4(a,x,penk,penh,tol,cond.max) else H0
  out$hessian <- H$H; out$cov <- H$V; out$se <- sqrt(diag(H$V)); out$hessian.status <- H$status
  out$hessian.condition <- H$condition; out$hessian.error <- H$error; out$hessian.step <- H$step
  out$gradient <- .rk4d_grad_v2(a,x)-.rk4d_pen_grad_v2(a[3],a[4],r,penk,penh)
  if(sandwich) {
    if(H$status!='ok') out$sandwich.status <- 'invalid_hessian'
    else if(n<=4L) out$sandwich.status <- 'insufficient_blocks'
    else {
      if(is.null(S)) S <- .rk4d_scores_v4(a,x)
      out$sandwich.status <- 'nonfinite_scores'
      if(all(is.finite(S))) {
        S <- sweep(S,2,colMeans(S)); V <- H$V %*% crossprod(S) %*% H$V
        out$sandwich.status <- 'invalid_covariance'
        if(all(is.finite(V)) && all(diag(V)>=0)) {
          out$cov.sandwich <- V; out$se.sandwich <- sqrt(diag(V)); out$sandwich.status <- 'ok'
        }
      }
    }
  }
  out
}
