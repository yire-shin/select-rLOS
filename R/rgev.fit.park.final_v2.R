# Fast defaults; existing joint objective/gradient cache retained.
# Stationary rGEV MLE; public shape k is Hosking (-Coles xi).
# Independent engine, base R with optional lmomco initialization.
.rgev_data <- function(xdat,r=NULL) {
  if(is.null(xdat)) stop("xdat is required")
  if(is.null(dim(xdat))) xdat <- matrix(xdat,ncol=1L)
  x <- as.matrix(xdat)
  if(is.null(r)) r <- ncol(x)
  if(length(r)!=1L || !is.finite(r) || r!=floor(r) || r<1 || r>ncol(x)) stop('Invalid r')
  x <- x[,seq_len(r),drop=FALSE]
  if(!is.numeric(x) || !nrow(x) || any(!is.finite(x))) stop('Selected columns must contain complete finite numeric blocks')
  if(r>1 && any(x[,-1,drop=FALSE]>x[,-r,drop=FALSE])) stop('Rows must be in decreasing order (ties allowed)')
  x
}
.rgev_ratio <- function(u) {
  v <- u; i <- abs(u)<1e-4; t <- u[i]
  v[i] <- 1+t*(-1/2+t*(1/3+t*(-1/4+t*(1/5-t/6))))
  v[!i] <- log1p(u[!i])/u[!i]; v
}
.rgev_ratio_deriv <- function(u) {
  v <- u; i <- abs(u)<1e-4; t <- u[i]
  v[i] <- -1/2+t*(2/3+t*(-3/4+t*(4/5-t*5/6)))
  v[!i] <- (u[!i]/(1+u[!i])-log1p(u[!i]))/u[!i]^2; v
}
.rgev_eval <- function(a,x,score=FALSE,block=FALSE) {
  n <- nrow(x); r <- ncol(x)
  bad <- list(nll=Inf,grad=rep(NA_real_,3L),ll=rep(NA_real_,n),score=matrix(NA_real_,n,3L))
  if(length(a)!=3L || any(!is.finite(a)) || a[2]<=0) return(bad)
  s <- a[2]; k <- a[3]; z <- (x-a[1])/s; u <- -k*z
  if(any(!is.finite(u)) || any(u<= -1)) return(bad)
  q <- -z*.rgev_ratio(u); qr <- q[,r]
  t <- exp(qr)
  ll <- -r*log(s)+(1-k)*rowSums(q)-t
  if(any(!is.finite(ll)) || !is.finite(sum(ll))) return(bad)
  out <- list(nll=-sum(ll)); if(block) out$ll <- ll
  if(score) {
    D <- 1+u; qm <- 1/(s*D); qs <- z*qm; qk <- z^2*.rgev_ratio_deriv(u)
    w <- t
    S <- cbind(mu=(1-k)*rowSums(qm)-w*qm[,r],
               sigma=-r/s+(1-k)*rowSums(qs)-w*qs[,r],
               k=-rowSums(q)+(1-k)*rowSums(qk)-w*qk[,r])
    out$grad <- -colSums(S); if(block) out$score <- S
  }
  out
}
rgev.lik.cvnll.park <- function(a,r=NULL,xdat=NULL,invalid=1e6) {
  v <- .rgev_eval(a,.rgev_data(xdat,r))$nll
  if(is.finite(v)) v else invalid
}
rgev.block.loglik.park <- function(a,xdat,r=NULL) .rgev_eval(a,.rgev_data(xdat,r),block=TRUE)$ll
rgev.block.score.park <- function(a,xdat,r=NULL) .rgev_eval(a,.rgev_data(xdat,r),score=TRUE,block=TRUE)$score
.rgev_inference <- function(a,x,fixed=FALSE,status='converged',hessian=FALSE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,tol=1e-3,cond.max=1e10) {
  p <- if(fixed) 2L else 3L; idx <- seq_len(p); out <- list()
  aa <- function(v) if(fixed) c(v,0) else v
  if(block.loglik || block.score || sandwich) {
    ev <- .rgev_eval(aa(a),x,score=block.score||sandwich,block=TRUE)
    if(block.loglik) out$block.loglik <- ev$ll
    if(block.score) out$block.score <- ev$score[,idx,drop=FALSE]
  }
  if(!hessian && !sandwich) return(out)
  out$hessian <- out$cov <- matrix(NA_real_,p,p); out$se <- rep(NA_real_,p)
  out$hessian.status <- 'not_interior_converged'; out$hessian.condition <- out$hessian.error <- out$hessian.step <- NA_real_
  if(sandwich) {out$cov.sandwich <- out$cov; out$se.sandwich <- out$se; out$sandwich.status <- out$hessian.status}
  if(status!='converged' || any(!is.finite(a)) || a[2]<=0) return(out)
  d <- c(a[2],a[2],1)[idx]; prev <- NULL
  grad <- function(v) d*.rgev_eval(aa(a+d*v),x,score=TRUE)$grad[idx]
  out$hessian.status <- 'unstable_differences'
  for(step in 1e-3*2^-(0:15)) {
    H <- sapply(idx,function(j) {v <- numeric(p); v[j] <- step; (grad(v)-grad(-v))/(2*step)})
    if(any(!is.finite(H))) {prev <- NULL; next}
    asym <- max(abs(H-t(H)))/max(1,max(abs(H)))
    if(!is.null(prev)) {
      err <- max(abs(H-prev))/max(1,max(abs(H)))
      if(max(err,asym)<=tol) {
        H <- (H+t(H))/2; E <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
        out$hessian <- H/outer(d,d); out$hessian.error <- max(err,asym); out$hessian.step <- step
        out$hessian.condition <- if(min(E)>0) max(E)/min(E) else Inf
        out$hessian.status <- if(min(E)<=0) 'nonpositive' else if(out$hessian.condition>cond.max) 'ill_conditioned' else 'ok'
        if(out$hessian.status=='ok') {out$cov <- solve(H)*outer(d,d); out$se <- sqrt(diag(out$cov))}
        break
      }
    }
    prev <- H
  }
  if(sandwich) {
    out$sandwich.status <- out$hessian.status
    if(out$hessian.status=='ok') {
      S <- ev$score[,idx,drop=FALSE]; S <- sweep(S,2,colMeans(S))
      V <- out$cov %*% crossprod(S) %*% out$cov
      out$cov.sandwich <- (V+t(V))/2; out$se.sandwich <- sqrt(pmax(diag(V),0))
    }
  }
  out
}
rgev.inference.park <- function(a,xdat,r=NULL,status='converged',hessian=TRUE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,hessian.tol=1e-3,hessian.cond.max=1e10) {
  .rgev_inference(a,.rgev_data(xdat,r),FALSE,status,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max)
}
.rgev_fit <- function(x,r,fixed,init,start.para,num_inits,method,maxit,lower,upper,low.xi,adaptive,min.starts,add.starts,agree.starts,objective.tol,parameter.tol,gradient.tol,standardize,logscale,gradient,nm.fallback,reltol,diagnostics,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max,boundary.tol,control) {
  t0 <- proc.time()[['elapsed']]; n <- nrow(x); p <- if(fixed) 2L else 3L; idx <- seq_len(p)
  ints <- c(num_inits,min.starts,add.starts,agree.starts,maxit)
  if(any(!is.finite(ints)) || any(ints<1) || any(ints!=floor(ints))) stop('Invalid iteration/start settings')
  if(any(!is.finite(c(objective.tol,parameter.tol,gradient.tol,boundary.tol,reltol,hessian.tol,hessian.cond.max))) || any(c(objective.tol,parameter.tol,gradient.tol,boundary.tol,reltol,hessian.tol)<=0) || hessian.cond.max<=1) stop('Invalid tolerances')
  if(!method %in% c('BFGS','Nelder-Mead','L-BFGS-B','CG')) stop('Unsupported optimizer')
  if(length(lower)!=p || length(upper)!=p || anyNA(c(lower,upper))) stop('Invalid bounds')
  lower[2] <- max(0,lower[2]); if(!fixed) {lower[3] <- max(lower[3],low.xi)}
  if(any(lower>=upper)) stop('Empty parameter bounds')
  if(length(init)!=p || any(!is.finite(init)) || init[2]<=0) stop('Invalid initial parameters')
  center <- if(standardize) mean(x[,1]) else 0; scale <- if(standardize) sd(x[,1]) else 1
  if(!is.finite(scale)||scale<=0) scale <- init[2]
  xs <- (x-center)/scale
  aa <- function(a) if(fixed) c(a,0) else a
  encode <- function(a) c((a[1]-center)/scale,if(logscale) log(a[2]/scale) else a[2]/scale,a[-c(1,2)])
  decode <- function(b) c(center+scale*b[1],scale*(if(logscale) exp(b[2]) else b[2]),b[-c(1,2)])
  feasible <- function(a) length(a)==p && all(is.finite(a)) && a[2]>0 && all(a>=lower & a<=upper) && (fixed || (a[3]>low.xi && a[3]<upper[3]))
  raw <- function(a) if(feasible(a)) .rgev_eval(aa(a),x)$nll else Inf
  cache <- new.env(parent=emptyenv()); cache$b <- NULL
  eval2 <- function(b) {
    if(identical(b,cache$b)) return(cache$v)
    a <- decode(b); sc <- if(logscale) exp(b[2]) else b[2]
    v <- if(feasible(a)) .rgev_eval(aa(c(b[1],sc,b[-c(1,2)])),xs,score=TRUE) else list(nll=Inf,grad=rep(NA_real_,3))
    v$grad <- v$grad[idx]; if(logscale) v$grad[2] <- v$grad[2]*sc
    cache$b <- b; cache$v <- v; v
  }
  fn <- function(b) eval2(b)$nll; gr <- function(b) eval2(b)$grad
  # The original empirical shape limits are strict. Interior epsilon is used only for box optimizer.
  lo <- lower; hi <- upper
  if(!fixed) {lo[3] <- max(lo[3],low.xi+1e-9); hi[3] <- hi[3]-(if(is.finite(hi[3])) 1e-9 else 0)}
  if(lo[2]==0) lo[2] <- max(.Machine$double.xmin,scale*1e-12)
  blo <- encode(lo); bhi <- encode(hi)
  # Scale-aware random perturbations; include an exact shape-zero start.
  starts <- list(init)
  if(num_inits>=2L) starts[[2L]] <- if(fixed) c(median(x[,1]),init[2]) else c(init[1:2],0)
  if(num_inits>=3L) for(i in seq.int(3L,num_inits)) starts[[i]] <- init+c(rnorm(1,sd=0.5*init[2]),abs(rnorm(1,sd=0.5*init[2])),if(!fixed) runif(1,-.5,.5)-init[3] else numeric())
  warm.used <- !is.null(start.para) && is.finite(raw(start.para))
  if(warm.used) starts <- head(c(list(as.numeric(start.para)),starts),num_inits)
  repair <- function(a) {
    if(is.finite(raw(a))) return(a)
    for(k in if(fixed) 0 else unique(c(a[3],0,-.1,.1))) for(m in c(1,2,4,8)) {
      b <- c(min(max(a[1],lo[1]),hi[1]),min(max(init[2]*m,lo[2]),hi[2]),if(!fixed) min(max(k,lo[3]),hi[3]) else numeric())
      if(is.finite(raw(b))) return(b)
    }
    NULL
  }
  margin <- function(a) {
    b <- encode(a); u <- 1-aa(a)[3]*(x-a[1])/a[2]
    min(c(b-blo,bhi-b,min(u)),na.rm=TRUE)
  }
  # Project only explicit box constraints, never the parameter-dependent data support.
  normgrad <- function(b,g) {
    if(any(!is.finite(g))) return(Inf)
    a <- decode(b); if(min(1-aa(a)[3]*(x-a[1])/a[2])<=boundary.tol) return(max(abs(g)))
    g[(b-blo<=boundary.tol)&g>0] <- 0; g[(bhi-b<=boundary.tol)&g<0] <- 0
    max(abs(g))
  }
  run <- function(b,m) {
    # Avoid nonfinite trial gradients in box optimization by falling back on failure.
    f <- if(m=='L-BFGS-B') function(v) {z<-fn(v); if(is.finite(z)) z else 1e100} else fn
    g <- if(gradient && m!='Nelder-Mead') gr else NULL
    ctl <- modifyList(list(maxit=maxit,reltol=reltol),control)
    if(m=='L-BFGS-B') {ctl$reltol <- NULL; if(is.null(ctl$factr)) ctl$factr <- reltol/.Machine$double.eps; if(is.null(ctl$pgtol)) ctl$pgtol <- gradient.tol*n}
    tryCatch({
      o <- if(m=='L-BFGS-B') optim(b,f,g,method=m,lower=blo,upper=bhi,control=ctl) else optim(b,f,g,method=m,control=ctl)
      o$internal.par <- o$par; o$par <- decode(o$par); o$value <- raw(o$par); o$method <- m
      gg <- if(is.finite(o$value)) gr(o$internal.par) else rep(NA_real_,p)
      o$gradnorm <- if(is.finite(o$value)) max(abs(gg)) else Inf
      o$projected.gradnorm <- if(is.finite(o$value)) normgrad(o$internal.par,gg) else Inf
      o
    },error=function(e) list(error=conditionMessage(e),method=m,value=Inf,convergence=99L,projected.gradnorm=Inf))
  }
  fitone <- function(a) {
    a <- repair(a); if(is.null(a)) return(list(value=Inf,attempted=FALSE,noptim=0L))
    first <- run(encode(a),method); best <- first
    retry <- nm.fallback && method!='Nelder-Mead' && (!is.finite(first$value)||first$convergence!=0L||first$projected.gradnorm>1e-3*n)
    if(retry) {
      second <- run(if(is.finite(first$value)) first$internal.par else encode(a),'Nelder-Mead')
      if(is.finite(second$value) && second$value<=first$value) best <- second
      best$counts <- c(sum(first$counts[1],second$counts[1],na.rm=TRUE),sum(first$counts[2],second$counts[2],na.rm=TRUE))
    }
    best$noptim <- 1L+as.integer(retry); best$attempted <- TRUE; best$initial.par <- a; best
  }
  eligible <- function(v) is.finite(v$value)&&isTRUE(v$convergence==0L)&&is.finite(v$projected.gradnorm)&&v$projected.gradnorm<=gradient.tol*n
  runs <- list(); early <- FALSE; agreement <- 0L; attempted <- 0L; next.check <- min.starts
  for(i in seq_along(starts)) {
    runs[[i]] <- fitone(starts[[i]]); attempted <- attempted+as.integer(runs[[i]]$attempted)
    if(!adaptive || attempted<next.check || i==length(starts)) next
    next.check <- next.check+add.starts
    vals <- vapply(runs,function(v) v$value,numeric(1)); b <- runs[[which.min(vals)]]
    if(!eligible(b)) next
    matches <- Filter(function(v) eligible(v)&&abs(v$value-b$value)<=objective.tol&&max(abs(v$internal.par-b$internal.par))<=parameter.tol,runs)
    uniq <- list(); for(v in matches) if(!length(uniq)||all(vapply(uniq,function(u) max(abs(encode(u)-encode(v$initial.par)))>1e-6,logical(1)))) uniq[[length(uniq)+1L]] <- v$initial.par
    agreement <- length(uniq); if(agreement>=agree.starts) {early <- TRUE; break}
  }
  vals <- vapply(runs,function(v) v$value,numeric(1)); best <- if(any(is.finite(vals))) runs[[which.min(vals)]] else NULL
  a <- if(is.null(best)) rep(NA_real_,p) else best$par
  boundary <- if(is.null(best)) NA else margin(a)<=boundary.tol
  conv <- if(is.null(best)) 99L else best$convergence
  status <- if(is.null(best)) 'failed' else if(conv!=0L) 'nonconverged' else if(!eligible(best)) 'gradient_not_small' else if(boundary) 'boundary' else 'converged'
  out <- list(conv=conv,nllh=if(is.null(best)) Inf else best$value,data=x,mle=a,vals=matrix(a,nrow=1),r=r,status=status,boundary=boundary,adaptive=adaptive,early.stop=early,stop.reason=if(early) 'agreement' else if(adaptive) 'budget_exhausted' else 'adaptive_disabled',agreement=agreement,start.budget=num_inits,min.starts=min.starts,add.starts=add.starts,starts.examined=length(runs),warm.used=warm.used,nstarts=attempted,noptim=sum(vapply(runs,function(v) v$noptim,integer(1))),gradnorm.internal=if(is.null(best)) NA_real_ else best$gradnorm,projected.gradnorm.internal=if(is.null(best)) NA_real_ else best$projected.gradnorm,optimizer=if(is.null(best)) NA_character_ else best$method,standardization=c(center=center,scale=scale))
  out$counts <- setNames(sapply(1:2,function(j) sum(vapply(runs,function(v) if(is.null(v$counts)) 0 else as.numeric(v$counts[j]),numeric(1)),na.rm=TRUE)),c('function','gradient'))
  if(hessian||sandwich||block.loglik||block.score) out <- c(out,.rgev_inference(a,x,fixed,status,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max))
  if(diagnostics) out$diagnostics <- runs
  out$elapsed <- proc.time()[['elapsed']]-t0; out
}
.rgev_init <- function(x,fixed) {
  s <- sd(x[,1])*sqrt(6)/pi; if(!is.finite(s)||s<=0) s <- max(1,abs(median(x[,1]))*.1)
  a <- if(requireNamespace('lmomco',quietly=TRUE)) tryCatch(lmomco::pargev(lmomco::lmoms(x[,1]))$para,error=function(e) NULL) else NULL
  if(length(a)!=3||any(!is.finite(a))||a[2]<=0) a <- c(mean(x[,1])-.5772156649*s,s,0)
  as.numeric(a[seq_len(if(fixed) 2 else 3)])
}

# Stable quantile in Hosking convention; used by legacy wrappers.
.rgev_quantile <- function(prob,a) {
  if(is.null(prob)) return(numeric())
  if(any(!is.finite(prob)|prob<=0|prob>=1)) stop('Probabilities must lie in (0,1)')
  L <- log(-log(prob)); k <- a[3]
  a[1]+a[2]*(if(k==0) -L else -expm1(k*L)/k)
}
# First six legacy positional arguments retained. Default budget now 20 (formerly 10).
rgev.fit.park <- function(xdat=NULL,r=NULL,num_inits=5,reltol=1e-5,show=FALSE,start.para=NULL,
 method='BFGS',maxit=300,low.xi=-.7,upper.xi=1,adaptive=TRUE,min.starts=2,add.starts=1,
 agree.starts=2,objective.tol=1e-3,parameter.tol=2e-3,gradient.tol=1e-4,
 standardize=TRUE,logscale=TRUE,gradient=TRUE,nm.fallback=FALSE,diagnostics=FALSE,
 hessian=FALSE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,hessian.tol=1e-3,
 hessian.cond.max=1e10,boundary.tol=1e-4,muinit=NULL,siginit=NULL,shinit=NULL,...){
 x <- .rgev_data(xdat,r)
 if(nrow(x)<2L || length(unique(as.vector(x)))<2L) stop('At least two blocks and nonconstant data required')
 init <- .rgev_init(x,FALSE)
 if(!is.null(muinit)) init[1] <- muinit
 if(!is.null(siginit)) init[2] <- siginit
 if(!is.null(shinit)) init[3] <- shinit
 z <- .rgev_fit(x,ncol(x),FALSE,init,start.para,num_inits,method,maxit,c(-Inf,0,low.xi),c(Inf,Inf,upper.xi),low.xi,adaptive,min.starts,add.starts,agree.starts,objective.tol,parameter.tol,gradient.tol,standardize,logscale,gradient,nm.fallback,reltol,diagnostics,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max,boundary.tol,list(...))
 z$rmle.theta <- z$mle; z$rmle.rl <- if(all(is.finite(z$mle))) .rgev_quantile(.99,z$mle) else NA_real_
 z$regularity.warning <- if(all(is.finite(z$mle)) && z$mle[3]>=0.5) "k >= 0.5: standard likelihood asymptotics may fail" else NULL
 z$nsample <- nrow(x); z$trans <- FALSE; z$model <- list(NULL,NULL,NULL); z$link <- 'c(identity, identity, identity)'
 class(z) <- 'rgev.fit'; if(show) print(z[c('conv','nllh','mle','r','status')]); invisible(z)
}
# Compatibility wrappers: rgevmle and gev.max return Hosking shape.
rgevmle.park <- function(xdat,numr=NULL,ntry=10,lowb=-1,reltol=1e-6,const=TRUE,qpro=NULL,start.para=NULL,...) {
 z <- rgev.fit.park(xdat,numr,ntry,reltol,FALSE,start.para,low.xi=if(isTRUE(const)) lowb else -Inf,upper.xi=if(isTRUE(const)) 1 else Inf,...)
 z$rmle.rl <- if(all(is.finite(z$mle))) .rgev_quantile(qpro,z$mle) else rep(NA_real_,length(qpro)); z
}
gev.max.consT <- function(xdat,ntry=10,lowb=-1,reltol=1e-6,const=TRUE,start.para=NULL,...) {
 rgev.fit.park(xdat,1,ntry,reltol,FALSE,start.para,low.xi=if(isTRUE(const)) lowb else -Inf,upper.xi=if(isTRUE(const)) 1 else Inf,...)
}
ginit.max <- function(data,ntry) {
 x <- .rgev_data(data,1); a <- .rgev_init(x,FALSE)
 if(length(ntry)!=1 || !is.finite(ntry) || ntry<1 || ntry!=floor(ntry)) stop('Invalid ntry')
 out <- matrix(a,ntry,3,byrow=TRUE)
 if(ntry>1) {j <- 2:ntry; out[j,1] <- a[1]+rnorm(ntry-1,sd=5); out[j,2] <- abs(a[2]+rnorm(ntry-1,5,5))+1; out[j,3] <- runif(ntry-1,-.5,.5)}
 out
}
# Legacy low-level interface uses Coles sign for both input and output.
rlarg.fit.consT.stnry <- function(xdat,r=NULL,init=NULL,ydat=NULL,mul=NULL,sigl=NULL,shl=NULL,
 mulink=identity,siglink=identity,shlink=identity,muinit=NULL,siginit=NULL,shinit=NULL,show=TRUE,
 method='Nelder-Mead',maxit=1000,lowb=-1,const=NULL,reltol=1e-6,...) {
 if(!is.null(ydat)||length(mul)||length(sigl)||length(shl)||!identical(mulink,identity)||!identical(siglink,identity)||!identical(shlink,identity)) stop('Stationary identity-link models only')
 if(!is.null(init)) {
   if(length(init)!=3L || any(!is.finite(init)) || init[2]<=0) stop("Invalid Coles initial parameters")
   init[3] <- -init[3]; muinit <- init[1]; siginit <- init[2]; shinit <- -init[3]
 }
 z <- rgev.fit.park(xdat,r,1,reltol,FALSE,init,method=method,maxit=maxit,low.xi=if(isTRUE(const)) lowb else -Inf,upper.xi=if(isTRUE(const)) 1 else Inf,adaptive=FALSE,muinit=muinit,siginit=siginit,shinit=if(is.null(shinit)) NULL else -shinit,...)
 z$mle[3] <- -z$mle[3]; z$vals[1,3] <- -z$vals[1,3]; z$rmle.theta <- NULL; z$rmle.rl <- NULL
 class(z) <- 'rlarg.fit'; if(show) print(z[c('conv','nllh','mle','r','status')]); invisible(z)
}
