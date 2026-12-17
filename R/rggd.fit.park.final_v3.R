# V3: optional MS/MSa h penalty, same r-weighted definition as rK4D.
# Fast defaults; existing joint objective/gradient cache retained.
# Stationary rGGD and nested rGD maximum likelihood, final candidate.
# Hosking convention: k=0, free h. No ED tests or random generators.
# Optional lmomco initialization; all other operations use base R.
.rggd_data <- function(xdat,r=NULL) {
  if(is.null(dim(xdat))) xdat <- matrix(xdat,ncol=1L)
  x <- as.matrix(xdat)
  if(is.null(r)) r <- ncol(x)
  if(length(r)!=1L || !is.finite(r) || r!=floor(r) || r<1 || r>ncol(x)) stop('Invalid r')
  x <- x[,seq_len(r),drop=FALSE]
  if(!is.numeric(x) || !nrow(x) || any(!is.finite(x))) stop('Selected columns must contain complete finite numeric blocks')
  if(r>1 && any(x[,-1,drop=FALSE]>x[,-r,drop=FALSE])) stop('Rows must be in decreasing order (ties allowed)')
  x
}
.rggd_ratio <- function(u) {
  v <- u; i <- abs(u)<1e-4; t <- u[i]
  v[i] <- 1+t*(-1/2+t*(1/3+t*(-1/4+t*(1/5-t/6))))
  v[!i] <- log1p(u[!i])/u[!i]; v
}
.rggd_ratio_deriv <- function(u) {
  v <- u; i <- abs(u)<1e-4; t <- u[i]
  v[i] <- -1/2+t*(2/3+t*(-3/4+t*(4/5-t*5/6)))
  v[!i] <- (u[!i]/(1+u[!i])-log1p(u[!i]))/u[!i]^2; v
}
# a = (mu, sigma, h); k is identically zero.
.rggd_eval <- function(a,x,score=FALSE,block=FALSE) {
 n <- nrow(x); r <- ncol(x)
 bad <- list(nll=Inf,grad=rep(NA_real_,3L),ll=rep(NA_real_,n),score=matrix(NA_real_,n,3L))
 if(length(a)!=3L || any(!is.finite(a)) || a[2]<=0) return(bad)
 s <- a[2]; h <- a[3]; j <- seq_len(r)-1; C <- 1-j*h
 if(any(C<=0)) return(bad)
 z <- (x-a[1])/s; t <- exp(-z[,r]); u <- -h*t
 if(any(!is.finite(t)) || any(!is.finite(u)) || any(u<= -1)) return(bad)
 B <- -t*.rggd_ratio(u)
 ll <- sum(log1p(-j*h))-r*log(s)-rowSums(z)+(1-r*h)*B
 if(any(!is.finite(ll)) || !is.finite(sum(ll))) return(bad)
 out <- list(nll=-sum(ll)); if(block) out$ll <- ll
 if(score) {
  D <- 1+u; w <- (1-r*h)*t/D
  S <- cbind(mu=(r-w)/s, sigma=(-r+rowSums(z)-w*z[,r])/s,
    h=-sum(j/C)-r*B+(1-r*h)*t^2*.rggd_ratio_deriv(u))
  out$grad <- -colSums(S); if(block) out$score <- S
 }
 out
}
rggd.lik.cvnll.park <- function(a,r=NULL,xdat=NULL,invalid=1e6) {
  v <- .rggd_eval(a,.rggd_data(xdat,r))$nll
  if(is.finite(v)) v else invalid
}
rgd.lik.cvnll.park <- function(a,r=NULL,xdat=NULL,invalid=1e6) {
  if(length(a)!=2L) return(invalid)
  rggd.lik.cvnll.park(c(a,0),r,xdat,invalid)
}
rggd.block.loglik.park <- function(a,xdat,r=NULL) .rggd_eval(a,.rggd_data(xdat,r),block=TRUE)$ll
rggd.block.score.park <- function(a,xdat,r=NULL) .rggd_eval(a,.rggd_data(xdat,r),score=TRUE,block=TRUE)$score
.rggd_inference <- function(a,x,fixed=FALSE,status='converged',hessian=FALSE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,tol=1e-3,cond.max=1e10) {
  p <- if(fixed) 2L else 3L; idx <- seq_len(p); out <- list()
  aa <- function(v) if(fixed) c(v,0) else v
  if(block.loglik || block.score || sandwich) {
    ev <- .rggd_eval(aa(a),x,score=block.score||sandwich,block=TRUE)
    if(block.loglik) out$block.loglik <- ev$ll
    if(block.score) out$block.score <- ev$score[,idx,drop=FALSE]
  }
  if(!hessian && !sandwich) return(out)
  out$hessian <- out$cov <- matrix(NA_real_,p,p); out$se <- rep(NA_real_,p)
  out$hessian.status <- 'not_interior_converged'; out$hessian.condition <- out$hessian.error <- out$hessian.step <- NA_real_
  if(sandwich) {out$cov.sandwich <- out$cov; out$se.sandwich <- out$se; out$sandwich.status <- out$hessian.status}
  if(status!='converged' || any(!is.finite(a)) || a[2]<=0) return(out)
  d <- c(a[2],a[2],1)[idx]; prev <- NULL
  grad <- function(v) d*.rggd_eval(aa(a+d*v),x,score=TRUE)$grad[idx]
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
rggd.inference.park <- function(a,xdat,r=NULL,status='converged',hessian=TRUE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,hessian.tol=1e-3,hessian.cond.max=1e10) {
  .rggd_inference(a,.rggd_data(xdat,r),FALSE,status,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max)
}
rgd.inference.park <- function(a,xdat,r=NULL,status='converged',hessian=TRUE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,hessian.tol=1e-3,hessian.cond.max=1e10) {
  .rggd_inference(a,.rggd_data(xdat,r),TRUE,status,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max)
}
.rggd_fit <- function(x,r,fixed,init,start.para,num_inits,method,maxit,lower,upper,low.h,adaptive,min.starts,add.starts,agree.starts,objective.tol,parameter.tol,gradient.tol,standardize,logscale,gradient,nm.fallback,reltol,diagnostics,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max,boundary.tol,control,penh=NULL) {
  t0 <- proc.time()[['elapsed']]; n <- nrow(x); p <- if(fixed) 2L else 3L; idx <- seq_len(p)
  if(!is.null(penh) && (fixed || length(penh)!=1L || !penh %in% c('MS','MSa'))) stop('Invalid h penalty')
  A <- if(identical(penh,'MS')) .5 else 1.2
  logpen <- function(a) {
    if(is.null(penh)) return(0)
    h <- a[3]; if(!is.finite(h) || abs(h)>=A) return(-Inf)
    r*(stats::dbeta((h+A)/(2*A),6,9,log=TRUE)-log(2*A))
  }
  ints <- c(num_inits,min.starts,add.starts,agree.starts,maxit)
  if(any(!is.finite(ints)) || any(ints<1) || any(ints!=floor(ints))) stop('Invalid iteration/start settings')
  if(any(!is.finite(c(objective.tol,parameter.tol,gradient.tol,boundary.tol,reltol,hessian.tol,hessian.cond.max))) || any(c(objective.tol,parameter.tol,gradient.tol,boundary.tol,reltol,hessian.tol)<=0) || hessian.cond.max<=1) stop('Invalid tolerances')
  if(!method %in% c('BFGS','Nelder-Mead','L-BFGS-B','CG')) stop('Unsupported optimizer')
  if(length(lower)!=p || length(upper)!=p || anyNA(c(lower,upper))) stop('Invalid bounds')
  lower[2] <- max(0,lower[2]); if(!fixed) {lower[3] <- max(lower[3],low.h); upper[3] <- min(upper[3],if(r>1) 1/(r-1) else Inf)}
  if(!is.null(penh)) {lower[3] <- max(lower[3],-A+1e-9); upper[3] <- min(upper[3],A-1e-9)}
  if(any(lower>=upper)) stop('Empty parameter bounds')
  if(length(init)!=p || any(!is.finite(init)) || init[2]<=0) stop('Invalid initial parameters')
  center <- if(standardize) mean(x[,1]) else 0; scale <- if(standardize) sd(x[,1]) else 1
  if(!is.finite(scale)||scale<=0) scale <- init[2]
  xs <- (x-center)/scale
  aa <- function(a) if(fixed) c(a,0) else a
  encode <- function(a) c((a[1]-center)/scale,if(logscale) log(a[2]/scale) else a[2]/scale,a[-c(1,2)])
  decode <- function(b) c(center+scale*b[1],scale*(if(logscale) exp(b[2]) else b[2]),b[-c(1,2)])
  feasible <- function(a) length(a)==p && all(is.finite(a)) && a[2]>0 && all(a>=lower & a<=upper) && (fixed || (a[3]>low.h && (r==1 || a[3]<1/(r-1))))
  raw <- function(a) if(feasible(a)) .rggd_eval(aa(a),x)$nll-logpen(a) else Inf
  cache <- new.env(parent=emptyenv()); cache$b <- NULL
  eval2 <- function(b) {
    if(identical(b,cache$b)) return(cache$v)
    a <- decode(b); sc <- if(logscale) exp(b[2]) else b[2]
    v <- if(feasible(a)) .rggd_eval(aa(c(b[1],sc,b[-c(1,2)])),xs,score=TRUE) else list(nll=Inf,grad=rep(NA_real_,3))
    if(!is.null(penh) && is.finite(v$nll)) {
      v$nll <- v$nll-logpen(a)
      v$grad[3] <- v$grad[3]-r*(5/(A+a[3])-8/(A-a[3]))
    }
    v$grad <- v$grad[idx]; if(logscale) v$grad[2] <- v$grad[2]*sc
    cache$b <- b; cache$v <- v; v
  }
  fn <- function(b) eval2(b)$nll; gr <- function(b) eval2(b)$grad
  # The original empirical shape limits are strict. Interior epsilon is used only for box optimizer.
  lo <- lower; hi <- upper
  if(!fixed) {lo[3] <- max(lo[3],low.h+1e-9); hi[3] <- min(hi[3],if(r>1) 1/(r-1)-1e-9 else Inf)}
  if(lo[2]==0) lo[2] <- max(.Machine$double.xmin,scale*1e-12)
  blo <- encode(lo); bhi <- encode(hi)
  # Keep original perturbation distribution, with a shape-zero nested start.
  starts <- list(init)
  if(num_inits>=2L) starts[[2L]] <- if(fixed) c(median(x[,1]),init[2]) else c(init[1:2],0)
  if(num_inits>=3L) for(i in seq.int(3L,num_inits)) starts[[i]] <- init+c(rnorm(1),abs(rnorm(1)),if(!fixed) rnorm(1,sd=.5) else numeric())
  warm.used <- !is.null(start.para) && is.finite(raw(start.para))
  if(warm.used) starts <- head(c(list(as.numeric(start.para)),starts),num_inits)
  repair <- function(a) {
    if(is.finite(raw(a))) return(a)
    for(k in if(fixed) 0 else unique(c(a[3],0,-.1,.1,if(is.finite(upper[3])) (lower[3]+upper[3])/2 else 0))) for(m in c(1,2,4,8)) {
      b <- c(min(max(a[1],lo[1]),hi[1]),min(max(init[2]*m,lo[2]),hi[2]),if(!fixed) min(max(k,lo[3]),hi[3]) else numeric())
      if(is.finite(raw(b))) return(b)
    }
    NULL
  }
  margin <- function(a) {
    b <- encode(a); u <- 1-aa(a)[3]*exp(-(x[,r]-a[1])/a[2])
    min(c(b-blo,bhi-b,min(u),1-(r-1)*aa(a)[3]),na.rm=TRUE)
  }
  # Project only explicit box constraints, never the parameter-dependent data support.
  normgrad <- function(b,g) {
    if(any(!is.finite(g))) return(Inf)
    a <- decode(b); if(min(1-aa(a)[3]*exp(-(x[,r]-a[1])/a[2]))<=boundary.tol) return(max(abs(g)))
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
  out$nllh.unpen <- if(is.null(best)) Inf else .rggd_eval(aa(a),x)$nll
  if(!is.null(penh)) {out$nllh.pen <- out$nllh; out$penh <- penh}
  out$counts <- setNames(sapply(1:2,function(j) sum(vapply(runs,function(v) if(is.null(v$counts)) 0 else as.numeric(v$counts[j]),numeric(1)),na.rm=TRUE)),c('function','gradient'))
  if(hessian||sandwich||block.loglik||block.score) out <- c(out,.rggd_inference(a,x,fixed,status,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max))
  if(diagnostics) out$diagnostics <- runs
  out$elapsed <- proc.time()[['elapsed']]-t0; out
}
 .rggd_init <- function(x,fixed) {
 s <- sd(x[,1])*sqrt(6)/pi; if(!is.finite(s)||s<=0) s <- max(1,abs(median(x[,1]))*.1)
 fallback <- c(mean(x[,1])-0.5772156649*s,s,0)
 a <- NULL
 if(requireNamespace('lmomco',quietly=TRUE)) {
  L <- tryCatch(lmomco::lmoms(x[,1]),error=function(e) NULL)
  if(!is.null(L)) {
   if(!fixed) {v <- tryCatch(lmomco::parkap(L,snap.tau4=TRUE,nudge.tau4=1e-4)$para,error=function(e) NULL); if(length(v)==4) a <- v[c(1,2,4)]}
   if(fixed || length(a)!=3 || any(!is.finite(a)) || a[2]<=0) {
    v <- tryCatch(if(fixed) lmomco::pargum(L)$para else lmomco::pargev(L)$para,error=function(e) NULL)
    if(length(v)>=2) a <- c(v[1:2],if(fixed) 0 else -.1)
   }
  }
 }
 if(length(a)!=3 || any(!is.finite(a)) || a[2]<=0) a <- fallback
 as.numeric(a[seq_len(if(fixed) 2 else 3)])
}
rggd.fit.park <- function(xdat,r=NULL,ydat=NULL,mul=NULL,sigl=NULL,hl=NULL,
 mulink=identity,siglink=identity,hlink=identity,num_inits=5,muinit=NULL,siginit=NULL,hinit=NULL,
 show=TRUE,method='BFGS',maxit=300,reltol=1e-5,...,
 start.para=NULL,adaptive=TRUE,min.starts=2,add.starts=1,agree.starts=2,objective.tol=1e-3,parameter.tol=2e-3,gradient.tol=1e-4,
 standardize=TRUE,logscale=TRUE,gradient=TRUE,nm.fallback=FALSE,diagnostics=FALSE,
 hessian=FALSE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,hessian.tol=1e-3,hessian.cond.max=1e10,boundary.tol=1e-4,
 lower=c(-Inf,0,-1.5),upper=NULL,low.h=-1.5,penh=NULL) {
 if(!is.null(penh) && (hessian||sandwich)) stop("Penalized Hessian/sandwich not implemented; use block scores or likelihood only")
 if(!is.null(ydat)||length(mul)||length(sigl)||length(hl)||!identical(mulink,identity)||!identical(siglink,identity)||!identical(hlink,identity)) stop('Stationary identity-link models only')
 x <- .rggd_data(xdat,r); init <- .rggd_init(x,FALSE)
 if(is.null(upper)) upper <- c(Inf,Inf,1/ncol(x))
 if(length(upper)==3 && upper[3]>1/ncol(x)) warning('Search region includes h>1/r: likelihood may be unbounded at the support endpoint; returned fit is only a numerical candidate')
 if(!is.null(muinit)) init[1] <- muinit
 if(!is.null(siginit)) init[2] <- siginit
 if(!is.null(hinit)) init[3] <- hinit
 z <- .rggd_fit(x,ncol(x),FALSE,init,start.para,num_inits,method,maxit,lower,upper,low.h,adaptive,min.starts,add.starts,agree.starts,objective.tol,parameter.tol,gradient.tol,standardize,logscale,gradient,nm.fallback,reltol,diagnostics,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max,boundary.tol,list(...),penh=penh)
 z$shape.upper <- min(upper[3],if(ncol(x)>1) 1/(ncol(x)-1) else Inf)
 z$endpoint.unbounded.region <- z$shape.upper>1/ncol(x)
 names(z$mle) <- c('mu','sigma','h'); z$vals <- z$mle
 z <- c(list(trans=FALSE,model=list(mul,sigl,hl),link=deparse(substitute(c(mulink,siglink,hlink)))),z)
 class(z) <- 'rggd.fit'; if(show) print(z[c('conv','nllh','mle','r','status')]); invisible(z)
}
rgd.fit.park <- function(xdat,r=NULL,ydat=NULL,mul=NULL,sigl=NULL,mulink=identity,siglink=identity,num_inits=5,muinit=NULL,siginit=NULL,show=TRUE,method='BFGS',maxit=300,...,
 start.para=NULL,adaptive=TRUE,min.starts=2,add.starts=1,agree.starts=2,objective.tol=1e-3,parameter.tol=2e-3,gradient.tol=1e-4,
 standardize=TRUE,logscale=TRUE,gradient=TRUE,nm.fallback=FALSE,reltol=1e-5,diagnostics=FALSE,
 hessian=FALSE,sandwich=FALSE,block.loglik=FALSE,block.score=FALSE,hessian.tol=1e-3,hessian.cond.max=1e10,boundary.tol=1e-4,lower=c(-Inf,0),upper=c(Inf,Inf)) {
 if(!is.null(ydat)||length(mul)||length(sigl)||!identical(mulink,identity)||!identical(siglink,identity)) stop('Stationary identity-link models only')
 x <- .rggd_data(xdat,r); init <- .rggd_init(x,TRUE)
 if(!is.null(muinit)) init[1] <- muinit
 if(!is.null(siginit)) init[2] <- siginit
 z <- .rggd_fit(x,ncol(x),TRUE,init,start.para,num_inits,method,maxit,lower,upper,-1.5,adaptive,min.starts,add.starts,agree.starts,objective.tol,parameter.tol,gradient.tol,standardize,logscale,gradient,nm.fallback,reltol,diagnostics,hessian,sandwich,block.loglik,block.score,hessian.tol,hessian.cond.max,boundary.tol,list(...))
 z <- c(list(trans=FALSE,model=list(mul,sigl),link=deparse(substitute(c(mulink,siglink)))),z)
 names(z$mle) <- c('mu','sigma'); class(z) <- 'rgd.fit'; if(show) print(z[c('conv','nllh','mle','r','status')]); invisible(z)
}
rgd.block.loglik.park <- function(a,xdat,r=NULL) rggd.block.loglik.park(c(a,0),xdat,r)
rgd.block.score.park <- function(a,xdat,r=NULL) rggd.block.score.park(c(a,0),xdat,r)[,1:2,drop=FALSE]

# Marginal quantile and return levels, including exact h=0 limit.
quaggd <- function(prob,mle,paracheck=TRUE) {
 a <- if(is.list(mle)) mle$para else mle
 if(length(a)!=3 || any(!is.finite(a)) || a[2]<=0) stop('Invalid parameters')
 if(any(!is.finite(prob)) || any(prob<0 | prob>1)) stop('Invalid probabilities')
 prob <- pmin(pmax(prob,1e-5),1-1e-5) # legacy clipping
 L <- log(prob); h <- a[3]
 t <- if(h==0) -L else -expm1(h*L)/h
 a[1]-a[2]*log(t)
}
rggd.rl.park <- function(z,year=c(20,50,100,200),just=FALSE,show=FALSE) {
 if(any(!is.finite(year)) || any(year<=1)) stop('Return periods must exceed 1')
 a <- z$mle; L <- log1p(-1/year); h <- a[3]
 t <- if(h==0) -L else -expm1(h*L)/h
 z$rl <- a[1]-a[2]*log(t)
 if(!just) names(z$rl) <- paste0(year,'y')
 if(show) print(z$rl); invisible(z)
}
