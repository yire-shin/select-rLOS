# Fixed-k stationary rGEV; Hosking shape convention. Base R only.
# For k >= 1 the open-support likelihood need not have an interior finite maximum.
.rgev2_data <- function(xdat,r=NULL) {
 if(is.null(xdat)) stop('xdat required')
 if(is.null(dim(xdat))) xdat <- matrix(xdat,ncol=1L)
 x <- as.matrix(xdat); if(is.null(r)) r <- ncol(x)
 if(length(r)!=1L || !is.finite(r) || r<1 || r!=floor(r) || r>ncol(x)) stop('Invalid r')
 x <- x[,seq_len(r),drop=FALSE]
 if(!is.numeric(x)||nrow(x)<2L||any(!is.finite(x))||length(unique(as.vector(x)))<2L) stop('Need complete finite nonconstant data and at least two blocks')
 if(r>1 && any(x[,-1,drop=FALSE]>x[,-r,drop=FALSE])) stop('Rows must be decreasing (ties allowed)')
 x
}
.rgev2_eval <- function(a,x,k) {
 bad <- list(nll=Inf,grad=c(NA_real_,NA_real_),ll=rep(NA_real_,nrow(x)))
 if(length(a)!=2L||any(!is.finite(a))||a[2]<=0) return(bad)
 s <- a[2]; z <- (x-a[1])/s; u <- -k*z; D <- 1+u
 if(any(!is.finite(u))||any(D<=0)) return(bad)
 q <- if(k==0) -z else log1p(u)/k
 r <- ncol(x); w <- exp(q[,r]); ll <- -r*log(s)+(1-k)*rowSums(q)-w
 if(any(!is.finite(ll))||!is.finite(sum(ll))) return(bad)
 qm <- 1/(s*D); qs <- z*qm
 S <- cbind((1-k)*rowSums(qm)-w*qm[,r],-r/s+(1-k)*rowSums(qs)-w*qs[,r])
 list(nll=-sum(ll),grad=-colSums(S),ll=ll,score=S)
}
gev.xilik <- function(a,xifix=NULL,xdat=NULL) .rgev2_eval(a,.rgev2_data(xdat,1),xifix)$nll
rgev2.fit.park <- function(xdat=NULL,r=NULL,k.fix=NULL,num_inits=20,reltol=1e-6,show=FALSE,
 start.para=NULL,adaptive=TRUE,min.starts=5,add.starts=3,agree.starts=2,
 objective.tol=1e-5,parameter.tol=1e-3,gradient.tol=1e-4,maxit=1000,
 method='BFGS',hessian=FALSE,block.loglik=FALSE,block.score=FALSE,diagnostics=FALSE) {
 t0 <- proc.time()[['elapsed']]; x <- .rgev2_data(xdat,r); n <- nrow(x); r <- ncol(x); k <- k.fix
 if(length(k)!=1L||!is.finite(k)||k>=1) stop('Require finite scalar k.fix < 1 (Hosking convention)')
 ints <- c(num_inits,min.starts,add.starts,agree.starts,maxit)
 if(any(!is.finite(ints)|ints<1|ints!=floor(ints))) stop('Invalid start/iteration settings')
 tol <- c(reltol,objective.tol,parameter.tol,gradient.tol)
 if(any(!is.finite(tol)|tol<=0)) stop('Invalid tolerances')
 if(!method %in% c('BFGS','Nelder-Mead')) stop('Unsupported method')
 center <- mean(x[,1]); scale <- sd(x[,1]); if(!is.finite(scale)||scale<=0) scale <- sd(as.vector(x))
 xs <- (x-center)/scale
 decode <- function(b) c(b[1],exp(b[2]))
 original <- function(b) c(center+scale*b[1],scale*exp(b[2]))
 fn <- function(b) .rgev2_eval(decode(b),xs,k)$nll
 gr <- function(b) {a <- decode(b); .rgev2_eval(a,xs,k)$grad*c(1,a[2])}
 # Moment-based starting point, repaired by moving location into data support.
 repair <- function(b) {
  s <- exp(b[2]); if(!is.finite(s)||s<=0) return(NULL)
  if(k>0) b[1] <- max(b[1],max(xs)-s/k+0.1*s)
  if(k<0) b[1] <- min(b[1],min(xs)-s/k-0.1*s)
  if(is.finite(fn(b))) b else NULL
 }
 base <- c(-0.5772156649*sqrt(6)/pi,log(sqrt(6)/pi))
 starts <- list(base)
 if(!is.null(start.para)) {
  if(!length(start.para)%in%c(2L,3L)||any(!is.finite(start.para))||start.para[2]<=0) stop('Invalid start.para')
  starts <- c(list(c((start.para[1]-center)/scale,log(start.para[2]/scale))),starts)
 }
 # Deterministic, scale-aware starts; no RNG consumed.
 grid <- expand.grid(m=c(0,-.5,.5,-1,1,-2,2),s=c(1,1.5,.65,2,3,.4,4))
 if(num_inits>1) for(i in seq_len(num_inits-1L)) {
  j <- (i-1L)%%nrow(grid)+1L; cycle <- (i-1L)%/%nrow(grid)
  starts[[length(starts)+1L]] <- base+c(grid$m[j],log(grid$s[j])+cycle*.25)
 }
 starts <- head(starts,num_inits)
 run <- function(b,m) tryCatch({o <- optim(b,fn,if(m=='BFGS') gr else NULL,method=m,control=list(maxit=maxit,reltol=reltol)); o$value <- fn(o$par); o$gn <- if(is.finite(o$value)) max(abs(gr(o$par))) else Inf; o},error=function(e) list(par=b,value=Inf,convergence=99L,gn=Inf))
 eligible <- function(o) is.finite(o$value)&&o$convergence==0L&&is.finite(o$gn)&&o$gn<=gradient.tol*n
 runs <- list(); attempted <- 0L; noptim <- 0L; early <- FALSE; agreement <- 0L; next.check <- min.starts
 for(b in starts) {
  b <- repair(b); if(is.null(b)) next
  if(length(runs)&&any(vapply(runs,function(o) max(abs(o$initial-b))<1e-8,logical(1)))) next
  attempted <- attempted+1L; o <- run(b,method); noptim <- noptim+1L
  if(method=='BFGS'&&!eligible(o)) {v <- run(if(is.finite(o$value)) o$par else b,'Nelder-Mead'); noptim <- noptim+1L; if(v$value<o$value || (eligible(v)&&!eligible(o)&&v$value<=o$value+objective.tol)) o <- v}
  o$initial <- b; runs[[attempted]] <- o
  if(adaptive&&attempted>=next.check) {
   next.check <- next.check+add.starts; best <- runs[[which.min(vapply(runs,function(o)o$value,numeric(1)))]]
   agreement <- sum(vapply(runs,function(o) eligible(o)&&abs(o$value-best$value)<=objective.tol&&max(abs(o$par-best$par))<=parameter.tol,logical(1)))
   if(eligible(best)&&agreement>=agree.starts) {early <- TRUE; break}
  }
 }
 best <- if(length(runs)) runs[[which.min(vapply(runs,function(o)o$value,numeric(1)))]] else NULL
 ok <- !is.null(best)&&is.finite(best$value); a <- if(ok) original(best$par) else c(NA_real_,NA_real_)
 ev <- .rgev2_eval(a,x,k); status <- if(!ok) 'failed' else if(best$convergence!=0) 'nonconverged' else if(!eligible(best)) 'gradient_not_small' else 'converged'
 out <- list(mle=c(a,k),conv=if(ok) best$convergence else 99L,nllh=ev$nll,r=r,npar=2L,k.fix=k,status=status,nstarts=attempted,noptim=noptim,early.stop=early,agreement=agreement,adaptive=adaptive,gradnorm.internal=if(ok) best$gn else NA_real_)
 out$rmle.theta <- out$mle; out$rmle.rl <- if(ok) .rgev2_quantile(.99,out$mle) else NA_real_
 if(block.loglik) out$block.loglik <- ev$ll
 if(block.score) out$block.score <- if(ok) ev$score else matrix(NA_real_,n,2)
 if(hessian) {
  out$hessian <- out$cov <- matrix(NA_real_,2,2); out$se <- rep(NA_real_,2); out$hessian.status <- 'unavailable'
  if(status=='converged') {
   H <- tryCatch(optimHess(a,function(v) .rgev2_eval(v,x,k)$nll,function(v) .rgev2_eval(v,x,k)$grad),error=function(e) NULL)
   if(!is.null(H)&&all(is.finite(H))) {out$hessian <- H; E <- eigen(H,symmetric=TRUE,only.values=TRUE)$values; if(min(E)>0&&max(E)/min(E)<1e10) {out$cov <- solve(H); out$se <- sqrt(diag(out$cov)); out$hessian.status <- 'ok'}}
  }
 }
 if(k>=.5) out$regularity.warning <- 'Standard likelihood asymptotics may fail for k >= 0.5'
 if(diagnostics) out$diagnostics <- runs
 out$elapsed <- proc.time()[['elapsed']]-t0; class(out) <- 'rgev2.fit'; if(show) print(out[c('mle','nllh','conv','status','nstarts')]); invisible(out)
}
.rgev2_quantile <- function(p,a) {L <- log(-log(p)); k <- a[3]; a[1]+a[2]*(if(k==0) -L else -expm1(k*L)/k)}
gev.fit.kfix <- function(xdat,k.fix=NULL,ntry=10,varcom=FALSE,...) rgev2.fit.park(xdat,1,k.fix,ntry,hessian=varcom,...)
rgevmle.park.kfix <- function(xdat,numr=NULL,k.fix=NULL,ntry=20,lowb=-1,reltol=1e-6,const=FALSE,qpro=NULL,...) {
 z <- rgev2.fit.park(xdat,numr,k.fix,ntry,reltol,...); z$rmle.rl <- .rgev2_quantile(qpro,z$mle); z
}
rlarg.fit.kfix <- function(xdat,r=NULL,k.fix=NULL,init=NULL,ydat=NULL,mul=NULL,sigl=NULL,shl=NULL,mulink=identity,siglink=identity,shlink=identity,muinit=NULL,siginit=NULL,shinit=NULL,show=TRUE,method='BFGS',maxit=1000,lowb=-1,const=FALSE,reltol=1e-6,...) {
 if(!is.null(ydat)||length(mul)||length(sigl)||length(shl)||!identical(mulink,identity)||!identical(siglink,identity)||!identical(shlink,identity)) stop('Stationary identity-link models only')
 if(is.null(init)&&!is.null(muinit)&&!is.null(siginit)) init <- c(muinit,siginit)
 rgev2.fit.park(xdat,r,k.fix,1,reltol,show,start.para=init,adaptive=FALSE,method=method,maxit=maxit,...)
}
