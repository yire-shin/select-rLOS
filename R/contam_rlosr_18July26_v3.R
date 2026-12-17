# Stable rK4D simulation, Hosking parameterization. Base R for rK4D/rGEV.
.rlos_rng_int <- function(x, name) {
  if (length(x)!=1L || !is.numeric(x) || !is.finite(x) || x<1 || x!=floor(x) || x>.Machine$integer.max)
    stop(name, ' must be a positive integer')
  as.integer(x)
}
.rlos_rng_par <- function(loc, scale, shape1, shape2) {
  if (any(lengths(list(loc,scale,shape1,shape2))!=1L) ||
      !all(is.finite(c(loc,scale,shape1,shape2))) || scale<=0)
    stop('Parameters must be finite scalars and scale positive')
}
.rlos_qlog <- function(lp, loc, scale, k, h) {
  # log of (1-exp(h*lp))/h, without cancellation or overflow
  if (h==0) ly <- log(-lp) else {
    a <- h*lp
    if (h>0) ly <- log(-expm1(a))-log(h) else {
      ly <- a
      large <- a>50
      ly[large] <- a[large]+log1p(-exp(-a[large]))
      ly[!large] <- log(expm1(a[!large]))
      ly <- ly-log(-h)
    }
  }
  if (k==0) loc-scale*ly else loc-scale*expm1(k*ly)/k
}
qk4d <- function(p, loc=0, scale=1, shape1=0.1, shape2=0.1) {
  .rlos_rng_par(loc,scale,shape1,shape2)
  if (!is.numeric(p) || any(!is.finite(p)) || any(p<0 | p>1)) stop('p must be in [0,1]')
  ans <- p
  inside <- p>0 & p<1
  ans[inside] <- .rlos_qlog(log(p[inside]),loc,scale,shape1,shape2)
  ans[p==1] <- if(shape1>0) loc+scale/shape1 else Inf
  ans[p==0] <- if(shape2>0) .rlos_qlog(-Inf,loc,scale,shape1,shape2) else if(shape1<0) loc+scale/shape1 else -Inf
  ans
}
rk4dr <- function(n,r,loc=0,scale=1,shape1=0.1,shape2=0.1) {
  n <- .rlos_rng_int(n,'n'); r <- .rlos_rng_int(r,'r')
  .rlos_rng_par(loc,scale,shape1,shape2)
  rates <- 1-(seq_len(r)-1)*shape2
  if(any(rates<=0)) stop('Require 1-(r-1)*h > 0')
  # Row-major uniforms preserve the original random draw order.
  umat <- matrix(stats::runif(as.double(n)*r),n,r,byrow=TRUE)
  lp <- sweep(log(umat),2L,rates,'/')
  if(r>1L) for(j in 2:r) lp[,j] <- lp[,j-1L]+lp[,j]
  rmat <- .rlos_qlog(lp,loc,scale,shape1,shape2)
  if(any(!is.finite(rmat))) stop('Nonfinite generated quantile; check parameters')
  invisible(list(umat=umat,wmat=exp(lp),rmat=rmat))
}
# Manuscript Section 5.1: mix original adjacent orders, then mix the
# last original order with the UPDATED penultimate order. No extra draw.
# Convention: mixp weights the original value (mixp=1 leaves all data clean).
.rlos_contam <- function(rdata,rcontam,mixp) {
  R <- ncol(rdata); cdata <- rdata
  if(rcontam==R || mixp==1) return(cdata)
  if(rcontam<=R-2L) {
    j <- seq.int(rcontam+1L,R-1L)
    cdata[,j] <- mixp*rdata[,j,drop=FALSE]+(1-mixp)*rdata[,j+1L,drop=FALSE]
  }
  cdata[,R] <- mixp*rdata[,R]+(1-mixp)*cdata[,R-1L]
  cdata
}
contam_rlosr <- function(n=NULL,maxr=NULL,rmodel=NULL,para=NULL,rcontam=NULL,mixp=0.7,return.clean=FALSE) {
  n <- .rlos_rng_int(n,'n'); maxr <- .rlos_rng_int(maxr,'maxr'); rcontam <- .rlos_rng_int(rcontam,'rcontam')
  if(rcontam>maxr) stop('rcontam cannot exceed maxr')
  if(length(mixp)!=1L || !is.finite(mixp) || mixp<0 || mixp>1) stop('mixp must be in [0,1]')
  rmodel <- match.arg(rmodel,c('rgev','rk4d','rwak','rgev11'))
  if(rmodel %in% c('rgev','rk4d')) {
    if(length(para)<(if(rmodel=='rk4d') 4L else 3L)) stop('Insufficient parameters')
    rdata <- rk4dr(n,maxr,para[1],para[2],para[3],if(rmodel=='rk4d') para[4] else 0)$rmat
  } else if(rmodel=='rwak') rdata <- rwakr.park(n=n,r=maxr,para=para) else {
    rdata <- as.matrix(ran.rgev11(para=para,nsample=n,rlarg=maxr)[[1]])
  }
  if(!identical(dim(rdata),c(n,maxr)) || any(!is.finite(rdata))) stop('Invalid generated data')
  out <- list(cdata=.rlos_contam(rdata,rcontam,mixp),rtrue=rcontam,mixp=mixp)
  if(return.clean) out$rdata <- rdata
  out
}
rwakr.park <- function(B=100,n,r=maxr,para) {
  B <- .rlos_rng_int(B,'B'); n <- .rlos_rng_int(n,'n'); r <- .rlos_rng_int(r,'r')
  if(r>B) stop('r must not exceed B')
  wp <- lmomco::vec2par(para,type='wak',paracheck=FALSE)
  out <- matrix(NA_real_,n,r)
  for(i in seq_len(n)) out[i,] <- sort(lmomco::quawak(f=runif(B),wakpara=wp,paracheck=FALSE),decreasing=TRUE)[seq_len(r)]
  out
}
