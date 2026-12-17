# EDtest_subs_16July26_v2.R
# Integrated, stationary rLOS ED functions. Hosking convention except gevrEd.park1/2.
# Source the improved fitting files separately. No RNG or fitting at source time.
# Normal-reference ED p-values are approximate for estimated parameters.
# Core functions below are the previously tested implementations, unchanged.
# Stationary rLOS block log likelihood, Hosking parameterization.
# Invalid support gives -Inf per block; malformed inputs give an error.
rlos.loglik <- function(data, par, r=NULL) {
  data <- as.matrix(data)
  if (!is.numeric(data) || nrow(data)<1L || ncol(data)<1L)
    stop('data must be a nonempty numeric matrix')
  if (is.null(r)) r <- ncol(data)
  if (length(r)!=1L || !is.finite(r) || r!=floor(r) || r<1 || r>ncol(data)) stop('invalid r')
  x <- data[,seq_len(r),drop=FALSE]
  if (length(par)!=4L || any(!is.finite(par)) || par[2]<=0) stop('invalid par: use c(mu,sigma,k,h)')
  mu <- par[1]; sc <- par[2]; k <- par[3]; h <- par[4]
  cr <- 1-h*seq.int(0,r-1L)
  if (any(cr<=0)) return(rep(-Inf,nrow(x)))
  ok <- rowSums(!is.finite(x))==0L
  if (r>1L) ok <- ok & rowSums(x[,-r,drop=FALSE]<x[,-1L,drop=FALSE],na.rm=TRUE)==0L
  z <- (x-mu)/sc
  if (k==0) q <- -z else {
    u <- -k*z
    ok <- ok & rowSums(!is.finite(u) | u<=-1)==0L
    u[!is.finite(u) | u<=-1] <- NA_real_
    q <- log1p(u)/k
  }
  qr <- q[,r]; tail <- rep(NA_real_,nrow(x))
  if (h==0) tail <- -exp(qr) else if (h<0) {
    a <- log(-h)+qr
    # log(1+exp(a)); use direct ratio near h=0 to avoid cancellation.
    soft <- pmax(a,0)+log1p(exp(-abs(a)))
    small <- which(is.finite(a) & a < -20)
    tail <- (1/h-r)*soft
    if(length(small)) tail[small] <- -(1-r*h)*exp(qr[small])*(log1p(exp(a[small]))/exp(a[small]))
    tiny <- which(is.finite(a) & exp(a)==0)
    if(length(tiny)) tail[tiny] <- -(1-r*h)*exp(qr[tiny])
  } else {
    a <- log(h)+qr
    ok <- ok & !is.na(a) & a<0
    j <- which(ok)
    if(length(j)) {
      b <- a[j]; v <- log(-expm1(b)); small <- b < -20
      if(any(small)) v[small] <- log1p(-exp(b[small]))
      tail[j] <- (1/h-r)*v
      if(any(small)) {
        w <- exp(b[small]); ratio <- rep(1,length(w)); nz <- w>0
        ratio[nz] <- -log1p(-w[nz])/w[nz]
        tail[j[small]] <- -(1-r*h)*exp(qr[j[small]])*ratio
      }
    }
  }
  ans <- rep(-Inf,nrow(x)); j <- which(ok)
  if(length(j)) {
    # Avoid 0 * Inf for the special case k=1.
    s <- if(k==1) rep(0,length(j)) else (1-k)*rowSums(q[j,,drop=FALSE])
    v <- -r*log(sc)+sum(log1p(-h*seq.int(0,r-1L)))+s+tail[j]
    ans[j] <- ifelse(is.finite(v),v,-Inf)
  }
  ans
}
rk4d.lh <- function(data,par) rlos.loglik(data,par)
rggdLh <- function(data,par) rlos.loglik(data,c(par[1:2],0,par[3]))
rgloLh <- function(data,par) rlos.loglik(data,c(par[1:3],-1))

# Expected block log-likelihood increment for stationary rLOS models.
# Hosking parameter order: c(mu, sigma, k, h). Base R only.
# No fitting, random generation or global state.
rlos.ed.mean <- function(r, par) {
  if (!is.numeric(r) || length(r)!=1L || !is.finite(r) || r<2 || r!=floor(r))
    stop('r must be an integer >= 2')
  if (!is.numeric(par) || length(par)!=4L || any(!is.finite(par)) || par[2]<=0)
    stop('par must be c(mu, sigma, k, h), with sigma > 0')
  sc <- par[2]; k <- par[3]; h <- par[4]
  a <- 1-(r-1)*h
  if (a<=0) stop('h must be less than 1/(r-1)')
  if (h==0) return(-log(sc)-1+(1-k)*digamma(r))
  # E log W_r = digamma(r) + correction(h).
  # For small |h| expand the digamma correction directly in h.
  if (abs(h)<0.01) {
    h2 <- h*h
    correction <- -h/2 + h2*(1/12 + h2*(-1/120 + h2*(1/252 - h2/240)))
  } else if (h>0) {
    correction <- -digamma(1/h+1)-log(h)
  } else {
    correction <- -digamma(-1/h)-log(-h)
  }
  # E log(1-h W_j) = -h sum_{i=0}^{j-1} 1/(1-i*h).
  # Simplify the difference of tail expectations BEFORE evaluation.
  tail.diff <- h*sum(1/(1-h*seq.int(0,r-2))) - (1-r*h)/a
  -log(sc)+log1p(-(r-1)*h)+tail.diff+(1-k)*(digamma(r)+correction)
}

# Stationary rLOS ED test, supplied parameters only (Hosking convention).
# Requires rlos.loglik.final.R and rlos.ed.mean.final.R.
# No fitting, RNG or parameter-estimation variance correction.
rlos.ed.test <- function(data, par, r=NULL, variance=c('sample','legacy.glo'),
                         invalid=c('return','error'), block=FALSE) {
  variance <- match.arg(variance); invalid <- match.arg(invalid)
  if (!is.numeric(data)) stop('data must be a numeric matrix or vector')
  data <- as.matrix(data)
  if (is.null(r)) r <- ncol(data)
  if (length(r)!=1L || !is.finite(r) || r!=floor(r) || r<2 || r>ncol(data)) stop('invalid r: require 2 <= r <= ncol(data)')
  if (nrow(data)<2L) stop('at least two blocks required')
  if (!is.numeric(par) || length(par)!=4L || any(!is.finite(par)) || par[2]<=0) stop('invalid par: use c(mu,sigma,k,h)')
  if (variance=='legacy.glo' && par[4]!=-1) stop('legacy.glo is only for h=-1')
  n <- nrow(data)
  out <- list(statistics=NA_real_, statistic=NA_real_, p.value=NA_real_,
              theta=par, ybar=NA_real_, eta=NA_real_, variance=NA_real_,
              n=n, r=r, status='ok', invalid.blocks=integer(0), variance.method=variance)
  fail <- function(status, bad=integer(0)) {
    if (invalid=='error') stop(status, call.=FALSE)
    out$status <- status; out$invalid.blocks <- bad; out
  }
  if (1-(r-1)*par[4]<=0) return(fail('invalid.h'))
  out$eta <- rlos.ed.mean(r,par)
  # Reference implementation: two verified block likelihood evaluations.
  # Never drop invalid blocks or convert numerical failures to rejections.
  a <- rlos.loglik(data,par,r=r)
  b <- rlos.loglik(data,par,r=r-1L)
  bad <- which(!is.finite(a) | !is.finite(b))
  if (length(bad)) return(fail('invalid.block',bad))
  d <- a-b
  if (any(!is.finite(d))) return(fail('nonfinite.increment',which(!is.finite(d))))
  if (block) out$increments <- d
  out$ybar <- mean(d)
  out$variance <- if (variance=='sample') stats::var(d) else mean((d-out$eta)^2)
  if (!is.finite(out$eta) || !is.finite(out$ybar)) return(fail('nonfinite.mean'))
  if (!is.finite(out$variance) || out$variance<=0) return(fail('invalid.variance'))
  t <- sqrt(n)*(out$ybar-out$eta)/sqrt(out$variance)
  if (!is.finite(t)) return(fail('nonfinite.statistic'))
  out$statistics <- out$statistic <- t
  out$p.value <- 2*stats::pnorm(-abs(t))
  out
}

# ---- model adapters ---------------------------------------------------
.ed_models <- c('rk4d','rk3d','rgev','rgev2','rggd','rglo','rgd','rld')
.ed_fixed <- function(v,label) {
 if(!is.numeric(v)||length(v)!=1L||!is.finite(v)) stop(label,' must be a finite scalar')
 v
}
.ed_canonical <- function(p,model,h.fix=NULL,k.fix=NULL) {
 if(!is.numeric(p)||any(!is.finite(p))) stop('Nonfinite or nonnumeric parameter')
 expected <- switch(model,rk4d=4L,rk3d=3L,rgev=3L,rgev2=2L,rggd=3L,rglo=3L,rgd=2L,rld=2L)
 # Canonical vectors are accepted for all models, with exact fixed restrictions.
 if(length(p)==4L) a <- p else {
  if(!length(p) %in% c(expected,if(model=='rgev2') 3L else if(model %in% c('rgd','rld')) 3L else expected)) stop('Invalid parameter length for ',model)
  a <- switch(model,rk4d=p,rk3d=c(p[1:3],h.fix),rgev=c(p[1:3],0),
   rgev2=c(p[1:2],k.fix,0),rggd=c(p[1:2],0,p[3]),rglo=c(p[1:3],-1),
   rgd=c(p[1:2],0,0),rld=c(p[1:2],0,-1))
  if(model=='rgev2'&&length(p)==3L&&p[3]!=k.fix) stop('Parameter disagrees with k.fix')
  if(model %in% c('rgd','rld')&&length(p)==3L&&p[3]!=0) stop('Fixed-model parameter must be zero')
 }
 if(length(a)!=4L||a[2]<=0) stop('Invalid scale or parameter length')
 if(model=='rk3d'&&a[4]!=h.fix || model=='rgev2'&&a[3]!=k.fix ||
    model %in% c('rgev','rgev2','rgd')&&a[4]!=0 ||
    model %in% c('rglo','rld')&&a[4]!=-1 ||
    model %in% c('rggd','rgd','rld')&&a[3]!=0) stop('Parameter disagrees with fixed shape')
 as.numeric(a)
}
.ed_native <- function(a,model) switch(model,rk4d=a,rk3d=a,rgev=a[1:3],rgev2=a[1:3],
 rggd=a[c(1,2,4)],rglo=a[1:3],rgd=a[c(1,2,4)],rld=a[1:3])
.ed_start <- function(a,model) switch(model,rk4d=a,rk3d=a,rgev=a[1:3],rgev2=a[1:2],
 rggd=a[c(1,2,4)],rglo=a[1:3],rgd=a[1:2],rld=a[1:2])
.ed_fail <- function(x,model,status,fit=NULL,detail=NULL,estimation=NA_character_) {
 list(statistics=NA_real_,statistic=NA_real_,p.value=NA_real_,theta=.ed_native(rep(NA_real_,4),model),
 theta.full=rep(NA_real_,4),ybar=NA_real_,eta=NA_real_,variance=NA_real_,n=nrow(x),r=ncol(x),
 status=status,invalid.blocks=integer(0),estimation=estimation,fit.status=if(is.null(fit)) NA_character_ else fit$status,
 conv=if(is.null(fit)) NA_integer_ else fit$conv,detail=detail,ifail=1L)
}
# MPLE adapters: rGEV/rGLO are exact fixed-h rK3D submodels.
# Return the native rK3D fit object (four entries in mle, npar=3).
rgev.mple.park <- function(xdat,r=NULL,penk='CD',...) {
 rk3d.fit.park(xdat,r=r,h.fix=0,penk=penk,...)
}
rglo.mple.park <- function(xdat,r=NULL,penk='CD',...) {
 rk3d.fit.park(xdat,r=r,h.fix=-1,penk=penk,...)
}
.ed_mple_models <- c('rk4d','rk3d','rgev','rglo','rggd')
.ed_mple_fit <- function(model,args,penk='CD',penh='MSa') {
 aa <- args; fn <- paste0(model,'.fit.park')
 if(model %in% c('rk4d','rk3d','rgev','rglo') && is.null(penk)) stop('MPLE requires penk')
 if(model %in% c('rk4d','rggd') && is.null(penh)) stop('MPLE requires penh')
 if(model %in% c('rgev','rglo')) {
   fn <- paste0(model,'.mple.park')
   # Model-specific MLE controls are not silently sent to another optimizer.
   allowed <- c('xdat','r','num_inits','show','start.para','method','maxit','low.xi',
     'reltol','adaptive','min.starts','add.starts','agree.starts','objective.tol','parameter.tol',
     'gradient.tol','standardize','logscale','gradient','nm.fallback','diagnostics','hessian',
     'sandwich','block.loglik','block.score','hessian.tol','hessian.cond.max','muinit','siginit','shinit',
     'fallback','cache.objective')
   unknown <- setdiff(names(aa),allowed)
   if(length(unknown)) stop('Unsupported fixed-h MPLE control: ',paste(unknown,collapse=', '))
   aa$fallback <- FALSE
 }
 if(model %in% c('rk4d','rk3d','rgev','rglo')) aa$penk <- penk
 if(model %in% c('rk4d','rggd')) aa$penh <- penh
 if(is.null(aa$reltol)) aa$reltol <- if(model=='rggd') 1e-7 else 1e-5
 aa$nm.fallback <- FALSE
 if(model %in% c('rk4d','rk3d')) aa$fallback <- FALSE
 do.call(get(fn,mode='function'),aa)
}
.ed_wrapper <- function(data,model,par=NULL,h.fix=NULL,k.fix=NULL,num_inits=5,
 estimation=c('auto','MLE','MPLE'),penk='CD',penh='MSa',start.para=NULL,
 variance=c('sample','legacy.glo'),fit.control=list(),keep.fit=FALSE,retry.inits=0) {
 estimation <- match.arg(estimation); variance <- match.arg(variance)
 x <- as.matrix(data); r <- ncol(x)
 if(!is.numeric(x)) stop('data must be numeric')
 if(r<2L||nrow(x)<2L) stop('Require at least two blocks and r >= 2')
 if(model=='rk3d') h.fix <- .ed_fixed(h.fix,'h.fix')
 if(model=='rgev2') k.fix <- .ed_fixed(k.fix,'k.fix')
 if(model=='rk3d'&&1-(r-1)*h.fix<=0) return(.ed_fail(x,model,'invalid.h'))
 if(!is.null(par)) {
  a <- .ed_canonical(par,model,h.fix,k.fix); fit <- NULL; used <- 'supplied'
 } else {
  if(any(!is.finite(x))) return(.ed_fail(x,model,'invalid.data'))
  if(estimation=='MPLE'&&!model %in% .ed_mple_models) stop('MPLE not implemented for ',model)
  fn <- paste0(model,'.fit.park')
  if(!exists(fn,mode='function')) stop('Source the improved ',fn,' fitting file first')
  if(!is.list(fit.control)||length(fit.control)&& (is.null(names(fit.control))||any(!nzchar(names(fit.control)))||anyDuplicated(names(fit.control)))) stop('fit.control must be a named list')
  reserved <- c('xdat','r','h.fix','k.fix','num_inits','show','start.para','penk','penh','fallback')
  if(any(names(fit.control)%in%reserved)) stop('Reserved argument in fit.control')
  args <- c(list(xdat=x,r=r,num_inits=num_inits,show=FALSE),fit.control)
  if(model=='rk3d') args$h.fix <- h.fix
  if(model=='rgev2') args$k.fix <- k.fix
  if(model %in% c('rk4d','rk3d')) args$fallback <- FALSE
  if(model %in% .ed_mple_models || model %in% c('rgd','rld')) args$nm.fallback <- FALSE
  if(!is.null(start.para)) args$start.para <- .ed_start(.ed_canonical(start.para,model,h.fix,k.fix),model)
  run <- function(penalized=FALSE) {
   tryCatch(if(penalized) .ed_mple_fit(model,args,penk,penh) else do.call(get(fn,mode='function'),args),
            error=function(e) list(error=conditionMessage(e)))
  }
  valid <- function(f) {
   if(!is.list(f)||!is.null(f$error)||!isTRUE(f$conv==0)||is.null(f$mle)||any(!is.finite(f$mle))) return(FALSE)
   if(!is.null(f$status)&&!f$status %in% c('converged','boundary')) return(FALSE)
   a <- tryCatch(.ed_canonical(f$mle,model,h.fix,k.fix),error=function(e) NULL)
   !is.null(a)&&all(is.finite(rlos.loglik(x,a)))
  }
  if(length(retry.inits)!=1L || !is.finite(retry.inits) || retry.inits<0 || retry.inits!=floor(retry.inits)) stop('Invalid retry.inits')
  used <- if(estimation=='MPLE') 'MPLE' else 'MLE'
  fit <- run(used=='MPLE'); attempts <- 1L
  # No MLE or MPLE retry. Legacy retry.inits argument retained for compatibility.
  if(estimation=='auto' && model %in% .ed_mple_models) {
   retry <- !valid(fit) || (model %in% c('rk4d','rk3d') && isTRUE(fit$mle[3]< -0.5)) ||
      (model=='rk4d' && isTRUE(fit$mle[4]>1))
   if(retry) {
    if(model %in% c('rk4d','rk3d')) {
     args$low.xi <- max(-0.6,if(is.null(args$low.xi)) -0.7 else args$low.xi)
     if(is.null(args$reltol)) args$reltol <- 1e-4
    }
    # For the new MPLEs, reuse a finite candidate when possible; fitting repairs support.
    if(model %in% c('rgev','rglo','rggd') && !is.null(fit$mle)) {
     candidate <- tryCatch(.ed_canonical(fit$mle,model,h.fix,k.fix),error=function(e) NULL)
     if(!is.null(candidate)) args$start.para <- .ed_start(candidate,model)
    }
    fit <- run(TRUE); used <- 'MPLE'; attempts <- attempts+1L
   }
  }
  if(!valid(fit)) {
   out <- .ed_fail(x,model,'fit.failed',fit,fit$error,used); out$fit.attempts <- attempts
   if(keep.fit) out$fit <- fit
   return(out)
  }
  a <- .ed_canonical(fit$mle,model,h.fix,k.fix)
 }
 out <- rlos.ed.test(x,a,variance=variance)
 out$theta.full <- a; out$theta <- .ed_native(a,model)
 out$estimation <- used; out$fit.status <- if(is.null(fit)) 'supplied' else fit$status
 out$conv <- if(is.null(fit)) NA_integer_ else fit$conv
 out$fit.attempts <- if(is.null(fit)) 0L else attempts
 out$ifail <- as.integer(out$status!='ok')
 if(keep.fit) out$fit <- fit
 out
}
# The public wrappers retain the original leading argument names/order.
rk4dEd.park <- function(data,par=NULL,num_inits=5,...) .ed_wrapper(data,'rk4d',par,num_inits=num_inits,...)
rk3dEd.park <- function(data,h.fix=NULL,par=NULL,num_inits=5,...) .ed_wrapper(data,'rk3d',par,h.fix=h.fix,num_inits=num_inits,...)
rggdEd.park <- function(data,par=NULL,num_inits=5,...) .ed_wrapper(data,'rggd',par,num_inits=num_inits,...)
rgloEd.park <- function(data,par=NULL,num_inits=5,...) .ed_wrapper(data,'rglo',par,num_inits=num_inits,...)
rgdEd.park <- function(data,par=NULL,num_inits=5,...) .ed_wrapper(data,'rgd',par,num_inits=num_inits,...)
rldEd.park <- function(data,par=NULL,num_inits=5,...) .ed_wrapper(data,'rld',par,num_inits=num_inits,...)
rgevEd.park <- function(data,par=NULL,num_inits=5,...) .ed_wrapper(data,'rgev',par,num_inits=num_inits,...)
# Historical rgev2Ed and gevrEd inputs theta use Coles sign; rgev2 output is Hosking.
rgev2Ed.park <- function(data,k.fix=NULL,theta=NULL,num_inits=5,...,par=NULL) {
 if(!is.null(theta)) {if(!is.null(par)) stop('Use theta or par, not both'); par <- theta; par[3] <- -par[3]}
 .ed_wrapper(data,'rgev2',par,k.fix=k.fix,num_inits=num_inits,...)
}
gevrEd.park1 <- function(data,theta=NULL,num_inits=10,...) {
 if(!is.null(theta)) theta[3] <- -theta[3]
 out <- rgevEd.park(data,theta,num_inits,...); out$theta[3] <- -out$theta[3]; out
}
gevrEd.park2 <- function(data,theta=NULL,num_inits=10,...) gevrEd.park1(data,theta,num_inits,...)
# Sequential adjusted p-values: retain original reverse order and eva implementation.
.ed_adjust <- function(p) {
 if(!length(p)||any(!is.finite(p))) return(list(ForwardStop=rep(NA_real_,length(p)),StrongStop=rep(NA_real_,length(p))))
 if(!requireNamespace('eva',quietly=TRUE)) stop('Package eva required for sequential p-value adjustment')
 z <- eva::pSeqStop(rev(p)); list(ForwardStop=rev(z$ForwardStop),StrongStop=rev(z$StrongStop))
}
multi.rEdtest.park <- function(data=NULL,model=NULL,method='ed',h.fix=NULL,k.fix=NULL,par=NULL,num_inits=10,
 estimation=c('auto','MLE','MPLE'),warm.start=TRUE,variance=c('sample','legacy.glo'),fit.control=list(),
 penk='CD',penh='MSa',adjust=TRUE,na.action=c('omit','fail'),retry.inits=0,near.starts=NULL) {
 model <- match.arg(model,.ed_models); estimation <- match.arg(estimation); variance <- match.arg(variance); na.action <- match.arg(na.action)
 if(method!='ed') {
  if(model!='rgev') stop('Score tests only for rgev')
  return(gevrSeqTests.park(data,bootnum=500,method=method,num_inits=num_inits))
 }
 x <- as.matrix(data)
 if(!is.numeric(x)) stop('data must be numeric')
 dropped <- which(!complete.cases(x))
 if(length(dropped)&&na.action=='fail') stop('Missing blocks')
 if(length(dropped)) x <- x[-dropped,,drop=FALSE]
 if(nrow(x)<2L||ncol(x)<1L) stop('Insufficient data')
 R <- ncol(x)
 if(model=='rk3d') {h.fix <- .ed_fixed(h.fix,'h.fix'); R <- max(which(1-(seq_len(R)-1)*h.fix>0))}
 if(model=='rgev2') k.fix <- .ed_fixed(k.fix,'k.fix')
 rr <- if(R>=2L) seq.int(2L,R) else integer(0)
 cols <- c('r','p.values','statistic','est.loc','est.scale','est.shape','ybar','ForwardStop','StrongStop','est.shape2')
 ans <- matrix(NA_real_,length(rr),10L,dimnames=list(NULL,cols)); ans[,1] <- rr
 status <- used <- rep(NA_character_,length(rr)); conv <- rep(NA_integer_,length(rr)); attempts <- integer(length(rr))
 prev <- NULL
 for(i in seq_along(rr)) {
  r <- rr[i]; pp <- if(is.matrix(par)) {if(nrow(par)<r) stop('par matrix must have row r'); par[r,]} else par
  fc <- fit.control
  if(model=='rk3d' && warm.start && !is.null(near.starts)) {
   if(!is.matrix(near.starts) || ncol(near.starts)!=3L || nrow(near.starts)<r) stop('Invalid near.starts matrix')
   if(all(is.finite(near.starts[r,]))) fc$near.start <- near.starts[r,]
  }
  z <- .ed_wrapper(x[,seq_len(r),drop=FALSE],model,pp,h.fix,k.fix,num_inits,estimation,penk,penh,
   start.para=if(warm.start) prev else NULL,variance=variance,fit.control=fc,retry.inits=retry.inits)
  ans[i,c(2,3,7)] <- c(z$p.value,z$statistics,z$ybar)
  ans[i,c(4:6,10)] <- z$theta.full
  status[i] <- z$status; used[i] <- z$estimation; conv[i] <- if(length(z$conv)) z$conv else NA_integer_
  attempts[i] <- if(length(z$fit.attempts)) z$fit.attempts else 0L
  if(z$status=='ok') prev <- z$theta.full
 }
 if(adjust&&length(rr)) {ad <- .ed_adjust(ans[,2]); ans[,8] <- ad$ForwardStop; ans[,9] <- ad$StrongStop}
 out <- as.data.frame(ans); attr(out,'status') <- status; attr(out,'estimation') <- used
 attr(out,'conv') <- conv; attr(out,'fit.attempts') <- attempts; attr(out,'dropped.blocks') <- dropped
 attr(out,'max.r') <- R; out
}
gevrSeqTests.park <- function(data,bootnum=NULL,method=c('ed','pbscore','multscore'),
 information=c('expected','observed'),allowParallel=FALSE,numCores=1,num_inits=10,low.xi=-0.7,...) {
 method <- match.arg(method)
 if(method=='ed') return(multi.rEdtest.park(data,'rgev',num_inits=num_inits,fit.control=list(low.xi=low.xi),...))
 # Preserve original score-test route, without changing its statistical method.
 if(is.null(bootnum)) stop('Must enter number of bootstrap replicates')
 if(!requireNamespace('eva',quietly=TRUE)) stop('Package eva required')
 information <- match.arg(information); x <- as.matrix(data); R <- ncol(x)
 ans <- matrix(NA_real_,R,10L,dimnames=list(NULL,c('r','p.values','statistic','est.loc','est.scale','est.shape','ybar','ForwardStop','StrongStop','est.shape2')))
 for(i in seq_len(R)) {
  fn <- if(method=='multscore') 'gevrMultScore' else 'gevrPbScore'
  f <- get(fn,envir=asNamespace('eva'))
  a <- list(x[,seq_len(i),drop=FALSE],bootnum,information)
  if(method=='pbscore') a <- c(a,list(allowParallel,numCores))
  z <- do.call(f,a); ans[i,c(1:6,10)] <- c(i,z$p.value,z$statistic,z$theta[1:2],-z$theta[3],0)
 }
 ad <- .ed_adjust(ans[,2]); ans[,8] <- ad$ForwardStop; ans[,9] <- ad$StrongStop; ans[,7] <- 0
 as.data.frame(ans)
}
