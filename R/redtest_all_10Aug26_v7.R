# Batch ED/AIC table. Original model order and row layout are retained:
# rows 1:(R-1) represent r=2:R; row R represents r=1.
# Source the revised ED, theta.req1, h.select, AIC and optimal-r helpers first.
redtest.all <- function(xdat, h.fix=NULL, numh=8, sig.ed=0.10, dmin=0.03,
                        num_inits=5, estimation=c('auto','MLE','MPLE'),
                        warm.start=TRUE, variance=c('sample','legacy.glo'),
                        adjust=TRUE, na.action=c('omit','fail'),
                        ed.na.action=c('truncate','fail'),
                        grid.failure=c('fail','base.models'),retry.inits=0,near.h=TRUE,
                        alpha.grid=0.01) {
  estimation <- match.arg(estimation); variance <- match.arg(variance)
  na.action <- match.arg(na.action); ed.na.action <- match.arg(ed.na.action)
  grid.failure <- match.arg(grid.failure)
  x <- as.matrix(xdat)
  if(!is.numeric(x)) stop('xdat must be numeric')
  dropped <- which(!complete.cases(x))
  if(length(dropped) && na.action=='fail') stop('Missing blocks')
  if(length(dropped)) x <- x[-dropped,,drop=FALSE]
  if(nrow(x)<2L || ncol(x)<1L || any(!is.finite(x))) stop('Require finite data with at least two blocks')
  if(length(num_inits)!=1L || !is.finite(num_inits) || num_inits<1 || num_inits!=floor(num_inits)) stop('Invalid num_inits')
  if(length(sig.ed)!=1L || !is.finite(sig.ed) || sig.ed<0 || sig.ed>1) stop('Invalid sig.ed')
  if(!is.numeric(alpha.grid) || length(alpha.grid)!=1L || !is.finite(alpha.grid) || alpha.grid<=0 || alpha.grid>=1) stop('alpha.grid must lie in (0,1)')
  R <- ncol(x); cache <- NULL; grid <- NULL; grid.error <- NULL
  # MPLE-only applies to the five shape-penalized models; fixed shapes use MLE.
  mode.for <- function(m) if(estimation=='MPLE' && !m %in% .ed_mple_models) 'MLE' else estimation
  run.ed <- function(m,h=NULL,near=NULL) multi.rEdtest.park(x,model=m,h.fix=h,method='ed',
       num_inits=num_inits,estimation=mode.for(m),warm.start=warm.start,
       variance=variance,adjust=adjust,na.action='fail',retry.inits=retry.inits,near.starts=near)
  if(is.null(h.fix)) {
    if(R>=2L) {
      cache <- run.ed('rk4d')
      grid <- tryCatch(h.select(x,numh=numh,sig.ed=sig.ed,dmin=dmin,alpha.grid=alpha.grid,
                     somek4d=cache,num_inits=num_inits,estimation=estimation,adjust=adjust,retry.inits=retry.inits),
                     error=function(e) e)
      if(inherits(grid,'error')) {
        grid.error <- conditionMessage(grid); grid <- NULL
        if(grid.failure=='fail') stop('h.select failed: ',grid.error)
        warning('h.select failed; using only base models: ',grid.error,call.=FALSE)
        h.fix <- numeric(0)
      } else h.fix <- grid$h.fix
    } else h.fix <- numeric(0)
  }
  if(!is.numeric(h.fix) || any(!is.finite(h.fix))) stop('Invalid h.fix')
  h.fix <- as.numeric(h.fix); nhfix <- length(h.fix)
  models <- c('rglo','rggd','rgev','rk4d','rld','rgd',rep('rk3d',nhfix))
  nmod <- length(models); npar <- c(3,3,3,4,2,2,rep(3,nhfix))
  U <- theta.req1(x,surv=seq_len(nmod),num_inits=num_inits,h.fix=h.fix,
                 estimation=estimation,details=TRUE)
  cols <- c('r','p.values','statistic','est.loc','est.scale','est.shape','ybar','ForwardStop','StrongStop','est.shape2')
  pcols <- c('est.loc','est.scale','est.shape','est.shape2')
  orders <- c(if(R>=2L) seq.int(2L,R) else integer(0),1L)
  xtest <- vector('list',nmod); diagnostics <- vector('list',nmod)
  opt_r <- rep(NA_integer_,nmod); opt.details <- vector('list',nmod)
  for(mid in seq_len(nmod)) {
    h <- if(mid>6L) h.fix[mid-6L] else NULL
    max.r <- if(is.null(h)) R else max(which(1-(seq_len(R)-1)*h>0))
    near <- NULL
    if(isTRUE(near.h) && isTRUE(warm.start) && mid>7L) {
      near <- matrix(NA_real_,R,3L)
      # Find nearest previously fitted fixed-h model separately for each r.
      ids <- seq.int(7L,mid-1L)
      ids <- ids[order(abs(h.fix[ids-6L]-h))]
      for(jj in ids) {
        q <- xtest[[jj]]; d <- diagnostics[[jj]]
        for(rr in seq_len(max.r)) {
          if(rr<2L || all(is.finite(near[rr,]))) next
          ix <- match(rr,q$r); dx <- match(rr,d$r)
          if(is.na(ix) || is.na(dx) || !isTRUE(d$conv[dx]==0L)) next
          a <- as.numeric(unlist(q[ix,pcols[1:3]],use.names=FALSE))
          if(all(is.finite(a)) && a[2]>0) near[rr,] <- a
        }
      }
    }
    t <- if(mid==4L && !is.null(cache)) cache else if(R>=2L && max.r>=2L) run.ed(models[mid],h,near) else NULL
    tab <- as.data.frame(matrix(NA_real_,R,10L,dimnames=list(NULL,cols)))
    tab$r <- orders
    status <- rep('inadmissible.r',R); used <- rep(NA_character_,R)
    conv <- rep(NA_integer_,R); attempts <- integer(R)
    if(!is.null(t)) {
      if(!all(cols %in% names(t)) || anyDuplicated(t$r) || !setequal(t$r,seq.int(2L,max.r))) stop('Unexpected sequential ED table for model ',mid)
      ii <- match(t$r,orders); tab[ii,cols] <- t[,cols,drop=FALSE]
      status[ii] <- attr(t,'status'); used[ii] <- attr(t,'estimation')
      conv[ii] <- attr(t,'conv'); attempts[ii] <- attr(t,'fit.attempts')
    }
    tab[R,pcols] <- as.list(U$theta[mid,]); status[R] <- U$diagnostics$status[mid]
    used[R] <- U$diagnostics$estimation[mid]; conv[R] <- U$diagnostics$conv[mid]; attempts[R] <- U$diagnostics$attempts[mid]
    tab$AIC <- rep(Inf,R)
    for(j in seq_len(R)) {
      r <- orders[j]; p <- as.numeric(unlist(tab[j,pcols],use.names=FALSE))
      if(r<=max.r && all(is.finite(p))) tab$AIC[j] <- com.aic.fast(x,r,mid,p,npar,nhfix)
    }
    attr(tab,'max.r') <- max.r
    od <- one_optr(tab,mid,sigL=sig.ed,h.fix=h.fix,details=TRUE,bigR=R,na.action=ed.na.action)
    opt_r[mid] <- od$opt_r; opt.details[[mid]] <- od
    diagnostics[[mid]] <- data.frame(r=orders,status=status,estimation=used,conv=conv,attempts=attempts)
    xtest[[mid]] <- tab
  }
  list(h.fix=h.fix,opt_r=opt_r,redtest=xtest,diagnostics=diagnostics,
       opt.details=opt.details,grid=grid,grid.error=grid.error,
       reused.rk4d=!is.null(cache),dropped.blocks=dropped,n=nrow(x),R=R,
       model.names=models,npar=npar,sig.ed=sig.ed)
}
