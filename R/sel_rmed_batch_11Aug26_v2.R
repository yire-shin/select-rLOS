# r-Median algorithm: median of selected orders, then minimum AIC at
# that common order. Keep the original output and candidate labels.
sel.rmed <- function(xdat, maxr=NULL, choose='median', h.fix=NULL,
                     num_inits=5, sig.ed=0.10, qq=c(.98,.99,.995,.998),
                     true.para=NULL, dmin=0.03, medtest=NULL,
                     details=FALSE, retry.inits=20) {
  sig.missing <- missing(sig.ed)
  x <- as.matrix(xdat)
  if(!is.numeric(x)) stop('xdat must be numeric')
  if(is.null(maxr)) maxr <- ncol(x)
  if(length(maxr)!=1L || !is.finite(maxr) || maxr!=floor(maxr) ||
     maxr<2L || maxr>ncol(x)) stop('Invalid maxr (must be between 2 and ncol(xdat))')
  if(!identical(choose,'median')) stop('Only choose="median" is supported')
  x <- x[,seq_len(maxr),drop=FALSE]
  x <- x[complete.cases(x),,drop=FALSE]
  if(nrow(x)<2L || any(!is.finite(x))) stop('Need at least two finite blocks')
  reused <- !is.null(medtest)
  if(!reused) medtest <- redtest.all(x,h.fix=h.fix,num_inits=num_inits,
                            sig.ed=sig.ed,dmin=dmin,retry.inits=retry.inits)
  if(!is.null(medtest$sig.ed)) {
    if(!sig.missing && !isTRUE(all.equal(sig.ed,medtest$sig.ed)))
      stop('sig.ed does not match cached batch; rebuild batch and h grid')
    sig.ed <- medtest$sig.ed
  }
  if(!is.null(medtest$R) && medtest$R!=maxr) stop('maxr does not match cached batch')
  if(!is.null(medtest$n) && medtest$n!=nrow(x)) stop('Sample size does not match cached batch')
  if(is.null(h.fix)) h.fix <- medtest$h.fix
  if(is.null(h.fix)) h.fix <- numeric(0)
  if(!is.numeric(h.fix) || any(!is.finite(h.fix))) stop('Invalid h.fix')
  if(!is.null(medtest$h.fix) && !isTRUE(all.equal(as.numeric(h.fix),as.numeric(medtest$h.fix))))
    stop('h.fix does not match cached batch')
  names.m <- c('rglo','rggd','rgev','rk4d','rld','rgd',
               if(length(h.fix)) paste0('rk3d(h=',round(h.fix,3),')') else character(0))
  M <- length(names.m); opt_r <- medtest$opt_r
  if(length(opt_r)!=M || length(medtest$redtest)!=M || !is.numeric(opt_r)) stop('Invalid batch model count or orders')
  if(any(!is.na(opt_r) & (!is.finite(opt_r) | opt_r<1 | opt_r>maxr | opt_r!=floor(opt_r)))) stop('Invalid selected order')
  if(all(is.na(opt_r))) stop('No selected orders available')
  if(anyNA(opt_r)) warning('Missing selected orders omitted from median (legacy rule)',call.=FALSE)
  # Preserve original type-2 median with half-integer rounded upwards.
  otr <- as.integer(round(stats::quantile(opt_r,probs=.5,type=2,na.rm=TRUE)+1e-5))
  aic <- rep(Inf,M); theta <- matrix(NA_real_,M,4L)
  pc <- c('est.loc','est.scale','est.shape','est.shape2')
  for(j in seq_len(M)) {
    t <- medtest$redtest[[j]]
    if(!all(c('r','AIC',pc) %in% colnames(t)) || anyDuplicated(t[,'r']) ||
       !setequal(t[,'r'],seq_len(maxr))) stop('Invalid ED table for model ',j)
    i <- match(otr,t[,'r'])
    p <- as.numeric(unlist(t[i,pc,drop=FALSE],use.names=FALSE))
    a <- as.numeric(t[i,'AIC'])
    if(is.finite(a) && all(is.finite(p)) && p[2]>0) {
      aic[j] <- a; theta[j,] <- p
    }
  }
  if(!any(is.finite(aic))) stop('No valid finite AIC at median r=',otr)
  last <- which.min(aic); delta <- aic-aic[last]; good <- which(delta<2)
  z <- list(algorithm='rmed',rhats=opt_r,rstar=otr,mstar=last,
            best.model=paste(names.m[last],otr),theta=theta[last,])
  if(details) {
    z$model.names <- names.m; z$aic <- setNames(aic,names.m)
    z$delta <- setNames(delta,names.m); z$good.models <- names.m[good]
    z$good.indices <- good; z$theta.good.model <- theta[good,,drop=FALSE]
    z$h.fix <- h.fix; z$sig.ed <- sig.ed; z$reused.batch <- reused
    z$missing.orders <- which(is.na(opt_r)); z$opt.details <- medtest$opt.details
  }
  z
}
