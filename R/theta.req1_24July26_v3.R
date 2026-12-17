# r=1 fitting for candidate models. Requires EDtest_subs_16July26_v2.R
# and the improved model-specific fitting functions.
# All returned parameters are in Hosking order (mu, sigma, k, h).
theta.req1 <- function(xdat, surv=NULL, h.fix=NULL, num_inits=5,
                       details=FALSE, estimation=c('auto','MLE','MPLE')) {
  estimation <- match.arg(estimation)
  x <- as.matrix(xdat)
  if(!is.numeric(x)||ncol(x)<1L||nrow(x)<2L) stop('Require numeric data with at least two blocks')
  x <- x[,1L,drop=FALSE]
  if(any(!is.finite(x))) stop('Nonfinite block maxima')
  if(!is.null(h.fix)&&(!is.numeric(h.fix)||any(!is.finite(h.fix)))) stop('Invalid h.fix')
  if(!is.numeric(num_inits)||length(num_inits)!=1L||!is.finite(num_inits)||num_inits<1||num_inits!=floor(num_inits)) stop('Invalid num_inits')
  models <- c('rglo','rggd','rgev','rk4d','rld','rgd',rep('rk3d',length(h.fix)))
  nmod <- length(models)
  if(is.null(surv)) surv <- seq_len(nmod)
  if(!is.numeric(surv)||any(!is.finite(surv))||any(surv!=floor(surv))||any(surv<1|surv>nmod)) stop('Invalid surv indices')
  if(!exists('.ed_canonical',mode='function')||!exists('rlos.loglik',mode='function')) stop('Source EDtest_subs_16July26_v2.R first')
  retheta <- matrix(NA_real_,nmod,4L)
  diag <- data.frame(mid=seq_len(nmod),model=models,estimation=NA_character_,status='not.requested',attempts=0L,conv=NA_integer_,reason=NA_character_,stringsAsFactors=FALSE)
  for(mid in unique(surv)) {
    m <- models[mid]; h <- if(m=='rk3d') h.fix[mid-6L] else NULL
    fn <- paste0(m,'.fit.park')
    if(!exists(fn,mode='function')) stop('Source ',fn,' fitting code first')
    args <- list(xdat=x,r=1L,num_inits=num_inits,show=FALSE,reltol=1e-5)
    if(m=='rk3d') args$h.fix <- h
    if(m %in% c('rk4d','rk3d')) args$fallback <- FALSE
    eligible <- m %in% .ed_mple_models
    run <- function(penalized=FALSE) {
      aa <- args
      if(penalized) aa$reltol <- if(m=='rggd') 1e-7 else if(m %in% c('rk4d','rk3d')) 1e-4 else 1e-5
      tryCatch(if(penalized) .ed_mple_fit(m,aa,'CD','MSa') else do.call(get(fn,mode='function'),aa),
               error=function(e) list(error=conditionMessage(e)))
    }
    canonical <- function(f) {
      if(!is.list(f)||!is.null(f$error)||!isTRUE(f$conv==0)||is.null(f$mle)) return(NULL)
      if(!is.null(f$status)&&!f$status %in% c('converged','boundary')) return(NULL)
      a <- tryCatch(.ed_canonical(f$mle,m,h),error=function(e) NULL)
      if(is.null(a)||!all(is.finite(rlos.loglik(x,a)))) return(NULL)
      a
    }
    used <- if(estimation=='MPLE'&&eligible) 'MPLE' else 'MLE'
    f <- run(used=='MPLE'); a <- canonical(f); attempts <- 1L
    reason <- if(is.null(a)) 'invalid.or.failed.MLE' else if(m=='rk4d'&&(a[3]< -0.5||a[3]>0.5||a[4]>1)) 'legacy.shape.threshold' else if(m %in% c('rk3d','rglo')&&a[3]< -0.5) 'legacy.shape.threshold' else NA_character_
    if(estimation=='auto'&&eligible&&!is.na(reason)) {
      f <- run(TRUE); a <- canonical(f); used <- 'MPLE'; attempts <- 2L
    }
    diag$estimation[mid] <- used; diag$attempts[mid] <- attempts
    diag$conv[mid] <- if(length(f$conv)==1L) as.integer(f$conv) else NA_integer_
    diag$reason[mid] <- if(attempts==2L) reason else if(is.null(a)) 'invalid.or.failed.fit' else NA_character_
    if(is.null(a)) {diag$status[mid] <- 'fit.failed'; if(!is.null(f$error)) diag$reason[mid] <- f$error} else {
      retheta[mid,] <- a; diag$status[mid] <- 'ok'
    }
  }
  if(details) return(list(theta=retheta,diagnostics=diag))
  attr(retheta,'diagnostics') <- diag
  retheta
}
