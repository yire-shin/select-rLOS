# Optimal r selection. Original priority: raw, StrongStop, ForwardStop.
# ED tests at order j assess inclusion of j; rejection selects j-1.
# No rejection selects maximum admissible tested order, not number of rows.
# Score-test convention (legacy): first rejected order itself.
.optr_core <- function(tab, mid, sigL, h.fix, method, bigR=NULL,
                       extended=FALSE, na.action=c('truncate','fail'), details=FALSE) {
  na.action <- match.arg(na.action)
  method <- match.arg(method,c('ed','pbscore','multscore'))
  if(length(sigL)!=1L || !is.finite(sigL) || sigL<0 || sigL>1) stop('Invalid sigL')
  if(length(mid)!=1L || !is.finite(mid) || mid<1 || mid!=floor(mid)) stop('Invalid mid')
  if(!is.data.frame(tab) && !is.matrix(tab)) stop('ED table required')
  maxattr <- attr(tab,'max.r'); tab <- as.data.frame(tab)
  if(!all(c('r','p.values') %in% names(tab))) stop('Missing r or p.values column')
  rr <- tab$r
  if(!is.numeric(rr) || any(is.finite(rr) & (rr<0 | rr!=floor(rr)))) stop('Invalid r column')
  first <- if(method=='ed') 2L else 1L
  keep <- which(is.finite(rr) & rr>=first)
  if(anyDuplicated(rr[keep])) stop('Duplicate tested order')
  observed <- max(c(1,rr[keep],maxattr),na.rm=TRUE)
  if(!is.null(bigR)) {
    if(length(bigR)!=1L || !is.finite(bigR) || bigR<1 || bigR!=floor(bigR)) stop('Invalid bigR')
    observed <- min(observed,bigR)
    # Explicit bigR also identifies missing trailing tests.
    observed <- bigR
  }
  R <- as.integer(observed)
  if(mid>=7L && mid<=6L+length(h.fix)) {
    h <- h.fix[mid-6L]
    if(!is.finite(h)) stop('Invalid fixed h')
    R <- max(which(1-(seq_len(R)-1)*h>0))
  }
  finish <- function(r, reason, rejected=NA_integer_, failed=NA_integer_, threshold=NA_real_) {
    r <- as.integer(r)
    if(details) return(list(opt_r=r,reason=reason,rejected.r=rejected,failed.r=failed,max.r=R,threshold=threshold))
    r
  }
  if(R<first) return(finish(R,'no_test_required'))
  orders <- seq.int(first,R)
  ix <- match(orders,rr)
  p <- tab$p.values[ix]
  valid <- is.finite(p) & p>=0 & p<=1
  bad <- which(!valid)
  failed <- if(length(bad)) orders[bad[1L]] else NA_integer_
  # Do not treat a failed test as rejection or acceptance. Use only the
  # contiguous successfully tested prefix. Adjusted p-values are not used
  # if any raw test is missing within the admissible range.
  eligible <- if(length(bad)) seq_len(bad[1L]-1L) else seq_along(orders)
  levels <- if(extended) unique(c(sigL,min(1,sigL+0.05))) else sigL
  for(nm in c('p.values','StrongStop','ForwardStop')) {
    if(!nm %in% names(tab)) next
    if(nm!='p.values' && length(bad)) next
    v <- tab[[nm]][ix]
    for(a in levels) {
      hit <- eligible[which(is.finite(v[eligible]) & v[eligible]>=0 & v[eligible]<=a)]
      if(length(hit)) {
        j <- orders[hit[1L]]
        selected <- if(method=='ed') j-1L else j
        return(finish(selected,nm,j,failed,a))
      }
    }
  }
  if(length(bad)) {
    msg <- sprintf('ED/score result unavailable at r=%d; no rejection established before failure',failed)
    if(na.action=='fail') stop(msg)
    warning(msg,call.=FALSE)
    return(finish(max(1L,failed-1L),'incomplete_tests',failed=failed))
  }
  finish(R,'no_rejection')
}

one_optr <- function(Edtest, mid, sigL=0.05, h.fix=NULL, method='ed',
                     na.action=c('truncate','fail'), details=FALSE, bigR=NULL) {
  .optr_core(Edtest,mid,sigL,h.fix,method,bigR,FALSE,na.action,details)
}
one_optr2 <- function(Edtest, mid, sigL=0.05, h.fix=NULL, method='ed',
                      na.action=c('truncate','fail'), details=FALSE, bigR=NULL) {
  .optr_core(Edtest,mid,sigL,h.fix,method,bigR,TRUE,na.action,details)
}
one_optr_batch <- function(Edtest, mid, sigL=0.05, h.fix=NULL, method='ed',
                           na.action=c('truncate','fail'), details=FALSE, bigR=NULL) {
  if(is.null(h.fix)) h.fix <- Edtest$h.fix
  one_optr(Edtest$redtest[[mid]],mid,sigL,h.fix,method,na.action,details,bigR)
}
find_optr <- function(redtest,bigR,nmod,sigL=0.05,h.fix=NULL,
                      method='ed',na.action=c('truncate','fail'),details=FALSE) {
  if(length(nmod)!=1L || !is.finite(nmod) || nmod<1 || nmod!=floor(nmod)) stop('Invalid nmod')
  if(!is.null(redtest$redtest)) {
    if(is.null(h.fix)) h.fix <- redtest$h.fix
    redtest <- redtest$redtest
  }
  # A single table retains the original shared-table behavior.
  single <- is.data.frame(redtest) || is.matrix(redtest) || !is.null(redtest$r)
  if(single) redtest <- rep(list(as.data.frame(redtest)),nmod)
  if(length(redtest)!=nmod) stop('Number of ED tables differs from nmod')
  ans <- lapply(seq_len(nmod),function(mid) one_optr(redtest[[mid]],mid,sigL,h.fix,method,na.action,details,bigR))
  if(details) ans else as.integer(unlist(ans,use.names=FALSE))
}
