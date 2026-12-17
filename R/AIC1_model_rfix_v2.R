# Evaluate the block-maxima AIC using parameters estimated at order r.
# Source com.aic_10Aug26_v2.R and EDtest_subs_16July26_v2.R first.
# Preserve original positional arguments; name.m is retained for compatibility.
AIC1.model.rfix <- function(xdat, h.fix=NULL, r=NULL,
                            mid=NULL, name.m, edtest1=NULL,
                            invalid.aic=Inf) {
  xdat <- as.matrix(xdat)
  R <- ncol(xdat)
  nhfix <- length(h.fix)
  npar <- c(3,3,3,4,2,2,rep(3,nhfix))
  if (length(r)!=1L || !is.finite(r) || r!=floor(r) || r<1 || r>R)
    stop('invalid r')
  if (length(mid)!=1L || !is.finite(mid) || mid!=floor(mid) ||
      mid<1 || mid>length(npar)) stop('invalid mid')
  if (length(invalid.aic)!=1L || is.na(invalid.aic) || invalid.aic == -Inf)
    stop('invalid invalid.aic')
  if (is.null(edtest1$redtest) || length(edtest1$redtest)<mid)
    stop('edtest1 must contain the candidate ED table')
  tab <- edtest1$redtest[[mid]]
  cols <- c('r','est.loc','est.scale','est.shape','est.shape2')
  if (is.null(dim(tab)) || !all(cols %in% colnames(tab)))
    stop('ED table is missing required columns')
  idx <- which(tab[, 'r']==r)
  if (!length(idx)) return(invalid.aic)
  if (length(idx)>1L) stop('duplicate rows for requested r')
  theta <- as.numeric(unlist(tab[idx,cols[-1L],drop=FALSE],use.names=FALSE))
  if (any(!is.finite(theta)) || theta[2]<=0) return(invalid.aic)
  if (mid>=7L) {
    h <- h.fix[mid-6L]
    if (!is.finite(h) || !isTRUE(all.equal(theta[4],h,tolerance=1e-10)))
      return(invalid.aic)
    if (1-(r-1)*h<=0) return(invalid.aic)
    theta[4] <- h
  }
  # Deliberately evaluate r=1, NOT the likelihood of the fitting order r.
  com.aic.fast(xdat,r=1L,mid=mid,theta=theta,npar=npar,
               nhfix=nhfix,invalid.aic=invalid.aic)
}
