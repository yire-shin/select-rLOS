# AIC for stationary rLOS models. Source EDtest_subs_16July26_v2.R first.
# All theta vectors use (mu, sigma, k, h), Hosking convention.
# Preserve original model numbering and positional arguments.
com.aic.fast <- function(data, r=NULL, mid=NULL, theta=NULL,
                         npar=NULL, nhfix, invalid.aic=Inf) {
  if (!is.numeric(data) || !(is.matrix(data) || is.vector(data))) {
    if (is.data.frame(data) && all(vapply(data,is.numeric,logical(1))))
      data <- as.matrix(data)
    else stop('data must be numeric')
  }
  data <- as.matrix(data)
  if (is.null(r)) r <- ncol(data)
  if (length(r)!=1L || !is.finite(r) || r!=floor(r) || r<1 || r>ncol(data)) stop('invalid r')
  if (length(nhfix)!=1L || !is.finite(nhfix) || nhfix<0 || nhfix!=floor(nhfix)) stop('invalid nhfix')
  if (length(mid)!=1L || !is.finite(mid) || mid<1 || mid!=floor(mid)) stop('invalid mid')
  if (is.null(npar)) npar <- c(3,3,3,4,2,2,rep(3,nhfix))
  if (mid>length(npar) || !is.finite(npar[mid]) || npar[mid]<1 || npar[mid]!=floor(npar[mid])) stop('invalid npar for mid')
  if (length(invalid.aic)!=1L || is.na(invalid.aic) || invalid.aic == -Inf) stop('invalid invalid.aic')
  if (!exists('rlos.loglik',mode='function')) stop('Source EDtest_subs_16July26_v2.R (or rlos.loglik.final.R) first')
  if (!is.numeric(theta) || length(theta)<2L) return(invalid.aic)
  p <- as.numeric(theta[seq_len(4L)])
  # Set exact fixed shapes, rather than using legacy +/- 0.0001 placeholders.
  if (mid==1L) p[4] <- -1
  else if (mid==2L) p[3] <- 0
  else if (mid==3L || mid>6L+nhfix) p[4] <- 0
  else if (mid==5L) p[3:4] <- c(0,-1)
  else if (mid==6L) p[3:4] <- c(0,0)
  # mid=4 and fixed-h rK3D candidates retain supplied shapes.
  if (any(!is.finite(p)) || p[2]<=0 || nrow(data)==0L) return(invalid.aic)
  ll <- rlos.loglik(data,par=p,r=r)
  if (length(ll)!=nrow(data) || any(!is.finite(ll))) return(invalid.aic)
  aic <- -2*sum(ll)+2*npar[mid]
  if (!is.finite(aic)) return(invalid.aic)
  as.numeric(aic)
}

com.aic <- function(data, r=NULL, mid=NULL, theta=NULL,
                    npar=NULL, nhfix, invalid.aic=Inf) {
  if (length(mid)!=1L || !is.finite(mid) || mid<1 || mid!=floor(mid)) stop('invalid mid')
  if (is.null(dim(theta)) || mid>nrow(theta)) stop('theta must contain a row for mid')
  com.aic.fast(data,r,mid,theta[mid,],npar,nhfix,invalid.aic)
}
