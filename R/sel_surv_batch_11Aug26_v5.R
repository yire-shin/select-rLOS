# Survival algorithm: use the cached ED/AIC table, never refit supplied results.
sel.surv <- function(xdat, maxr=NULL, h.fix=NULL, crit='AIC', num_inits=5,
                     show=TRUE, sig.ed=0.10, qq=c(.98,.99,.995,.998),
                     true.para=NULL, dmin=0.03, survtest=NULL, details=FALSE, retry.inits=20,
                     numh=8, alpha.grid=0.01) {
  sig.missing <- missing(sig.ed)
  x <- as.matrix(xdat)
  if(!is.numeric(x)) stop('xdat must be numeric')
  if(is.null(maxr)) maxr <- ncol(x)
  if(length(maxr)!=1L || !is.finite(maxr) || maxr!=floor(maxr) || maxr<1L || maxr>ncol(x)) stop('Invalid maxr')
  if(!identical(crit,'AIC')) stop('Only AIC is supported')
  if(is.null(survtest)) {
    survtest <- redtest.all(x[,seq_len(maxr),drop=FALSE],h.fix=h.fix,
                            sig.ed=sig.ed,dmin=dmin,num_inits=num_inits,retry.inits=retry.inits,
                            numh=numh,alpha.grid=alpha.grid)
  }
  if(!is.null(survtest$sig.ed)) {
    if(!sig.missing && !isTRUE(all.equal(sig.ed,survtest$sig.ed)))
      stop("sig.ed does not match cached batch; rebuild batch and h grid")
    sig.ed <- survtest$sig.ed
  }
  if(is.null(h.fix)) h.fix <- survtest$h.fix
  if(is.null(h.fix)) h.fix <- numeric(0)
  if(!is.numeric(h.fix) || any(!is.finite(h.fix))) stop('Invalid h.fix')
  if(!is.null(survtest$h.fix) && !isTRUE(all.equal(as.numeric(h.fix),as.numeric(survtest$h.fix)))) stop('h.fix does not match cached batch')
  names.m <- c('rglo','rggd','rgev','rk4d','rld','rgd',
               if(length(h.fix)) paste0('rk3d_(h=',round(h.fix,3),')') else character(0))
  M <- length(names.m)
  if(length(survtest$redtest)!=M || length(survtest$opt_r)!=M) stop('Invalid batch model count')
  a <- matrix(NA_real_,maxr,M,dimnames=list(seq_len(maxr),names.m))
  pc <- c('est.loc','est.scale','est.shape','est.shape2')
  for(j in seq_len(M)) {
    t <- survtest$redtest[[j]]
    if(!all(c('r','AIC',pc) %in% colnames(t)) || anyDuplicated(t[,'r'])) stop('Invalid ED table for model ',j)
    ii <- match(seq_len(maxr),t[,'r'])
    if(anyNA(ii)) stop('Missing orders in ED table for model ',j)
    a[,j] <- as.numeric(t[ii,'AIC'])
    a[!is.finite(a[,j]),j] <- Inf
  }
  surv <- seq_len(M); eliminated <- integer(0); trace <- vector('list',maxr)
  for(r in seq_len(maxr)) {
    v <- a[r,surv]
    if(!any(is.finite(v))) stop('No finite AIC among surviving models at r=',r)
    # Eliminate exactly one worst candidate, preserving original first-index tie rule.
    best <- surv[which.min(v)]
    worst <- if(length(surv)>1L) surv[which.max(v)] else NA_integer_
    if(!is.na(worst)) {surv <- surv[surv!=worst]; eliminated <- c(eliminated,worst)}
    trace[[r]] <- list(r=r,eliminated=worst,survivors=surv,AIC=v)
    if(show) cat('numr=',r,' elim=',worst,' best=',best,' / surv=',surv,'\n')
    if(length(surv)==1L || r==maxr) break
  }
  # Choose from actual survivors, including when all AIC values are tied.
  bid <- surv[which.min(a[r,surv])]
  rr <- survtest$opt_r[bid]
  if(length(rr)!=1L || !is.finite(rr) || rr<1 || rr!=floor(rr)) stop('Invalid selected order for winning model')
  rr <- min(rr,maxr)
  t <- survtest$redtest[[bid]]; i <- match(rr,t[,'r'])
  p <- as.numeric(unlist(t[i,pc,drop=FALSE],use.names=FALSE))
  if(any(!is.finite(p)) || !is.finite(t[i,'AIC'])) stop('Winning model has invalid fit at selected r=',rr)
  z <- list(model.names=names.m,algorithm='surv',mstar=bid,rstar=rr,
            best.model=paste(names.m[bid],rr,sep=' '),theta=p)
  if(!is.null(survtest$grid$optr)) z$optr_rk4d <- survtest$grid$optr
  if(details) {z$h.fix <- h.fix; z$eliminated <- eliminated; z$survivors <- surv;
    z$trace <- trace[seq_len(r)]; z$aic <- a; z$cached.opt_r <- survtest$opt_r}
  z
}

# V2: reuse sequential ED estimates; evaluate unpenalized curvature once.
# The grid is a heuristic, not a confidence region.
h.select <- function(xdat, numh=8, sig.ed=0.10, dmin=0.03, h.min=-1.5,
                     low.xi=-0.7, uph=2.20, somek4d=NULL, num_inits=5,
                     se.min=0.05, fit.control=list(), estimation='auto',
                     adjust=TRUE, retry.inits=20, alpha.grid=0.01) {
  xdat <- as.matrix(xdat)
  if(!is.numeric(xdat)) stop('xdat must be numeric')
  xdat <- xdat[complete.cases(xdat),,drop=FALSE]
  if(nrow(xdat)<2L || ncol(xdat)<2L || any(!is.finite(xdat))) stop('Need finite data with at least two blocks and two orders')
  if(!is.numeric(alpha.grid) || length(alpha.grid)!=1L || !is.finite(alpha.grid) || alpha.grid<=0 || alpha.grid>=1) stop('alpha.grid must lie in (0,1)')
  if(length(numh)!=1L || !is.finite(numh) || numh<2 || numh!=floor(numh)) stop('numh must be an integer >= 2')
  if(length(dmin)!=1L || !is.finite(dmin) || dmin<0 || length(se.min)!=1L || !is.finite(se.min) || se.min<=0) stop('Invalid grid controls')
  if(length(h.min)!=1L || !is.finite(h.min) || length(uph)!=1L || !is.finite(uph) || h.min>=uph) stop('Invalid h bounds')
  maxr <- ncol(xdat)
  reused <- !is.null(somek4d)
  if(!reused) {
    # Preserve original fitting defaults; explicit fit.control may override them.
    somek4d <- multi.rEdtest.park(xdat,model='rk4d',method='ed',num_inits=num_inits,
                                  estimation=estimation,fit.control=fit.control,adjust=adjust,retry.inits=retry.inits)
  }
  cols <- c('r','p.values','est.loc','est.scale','est.shape','est.shape2')
  if(!is.data.frame(somek4d) || !all(cols %in% names(somek4d))) stop('Invalid cached rK4D ED table')
  if(anyDuplicated(somek4d$r) || !all(seq.int(2L,maxr) %in% somek4d$r)) stop('Cached ED table must contain each order 2,...,R')
  ed <- one_optr(somek4d,mid=4,sigL=sig.ed,h.fix=NULL,details=TRUE,bigR=maxr)
  # Original rule uses at least two orders to construct the grid.
  opt_r4 <- max(2L,ed$opt_r)
  j <- match(opt_r4,somek4d$r)
  rmle <- as.numeric(unlist(somek4d[j,c('est.loc','est.scale','est.shape','est.shape2')],use.names=FALSE))
  if(length(rmle)!=4L || any(!is.finite(rmle)) || rmle[2]<=0 || !is.finite(somek4d$p.values[j])) stop('No valid rK4D ED fit at grid construction order')
  if(any(!is.finite(rlos.loglik(xdat,rmle,r=opt_r4)))) stop('Cached rK4D parameters violate data support')
  # The original grid used the UNpenalized likelihood Hessian, even after MPLE.
  # Use curvature at the supplied estimate, never refit. It is a grid scale only.
  inf <- tryCatch(rk4d.inference.park(rmle,xdat,r=opt_r4,hessian=TRUE),error=function(e) list(hessian.status=conditionMessage(e)))
  hstatus <- inf$hessian.status
  if(is.null(hstatus)) hstatus <- 'not_available'
  good <- identical(hstatus,'ok') && length(inf$se)==4L && all(is.finite(inf$se)) && all(inf$se>0)
  se <- if(good) inf$se else rep(se.min,4L)
  grid.scale <- max(se[4],se.min)
  probs <- seq(alpha.grid/2, 1-alpha.grid/2, length.out=numh)
  candidates <- rmle[4]+stats::qnorm(probs)*grid.scale
  # Original distance rule and global r admissibility. Apply to fallback too.
  admissible <- function(v) {
    ok <- is.finite(v) & v>h.min & v<=uph & 1-(maxr-1)*v>0
    ok <- ok & !(v<0 & rmle[3]*v<=-1)
    ok <- ok & abs(v-rmle[4])>=dmin & abs(v+1)>=dmin & abs(v)>=dmin
    unique(v[which(ok)])
  }
  h.fix <- admissible(candidates)
  grid.fallback <- FALSE
  if(!length(h.fix)) {
    h.fix <- admissible(c(-0.4,-0.3,-0.2,-0.1)); grid.fallback <- TRUE
  } else if(all(h.fix>=0)) {
    h.fix <- admissible(c(-0.3,-0.2,-0.1,h.fix)); grid.fallback <- TRUE
  }
  if(!length(h.fix)) warning('No admissible fixed-h grid candidates',call.=FALSE)
  list(se=se,h.fix=h.fix,optr=opt_r4,rmle=rmle,
       sig.ed=sig.ed,ed.optr=ed$opt_r,ed.details=ed,edtest=somek4d,reused.ed=reused,
       hessian.status=hstatus,se.fallback=!good,grid.scale=grid.scale,
       grid.fallback=grid.fallback,raw.grid=candidates,
       alpha.grid=alpha.grid,numh=numh,grid.probs=probs,
       curvature.note='Unpenalized observed curvature; heuristic grid scale, not a certified SE or CI')
}

# Legacy helper retained for callers; h.select no longer uses it.
rk4d.lik.park.fisher <- function(a, uph=uph, low.xi=low.xi,
                                 rdata=rdata, kappa2=kappa2,
                                 ropt=ropt) {
  
  # if( z$trans == FALSE){
  mu=a[1]
  sc=a[2]
  xi=a[3]
  h=a[4]
  penalty=0
  xdat=rdata
  penh=penk=NULL
  r=ropt
  
  # }else{
  #   mu <- drop(mumat %*% (a[1:npmu]))
  #   sc <- drop(sigmat %*% (a[seq(npmu + 1, length = npsc)]))
  #   xi <- drop(shmat %*% (a[seq(npmu + npsc + 1, length = npsh)]))
  #   h <- drop(hmat %*% (a[seq(npmu + npsc + nph + 1, length = nph)]))
  # }
  
  if( any(is.na(a)) | any(is.null(a))) return(10^6)  # park
  if( xi <=  low.xi | xi > 2.999) return(10^6) # park
  if( abs(xi) <= 0.001) xi = sign(xi)*0.001
  if( abs(h) <= 0.001) h = sign(h)*0.001
  if( sc <= 0.001) sc = 0.001
  #    if( h <  -.999 | h > .999) return(10^6) # park
  if( h <=  -4.5 | h > uph) return(10^6) # park
  if(sc > 5*kappa2) return(10^6) # park
  if( h < 0 & xi*h <= -1) return(10^6) # park
  
  ri <- (r - seq(1:(r)))
  cr <- (1 - ri * h[1])
  if (any(sc <= 0) | any(cr <= 0)) 
    return(10^6)
  y <- 1 - xi * (xdat - mu)/sc
  
  if ( min(y, na.rm=T) <= 0) return(10^6)
  zr <- as.matrix(xdat[, r], ncol = 1)
  
  f <- 1 - h * (1 - xi * (zr - mu)/sc)^(1/xi)
  
  po = 1 - xi * (zr - mu)/sc
  if( min(po, na.rm=T) <= 0) {
    pou=NA
  }else{
    pou = po^(1/xi)
  }
  
  if(is.null(pou)) pou=1e-11
  pou[is.na(pou)]= 1e-11
  
  if( any(abs(pou) <= 1e-10) ) {
    id= which(abs(pou) <= 1e-10) 
    pou[id]= sign(pou[id])*1e-10
  }
  pool = 1/pou
  
  if (max(h) > min(pool, na.rm = TRUE) ) 
    #      if (max(h) > min(1/(1 - xi * (zr - mu)/sc)^(1/xi), na.rm = TRUE)) 
    return(10^6)
  if (r >= 2 && min(h) > (1/(r - 1))) 
    return(10^6)
  if (min(y, na.rm = TRUE) <= 0 || min(f, na.rm = TRUE) <= 
      0 || max(f^(1/h), na.rm = TRUE) > 1) 
    return(10^6)
  y <- log(sc) + (1 - 1/xi) * log(y) - log(cr)
  y <- rowSums(y, na.rm = TRUE)
  
  
  if (is.null(penk) == F) {
    if (penk == "CD") {
      if (xi[1] >= 0) {
        p_k <- 1
      }
      else if (xi[1] > -1 && xi[1] < 0) {
        p_k <- exp(-((1/(1 + xi[1])) - 1))
      }
      else if (xi[1] <= -1) {
        p_k <- 0
      }
    }
    else if (penk == "MS") {
      if (xi[1] >= 0.5 || xi[1] <= -0.5) 
        return(10^6)
      p_k <- ((0.5 + xi[1])^(6 - 1)) * ((0.5 - xi[1])^(9 - 
                                                         1))/beta(6, 9)
    }
  }
  if (is.null(penh) == F) {
    if (penh == "MS") {
      if (h[1] <= -0.5 || h[1] >= 0.5) 
        return(10^6)
      Bef <- function(x) {
        ((0.5 + x)^(6 - 1)) * ((0.5 - x)^(9 - 1))
      }
      Be <- stats::integrate(Bef, lower = -0.5, upper = 0.5)[1]$value
      p_h <- ((0.5 + h[1])^(6 - 1)) * ((0.5 - h[1])^(9 - 
                                                       1))/Be
    }
    else if (penh == "MSa") {
      if (h[1] >= 1.2 || h[1] <= -1.2) 
        return(10^6)
      Bef <- function(x) {
        ((1.2 + x)^(6 - 1)) * ((1.2 - x)^(9 - 1))
      }
      Be <- stats::integrate(Bef, lower = -1.2, upper = 1.2)[1]$value
      p_h <- ((1.2 + h[1])^(6 - 1)) * ((1.2 - h[1])^(9 - 
                                                       1))/Be
    }
  }
  if (is.null(penk) == T & is.null(penh) == T) {
    penalty <- 0
  }
  else if (is.null(penk) == F & is.null(penh) == F) {
    penalty <- r * log(p_k * p_h)
  }
  else if (is.null(penk) == F) {
    penalty <- r * log(p_k)
  }
  else if (is.null(penh) == F) {
    penalty <- r * log(p_h)
  }
  
  if( any(abs(y) > 10^6) ) return(10^6)
  
  sum((r * h - 1)/h * log(f) + y, na.rm = TRUE) - penalty
}
#----------------------------------------------------  