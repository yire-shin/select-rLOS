# Run from the repository root. Fixed-h refits used in UV17.
# Annual top ten daily precipitation observations, 74 annual blocks.
# Data attribution does not establish redistribution permission.
# Data: Korea Meteorological Administration, https://data.kma.go.kr/
# Pohang station 138, daily precipitation (mm), 1949-2022.
source('R/source_rlos_v4.R')
e <- rlos.source('R','revised')
x <- as.matrix(readRDS('data/Pohang_rainfall.rds'))
stopifnot(identical(dim(x),c(74L,10L)),all(is.finite(x)))
x <- x[,1:6,drop=FALSE]
root <- 'results/figures'; dir.create(root,recursive=TRUE,showWarnings=FALSE)
P <- .99; bad <- 1e12
nll <- function(a) { z <- e$.rk3d_nll_v1(a,x); if(is.finite(z)) z else bad }
# A = (w^k-1)/k, where w=(1-P^h)/h; return level = mu-sigma*A.
AA <- function(k,h) { lw <- log(-expm1(h*log(P))/h); if(abs(k)<1e-10) lw else expm1(k*lw)/k }
# For given t,k,h, support requires sigma > max(0, max(k*(x-t))/w^k).
base_scale <- function(t,k,h) { w <- exp(k*log(-expm1(h*log(P))/h)); max(0,max(k*(x-t))/w) }
opt_safe <- function(st,fn) {
 z <- tryCatch(optim(st,fn,method='Nelder-Mead',control=list(maxit=3000,reltol=1e-10)),error=function(e) NULL)
 if(is.null(z)||!is.finite(z$value)||z$value>=bad/2||z$convergence!=0) return(NULL)
 z
}
profile_model <- function(label,h,start) {
 obj <- function(v) nll(c(v[1],exp(v[2]),v[3],h))
 fs <- lapply(c(-.15,-.3,-.45,start[3]),function(k) opt_safe(c(start[1],log(start[2]),k),obj))
 fs <- Filter(Negate(is.null),fs); if(!length(fs)) stop('MLE failed: ',label)
 f <- fs[[which.min(vapply(fs,function(z) z$value,0.0))]]
 a <- c(f$par[1],exp(f$par[2]),f$par[3],h); rl <- a[1]-a[2]*AA(a[3],h)
 cut <- -f$value-qchisq(.95,1)/2
 grid <- sort(unique(c(seq(250,850,by=2),rl))); mid <- match(rl,grid)
 out <- data.frame(t=grid,ll=NA_real_,sigma=NA_real_,k=NA_real_,n_success=0L)
 point <- function(t,prev) {
   fn <- function(v) {
     k <- v[2]; if(any(!is.finite(v))||abs(k)>10||abs(v[1])>40) return(bad)
     b <- base_scale(t,k,h); sc <- b+exp(v[1]); mu <- t+sc*AA(k,h)
     nll(c(mu,sc,k,h))
   }
   # Convert previous physical parameters into feasible transformed starts.
   starts <- rbind(prev,c(a[2],a[3]),c(a[2],-.1),c(a[2],-.45),c(a[2],-.7))
   starts <- unique(starts)
   sols <- lapply(seq_len(nrow(starts)),function(j) {
     k <- starts[j,2]; b <- base_scale(t,k,h)
     opt_safe(c(log(max(starts[j,1]-b,1)),k),fn)
   })
   sols <- Filter(Negate(is.null),sols)
   if(!length(sols)) return(c(NA,NA,NA,0))
   z <- sols[[which.min(vapply(sols,function(z) z$value,0.0))]]
   c(-z$value,base_scale(t,z$par[2],h)+exp(z$par[1]),z$par[2],length(sols))
 }
 out[mid,2:5] <- c(-f$value,a[2],a[3],length(fs))
 for(ids in list(seq.int(mid+1,nrow(out)),seq.int(mid-1,1))) {
   prev <- a[c(2,3)]
   for(i in ids) { z <- point(grid[i],prev); out[i,2:5] <- z; if(is.finite(z[1])) prev <- z[2:3] }
 }
 # Only accept contiguous finite points from the MLE to the first cutoff bracket.
 endpoint <- function(ids) {
   last <- mid
   for(i in ids) {
     if(!is.finite(out$ll[i])) return(NA_real_)
     if(out$ll[i]<=cut) return(grid[last]+(grid[i]-grid[last])*(cut-out$ll[last])/(out$ll[i]-out$ll[last]))
     last <- i
   }; NA_real_
 }
 ci <- c(endpoint(seq.int(mid-1,1)),endpoint(seq.int(mid+1,nrow(out))))
 if(max(out$ll,na.rm=TRUE)>-f$value+1e-5) warning(label,': profile exceeds fitted maximum; investigate MLE')
 write.csv(out,file.path(root,paste0(label,'_grid.csv')),row.names=FALSE)
 list(grid=out,summary=data.frame(method=label,h=h,mu=a[1],sigma=a[2],k=a[3],logLik=-f$value,cutoff=cut,return_level=rl,lower=ci[1],upper=ci[2],failed=sum(!is.finite(out$ll))))
}
z <- list(profile_model('Survival',-.064,c(87.158889,32.352894,-.27742896)),profile_model('Median',-.170,c(86.615328,32.172952,-.31481044)))
res <- do.call(rbind,lapply(z,`[[`,'summary')); print(res); write.csv(res,file.path(root,'profile_summary.csv'),row.names=FALSE)
png(file.path(root,'fig_proflike.png'),width=2400,height=2000,res=300)
plot(z[[1]]$grid$t,z[[1]]$grid$ll,type='l',col='red',lwd=2,ylim=c(min(res$cutoff)-2,max(res$logLik)+.5),xlab='Return level (mm)',ylab='Profile log-likelihood')
lines(z[[2]]$grid$t,z[[2]]$grid$ll,col='black',lwd=2)
for(i in 1:2) { abline(v=res$return_level[i],col=c('orange','green')[i],lty=2); abline(h=res$cutoff[i],col=c('blue','black')[i],lty=2); ci <- unlist(res[i,c('lower','upper')]); if(any(is.finite(ci))) abline(v=ci[is.finite(ci)],col=c('blue','black')[i],lty=2) }
dev.off()
cat('Output:',root,'\n')

# Observed information for the three free parameters (fixed h).
se <- t(vapply(seq_len(nrow(res)), function(i) {
 a <- unlist(res[i,c('mu','sigma','k')],use.names=FALSE)
 H <- optimHess(a,function(v) nll(c(v,res$h[i])))
 stopifnot(all(is.finite(H)),all(eigen(H,symmetric=TRUE,only.values=TRUE)$values>0))
 sqrt(diag(solve(H)))
},numeric(3)))
colnames(se) <- c('se_mu','se_sigma','se_k')
res <- cbind(res,se,AIC=-2*res$logLik+6)
write.csv(res,file.path(root,'pohang_profile_results.csv'),row.names=FALSE)
print(res)
# Marginal quantiles for negative h, using the same fixed-h refits.
q_marg <- function(p,s,a) {
 k <- a[3]; h <- a[4]; b <- qbeta(1-p,s,-1/h)
 w <- b/(1-b)/(-h)
 a[1]-a[2]*(if(abs(k)<1e-8) log(w) else expm1(k*log(w))/k)
}
fit <- lapply(seq_len(nrow(res)),function(i) unlist(res[i,c('mu','sigma','k','h')],use.names=FALSE))
png(file.path(root,'qq_pohang.png'),width=2500,height=2000,res=350)
par(mfrow=c(2,3)); p <- (seq_len(nrow(x))-.35)/nrow(x)
for(s in 1:6) {
 v <- sort(x[,s]); q1 <- q_marg(p,s,fit[[1]]); q2 <- q_marg(p,s,fit[[2]])
 plot(v,q2,pch=16,col='black',ylim=range(q1,q2),xlab='Empirical',ylab='Model',main=paste('r =',s)); points(v,q1,pch=16,col='red'); abline(0,1)
}
dev.off()
