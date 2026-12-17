# New driver; requires the authors' original 74 x 10 rainfall matrix.
# Run: Rscript scripts/run_pohang.R data/Pohang_rainfall.rds
args <- commandArgs(trailingOnly=TRUE)
f <- if(length(args)) args[1] else "data/Pohang_rainfall.rds"
if(!file.exists(f)) stop("Missing original Pohang rainfall data: ",f)
if(grepl("\\.csv$",f,ignore.case=TRUE)) {
  d <- read.csv(f,check.names=FALSE)
  if("year" %in% names(d)) {
    stopifnot(identical(as.integer(d$year),1949:2022)); d$year <- NULL
  }
} else d <- readRDS(f)
if(is.list(d) && !is.data.frame(d) && !is.matrix(d)) {
  if(!"138" %in% names(d)) stop("Station 138 not present in RDS list")
  d <- d[["138"]]
  if(ncol(d)==11L) {
    d <- d[complete.cases(d[,2:11]),,drop=FALSE]
    stopifnot(identical(as.integer(d[,1]),1949:2022)); d <- d[,2:11]
  }
}
x <- as.matrix(d)
stopifnot(is.numeric(x),identical(dim(x),c(74L,10L)),all(is.finite(x)),
  all(x>=0),all(x[,-10L]>=x[,-1L]))
source("R/source_rlos_v4.R")
e <- rlos.source("R","revised")
set.seed(20261211L) # driver seed, not verified as historical Pohang seed
b <- e$redtest.all(x,sig.ed=.10,numh=8,dmin=.03,num_inits=5,retry.inits=0,estimation="auto")
s <- e$sel.surv(x,survtest=b,show=FALSE,details=TRUE)
m <- e$sel.rmed(x,medtest=b,details=TRUE)
a <- e$Alteria.new(x,start="surv",mid.best=s$mstar,rhat.best=s$rstar,altest=b,details=TRUE)
c <- e$Alteria.new(x,start="rmed",mid.best=m$mstar,rhat.best=m$rstar,altest=b,details=TRUE)
res <- list(Survival=s,Median=m,AltSurvival=a,AltMedian=c)
root <- "results/pohang"; dir.create(root,recursive=TRUE,showWarnings=FALSE)
saveRDS(list(batch=b,selection=res),file.path(root,"fit.rds"))
rows <- lapply(names(res),function(nm){z <- res[[nm]]; j <- z$mstar; r <- z$rstar; tab <- b$redtest[[j]]; i <- match(r,tab$r); data.frame(method=nm,model=b$model.names[j],r=r,mu=tab$est.loc[i],sigma=tab$est.scale[i],k=tab$est.shape[i],h=tab$est.shape2[i],AIC=tab$AIC[i])})
write.csv(do.call(rbind,rows),file.path(root,"selections.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
print(do.call(rbind,rows))
