# Lowestoft, BODC ACD sea-level observations, 1964--2014.
# Run in the existing rLOS code directory. No existing source files are changed.
run.lowestoft <- function(path='R',
                          R.values=c(10L,20L,40L,60L,100L,125L),
                          outdir='lowestoft_largeR', seed=20261213L) {
  path <- normalizePath(path,winslash='/',mustWork=TRUE)
  raw <- read.csv(file.path(path,'Lowestoft_1964_2014_R125.csv'),check.names=FALSE)
  stopifnot(identical(as.integer(raw$year),1964:2014),
            all(paste0('r',1:125) %in% names(raw)))
  X <- as.matrix(raw[,paste0('r',1:125)])
  stopifnot(all(is.finite(X)),all(X[,-125]>=X[,-1]),
            all(R.values %in% 2:125),!anyDuplicated(R.values))
  loader <- new.env(); sys.source(file.path(path,'source_rlos_v5.R'),envir=loader)
  e <- loader$rlos.source(path,'revised')
  root <- file.path(path,outdir); dir.create(root,recursive=TRUE,showWarnings=FALSE)
  # Optional check against the packaged example. Do not change the data to force agreement.
  if(requireNamespace('eva',quietly=TRUE)) {
    ee <- new.env(); data('lowestoft',package='eva',envir=ee)
    if(exists('lowestoft',ee,inherits=FALSE)) {
      Z <- as.matrix(ee$lowestoft)
      cat('eva::lowestoft dimensions:',dim(Z),'\n')
      if(nrow(Z)==51 && is.numeric(Z) && ncol(Z)>=1 && ncol(Z)<=125) {
        D <- X[,seq_len(ncol(Z)),drop=FALSE]-Z
        print(summary(as.vector(D)))
        write.csv(data.frame(year=raw$year,D),file.path(root,'eva_difference.csv'),row.names=FALSE)
      }
    }
  }
  timed <- function(fun) {
    t <- proc.time()[['elapsed']]; w <- character()
    a <- tryCatch(withCallingHandlers(fun(),warning=function(z) {
      w <<- c(w,conditionMessage(z)); invokeRestart('muffleWarning')
    }),error=function(z) z)
    list(value=a,seconds=unname(proc.time()[['elapsed']]-t),warnings=w)
  }
  results <- list(); times <- list(); diags <- list()
  for(R in R.values) {
    cat('\nR =',R,'; starting batch fitting\n'); flush.console()
    x <- X[,seq_len(R),drop=FALSE]; set.seed(seed)
    b <- timed(function() e$redtest.all(x,sig.ed=.10,numh=8,alpha.grid=.01,
                  dmin=.03,num_inits=5,retry.inits=0,estimation='auto'))
    if(inherits(b$value,'error')) {
      times[[length(times)+1L]] <- data.frame(R=R,stage='batch',seconds=b$seconds,ok=FALSE,message=conditionMessage(b$value))
    } else {
      B <- b$value
      saveRDS(B,file.path(root,sprintf('batch_R%03d.rds',R)))
      times[[length(times)+1L]] <- data.frame(R=R,stage='batch',seconds=b$seconds,ok=TRUE,message=paste(b$warnings,collapse=' | '))
      dg <- do.call(rbind,lapply(seq_along(B$diagnostics),function(j) data.frame(R=R,model_index=j,model=B$model.names[j],B$diagnostics[[j]])))
      diags[[length(diags)+1L]] <- dg
      cat('Batch finished:',round(b$seconds,2),'sec; candidates:',length(B$model.names),'\n'); flush.console()
      s <- timed(function() e$sel.surv(x,survtest=B,show=FALSE,details=TRUE))
      m <- timed(function() e$sel.rmed(x,medtest=B,details=TRUE))
      alt.s <- timed(function() {if(inherits(s$value,'error')) stop('Survival initialization failed'); e$Alteria.new(x,start='surv',mid.best=s$value$mstar,rhat.best=s$value$rstar,altest=B,details=TRUE)})
      am <- timed(function() {if(inherits(m$value,'error')) stop('r-Median initialization failed'); e$Alteria.new(x,start='rmed',mid.best=m$value$mstar,rhat.best=m$value$rstar,altest=B,details=TRUE)})
      fits <- list(Survival=s,Median=m,AltSurvival=alt.s,AltMedian=am)
      saveRDS(fits,file.path(root,sprintf('selections_R%03d.rds',R)))
      for(nm in names(fits)) {
        f <- fits[[nm]]; v <- f$value
        ok <- !inherits(v,'error') && length(v$mstar)==1L && length(v$rstar)==1L
        msg <- if(inherits(v,'error')) conditionMessage(v) else paste(c(v$ifail,f$warnings),collapse=' | ')
        times[[length(times)+1L]] <- data.frame(R=R,stage=nm,seconds=f$seconds,ok=ok,message=msg)
        if(ok) {
          j <- v$mstar; r <- v$rstar; tt <- B$redtest[[j]]; i <- match(r,tt$r)
          p <- as.numeric(unlist(tt[i,c('est.loc','est.scale','est.shape','est.shape2')],use.names=FALSE))
          results[[length(results)+1L]] <- data.frame(R=R,method=nm,model=B$model.names[j],model_index=j,r=r,mu=p[1],sigma=p[2],k=p[3],h=p[4],AIC=tt$AIC[i],candidates=length(B$model.names),batch_seconds=b$seconds,selection_seconds=f$seconds,status=msg)
        }
      }
    }
    write.csv(do.call(rbind,times),file.path(root,'timing.csv'),row.names=FALSE)
    if(length(results)) write.csv(do.call(rbind,results),file.path(root,'selections.csv'),row.names=FALSE)
    if(length(diags)) write.csv(do.call(rbind,diags),file.path(root,'fit_diagnostics.csv'),row.names=FALSE)
    cat('Completed R =',R,'\n'); flush.console()
  }
  writeLines(capture.output(sessionInfo()),file.path(root,'sessionInfo.txt'))
  invisible(list(timing=do.call(rbind,times),selections=if(length(results)) do.call(rbind,results) else NULL))
}
