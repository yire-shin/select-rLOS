# Load either complete version without overwriting the other.
rlos.source <- function(path='.', version=c('revised','original'), envir=NULL) {
  version <- match.arg(version)
  path <- normalizePath(path, winslash='/', mustWork=TRUE)
  if(is.null(envir)) envir <- new.env(parent=parent.env(globalenv()))
  revised <- c('rk4d.fit.park.v4.1_v2.R','rk3d.fit.park.final_v5.R',
    'rgev.fit.park.final_v2.R','rgev2.fit.park.final.R','rggd.fit.park.final_v3.R',
    'rglo.fit.park.final_v2.R','contam_rlosr_18July26_v2.R','EDtest_subs_16July26_v5.R',
    'theta.req1_24July26_v3.R','com.aic_10Aug26_v2.R','optr_find_24July26_v2.R',
    'sel_surv_batch_11Aug26_v5.R','redtest_all_10Aug26_v7.R',
    'sel_rmed_batch_11Aug26_v2.R','AIC1_model_rfix_v2.R','Alteria_new_batch_20Aug26_v2.R')
  original <- c('rk4d.fit.park.15Sep25.R','rk3d.fit.park_15Sep25.R',
    'rgev.fit.park_17Oct25.R','rgev2.fit.park_22Aug25.R','rggd.fit.park_15Sep25.R',
    'rglo.fit.park.15Sep25.R','contam_rlosr_18July26.R','EDtest_subs_16July26.R',
    'theta.req1_24July26.R','com.aic_10Aug26.R','optr_find_24July26.R',
    'sel_surv_batch_11Aug26.R','redtest_all_10Aug26.R','sel_rmed_batch_11Aug26.R',
    'AIC1_model_rfix.R','Alteria_new_batch_20Aug26.R')
  ff <- if(version=='revised') revised else original
  packages <- if(version=='revised') c('lmomco','eva') else c('lmomco','eva','Rsolnp')
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Missing R packages: ',paste(missing,collapse=', '))
  if(any(!file.exists(file.path(path,ff)))) stop('Missing source files: ',paste(ff[!file.exists(file.path(path,ff))],collapse=', '))
  # Legacy functions use unqualified package calls. Do not attach packages globally.
  if(version=='original') {
    for(nm in c('lmoms','pargev','pargum','quagev','vec2par','quawak')) assign(nm,getExportedValue('lmomco',nm),envir)
    assign('solnp',getExportedValue('Rsolnp','solnp'),envir)
    # Import public eva functions without attaching packages globally.
    for(nm in getNamespaceExports('eva')) {
      obj <- getExportedValue('eva',nm)
      if(is.function(obj)) assign(nm,obj,envir)
    }
  }
  for(f in ff) sys.source(file.path(path,f),envir=envir)
  attr(envir,'rlos.version') <- version
  attr(envir,'rlos.files') <- ff
  invisible(envir)
}
