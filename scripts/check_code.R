# Run from repository root: Rscript scripts/check_code.R
files <- c(list.files("R", pattern="[.]R$", full.names=TRUE), list.files("scripts", pattern="[.]R$", full.names=TRUE))
for (f in files) { parse(file=f); message("Parsed: ", f) }
source("R/presentation_helpers.R")
stopifnot(identical(display_rank(c(.800,.800,.700,.600)),c(1L,1L,2L,3L)))
a <- read_baseline()
for (model in c("rk4d","rwak")) for(n in c(50,100,150)) for(metric in c("rate.rselect","rate.Drl","Drl","rate.ksDave","ksDmax")) wide_metric(a,model,n,metric)
if(file.exists("data/Pohang_rainfall.rds")) {
 x <- as.matrix(readRDS("data/Pohang_rainfall.rds"))
 stopifnot(is.numeric(x),identical(dim(x),c(74L,10L)),all(is.finite(x)),all(x>=0),all(x[,-10L]>=x[,-1L]))
}
message("Syntax and presentation input checks passed. No fitting or simulation was performed.")
