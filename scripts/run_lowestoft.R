# Prepare original BODC ZIP using scripts/prepare_lowestoft.py first.
# The original analysis function expects the CSV in the source directory.
f <- "data/Lowestoft_1964_2014_R125.csv"
if(!file.exists(f)) stop("Prepare the BODC data first: ",f)
if(!file.copy(f,"R/Lowestoft_1964_2014_R125.csv",overwrite=TRUE)) stop("Cannot copy data")
source("R/Lowestoft_largeR_analysis.R")
run.lowestoft(path="R",outdir="../results/lowestoft")
