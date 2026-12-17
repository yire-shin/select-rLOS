# Inspect saved summary tables; no simulations run.
a <- rbind(read.csv("reference-results/baseline_n50.csv"),read.csv("reference-results/baseline_n100_n150.csv"))
stopifnot(nrow(a)==225L,all(a$N==200L),!anyDuplicated(a[c("model","n","scenario","method")]))
print(aggregate(rate.rselect~model+n+method,a,mean))
