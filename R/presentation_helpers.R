# New presentation helpers. No model fitting or simulation performed here.
methods_uv16 <- c("surv","med_r","alt_surv","alt_med_r","true_model")
labels_uv16 <- c("Surv","r-Med","Alt Surv","Alt r-Med","Benchmark")
read_baseline <- function() {
 a <- rbind(read.csv("reference-results/baseline_n50.csv"),read.csv("reference-results/baseline_n100_n150.csv"))
 stopifnot(nrow(a)==225L, all(a$N==200L), !anyDuplicated(a[c("model","n","scenario","method")]))
 a
}
wide_metric <- function(a,model,n,metric) {
 z <- a[a$model==model & a$n==n,]; ids <- sort(unique(z$scenario))
 stopifnot(length(ids)==if(model=="rk4d") 9L else 6L)
 m <- sapply(methods_uv16,function(k) { w <- z[z$method==k,]; w[[metric]][match(ids,w$scenario)] })
 stopifnot(all(is.finite(m))); rownames(m) <- ids; colnames(m) <- labels_uv16; m
}
display_rank <- function(x,higher=TRUE,digits=3) {
 x <- as.numeric(sprintf(paste0("%.",digits,"f"),x)); u <- sort(unique(x[is.finite(x)]),decreasing=higher)
 match(x,u)
}
rank_panel <- function(m,n) {
 nr <- nrow(m); cols <- c("#FDE725","#5DC863","#21918C","#3B528B")
 plot.new(); plot.window(xlim=c(.5,5.5),ylim=c(.5,nr+.5),xaxs="i",yaxs="i")
 for(i in seq_len(nr)) {
  ranks <- display_rank(m[i,1:4]); y <- nr-i+1
  for(j in 1:5) {
   fill <- if(j==5) "grey82" else cols[ranks[j]]
   rect(j-.5,y-.5,j+.5,y+.5,col=fill,border="white",lwd=2)
   text(j,y,sprintf("%.3f",m[i,j]),col=if(j==5 || ranks[j]<=2) "black" else "white",font=2,cex=.88)
  }
 }
 axis(2,at=nr:1,labels=rownames(m),las=1,tick=FALSE); axis(3,at=1:5,labels=colnames(m),tick=FALSE,cex.axis=.77)
 title(main=paste("n =",n),line=3); mtext("Scenario",2,line=2)
}
latex_cell <- function(x,rank) {
 s <- sprintf("%.3f",x); ifelse(rank==1,paste0("\\textbf{",s,"}"),ifelse(rank==2,paste0("\\underline{",s,"}"),s))
}
