# Baseline table fragments; all five methods ranked for tables, unlike heatmaps.
source("R/presentation_helpers.R")
a <- read_baseline(); root <- "results/tables"; dir.create(root,recursive=TRUE,showWarnings=FALSE)
metrics <- c("rate.rselect","rate.Drl","Drl","rate.ksDave","ksDmax")
for(model in c("rk4d","rwak")) for(n in c(50,100,150)) {
 rows <- c("% UV17 baseline values from archived summaries; fragments, not complete tables.")
 for(metric in metrics) {
  m <- wide_metric(a,model,n,metric); rows <- c(rows,paste0("% ",metric))
  for(i in seq_len(nrow(m))) {
   ranks <- display_rank(m[i,],higher=!metric %in% c("Drl","ksDmax"))
   rows <- c(rows,paste0(rownames(m)[i]," & ",paste(latex_cell(m[i,],ranks),collapse=" & ")," \\\\"))
  }
 }
 writeLines(rows,file.path(root,paste0(model,"_n",n,".tex")))
}
