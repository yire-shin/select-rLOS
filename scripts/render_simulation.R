# Rebuild UV17 heatmaps from archived production summaries, not a new simulation.
source("R/presentation_helpers.R")
a <- read_baseline()
root <- "results/figures"; dir.create(root,recursive=TRUE,showWarnings=FALSE)
for (spec in list(c("rk4d","rate.rselect","fig2_revised"),c("rk4d","rate.Drl","fig3_revised"),c("rk4d","rate.ksDave","fig4_revised"),c("rwak","rate.rselect","fig5_revised"),c("rwak","rate.Drl","fig6_revised"),c("rwak","rate.ksDave","fig7_revised"),c("rk4d","rate.rselect","figS2_n100_revised"),c("rwak","rate.rselect","figS5_n100_revised"))) {
 ns <- if(grepl("_n100",spec[3])) 100 else c(50,150)
 png(file.path(root,paste0(spec[3],".png")),width=if(length(ns)==1) 1600 else 3200,height=if(spec[1]=="rk4d") 1900 else 1400,res=220)
 par(mfrow=c(1,length(ns)),mar=c(1,4,5,1))
 for(n in ns) rank_panel(wide_metric(a,spec[1],n,spec[2]),n)
 dev.off()
}
