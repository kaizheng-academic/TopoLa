# Run from single_cell_clustering/seurat/ with TOPOLA_DATA set to the MAT directory.
dir.create("runs",showWarnings=FALSE)
for (script in c("baseline.R","enhanced.R")) {
  rc <- system2(file.path(R.home("bin"),"Rscript"), c("--vanilla",script))
  if (rc != 0) stop("Failed to run ",script)
}
a <- read.csv("runs/baseline/Baseline_Report.csv")
b <- read.csv("runs/enhanced/TopoLa_Global_Report.csv")
cfg <- read.csv("settings.csv")
z <- merge(a,b,by="Dataset",suffixes=c("_baseline","_TopoLa"))
stopifnot(nrow(z)==nrow(a), !anyDuplicated(z$Dataset))
z$dataset <- cfg$dataset[match(z$Dataset,cfg$file_id)]
stopifnot(!anyNA(z$dataset))
result <- z[,c("dataset","ARI_baseline","ARI_TopoLa","NMI_baseline","NMI_TopoLa")]
write.csv(result,"runs/Result.csv",row.names=FALSE)
print(result)
