# Export the three archived IRIS composition matrices in their stored order.
dir.create("runs", showWarnings=FALSE)
files <- list.files("Data",pattern="MatrixCombined[.]Rdata$",full.names=TRUE,ignore.case=TRUE)
if (!length(files)) stop("Extract the IRIS MatrixCombined files under Data/")
for (file in files) {
  e <- new.env()
  load(file,envir=e)
  for (s in unique(e$MatrixCombined$Slice)) {
    spots <- e$MatrixCombined[e$MatrixCombined$Slice==s,]
    x <- as.matrix(spots[,e$CommonCellTypes])
    stopifnot(ncol(x)==44,ncol(e$centers_old)==44,diff(range(x))>0)
    x <- (x-min(x))/diff(range(x))
    write.csv(data.frame(x=spots$x,y=spots$y,x,check.names=FALSE),
              file.path("runs",paste0(s,"_profiles.csv")),row.names=FALSE)
    write.csv(e$centers_old,file.path("runs",paste0(s,"_centers.csv")),row.names=FALSE)
  }
}
