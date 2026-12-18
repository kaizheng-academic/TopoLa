suppressPackageStartupMessages(library(mclust))
args=commandArgs(TRUE)
dd=args[1];K=as.integer(args[2]);s=as.integer(args[3])
rd=function(p){
 f=file(file.path(dd,p),'rb');on.exit(close(f))
 d=readBin(f,"integer",2,endian="little")
 matrix(readBin(f,"numeric",prod(d),endian="little"),nrow=d[1],byrow=TRUE)
}
saveMat=function(x,nm) writeBin(as.numeric(t(as.matrix(x))),file.path(dd,nm),endian='little')
A=rd('i.bin');origin=rd('c.bin')
for(s in as.integer(args[-(1:2)])){
  C=origin
set.seed(s)
km=try(suppressWarnings(kmeans(A,C,nstart=2,iter.max=10)),silent=TRUE)
fallback=inherits(km,'try-error')
if(fallback){
   set.seed(s)
   pos=sample.int(nrow(A),K)
   C=A[pos,,drop=FALSE]
   set.seed(s)
   km=suppressWarnings(kmeans(A,K,nstart=1,iter.max=10))
   replay=suppressWarnings(kmeans(A,C,nstart=1,iter.max=10))
   stopifnot(all(replay$cluster==km$cluster))
}
stopifnot(nrow(C)==K, nrow(km$centers)==K)
saveMat(C,paste0(s,'_C')); saveMat(km$cluster-1,paste0(s,'_y'))
cat('iris fallback',fallback,'iter',km$iter,'\n')

}
