args=commandArgs(TRUE)
set.seed(42)
x=as.matrix(read.csv(args[2],row.names=1,check.names=FALSE))
if(args[1]=='ALRA'){
  source('ALRA/R/alra.R')
  v=t(alra(t(x))$A_norm_rank_k_cor_sc)
  stopifnot(identical(dim(v),dim(x)),identical(rownames(v),rownames(x)))
  if(is.null(colnames(v))) colnames(v)=colnames(x)
}else if(args[1]=='DrImpute'){
  library(DrImpute)
  # Local functions only, leaving the installed package unchanged.
  e=new.env(parent=asNamespace("DrImpute"))
  for(n in c("DrImpute","estimate.expression","kmeans2")){
    fn=get(n,asNamespace("DrImpute"))
    environment(fn)=e
    e[[n]]=fn
  }
  e$kmeans=function(x, centers, iter.max, nstart){
    stopifnot(nstart==1000)
    stats::kmeans(x, centers=centers, iter.max=iter.max, nstart=10)
  }
  v=e$DrImpute(x,mc.cores=1)
}else stop('Unknown method')
stopifnot(identical(dimnames(v),dimnames(x)),all(is.finite(v)))
writeBin(as.double(v),file.path(args[3],'result'))
