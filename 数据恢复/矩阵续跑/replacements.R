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
  v=DrImpute(x,mc.cores=1)
}else stop('Unknown method')
stopifnot(identical(dimnames(v),dimnames(x)),all(is.finite(v)))
writeBin(as.double(v),file.path(args[3],'result'))
