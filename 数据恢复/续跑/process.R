args=commandArgs(TRUE)
set.seed(42)
x=as.matrix(read.csv(args[2],row.names=1,check.names=FALSE))
if(args[1]=='CCI'){
library(Seurat)
s=readLines("CCI/R/cc_impute.R")
s=sub("set.seed(NULL)","set.seed(42+i)",s,fixed=TRUE)
s=sub("data_output <- t(sapply(1:dim(data_input)[1], impute_weighted_ave))","data_output <- (data_input %*% t(cm_neighbor))/((data_input!=0) %*% t(cm_neighbor)+1e-6)",s,fixed=TRUE)
eval(parse(text=s))
v=cc_impute(x,num_sampling=5)
}else if(args[1]=='scImpute'){
library(parallel);library(penalized);library(foreach);library(doParallel);library(rsvd);library(kernlab)
for(f in list.files("scImpute/R",full.names=T))source(f)
read.csv=function(...)utils::read.csv(...,check.names=FALSE)
scimpute(args[2],out_dir=paste0(args[3],'/'),Kcluster=5,ncores=1)
v=as.matrix(read.csv(file.path(args[3],'scimpute_count.csv'),row.names=1))
}else{
library(MASS)
for(f in c('Function_GNM','Formula_PNB','param.est.pnb','drop.prob.pnb','prob.dropout'))source(paste0('scDDI/R/',f,'.R'))
v=prob.dropout(input=x,is.count=all(x==floor(x)),offsets=log(colSums(x)),mcore=1)
v[is.na(v)]=0
}
stopifnot(identical(dimnames(v),dimnames(x)),all(is.finite(v)))
writeBin(as.double(v),file.path(args[3],'result'))
