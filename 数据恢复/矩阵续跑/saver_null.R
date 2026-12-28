args=commandArgs(TRUE)
library(foreach)
registerDoSEQ()
for(f in list.files("SAVER/R", pattern="[.]R$", full.names=TRUE)){
  src=readLines(f,warn=FALSE)
  # Functions are sourced locally, no worker package import in sequential mode.
  src=gsub('.packages = "SAVER",', '', src, fixed=TRUE)
  eval(parse(text=src))
}
set.seed(42)
x=as.matrix(read.csv(args[1],row.names=1,check.names=FALSE))
v=saver(x, null.model=TRUE, ncores=1, estimates.only=TRUE)
stopifnot(identical(dimnames(v),dimnames(x)),all(is.finite(v)),sd(as.numeric(v))>0)
writeBin(as.double(v),file.path(args[2],'result'))
