args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
directory <- args[1]
k <- as.integer(strsplit(args[2],",",fixed=TRUE)[[1]])
lib <- Sys.getenv("SV_R_LIBRARY")
if (nzchar(lib)) .libPaths(c(lib,.libPaths()))
g <- as.matrix(read.delim(file.path(directory,"genotype.tsv"), header=FALSE))
x <- scale(as.matrix(read.delim(file.path(directory,"design.tsv"), header=FALSE)))
for (value in k) {
    factors <- LEA::lfmm2(input=g,env=x,K=value,lambda=1e-5,effect.sizes=FALSE)@U
    write.table(factors,file.path(directory,sprintf("LEA_K%d.tsv",value)),
                sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
}
