args <- commandArgs(TRUE)
out <- args[1]
read <- function(name) read.delim(file.path(out,name),check.names=FALSE)
write <- function(object,name) write.table(object,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE)
env <- strsplit(args[2],",",fixed=TRUE)[[1]]
cov <- strsplit(args[3],",",fixed=TRUE)[[1]]
X <- read("rda_design.tsv")
Y <- as.matrix(read("rda_response.tsv.gz"))
stopifnot(nrow(X)==nrow(Y),all(is.finite(Y)),all(apply(Y,2,sd)>0),!anyDuplicated(X$group))
row.names(X) <- X$group
row.names(Y) <- X$group
fit <- vegan::rda(as.formula(paste("Y ~",paste(env,collapse=" + "),"+ Condition(",
                                  paste(cov,collapse=" + "),")")),data=X,scale=TRUE)
stopifnot(fit$CCA$rank==length(env))
set.seed(as.integer(args[5]))
control <- permute::how(nperm=as.integer(args[4]),blocks=factor(X$block))
draw <- permute::shuffleSet(nrow(X),nset=as.integer(args[4]),control=control)
stopifnot(nrow(draw)>=19,all(apply(draw,1,function(i) all(X$block[i]==X$block))))
g <- anova(fit,model="reduced",permutations=draw)
ax <- anova(fit,model="reduced",by="axis",permutations=draw)
p <- ax[seq_len(fit$CCA$rank),"Pr(>F)"]
q <- p.adjust(p,"BH")
global <- g[1,"Pr(>F)"]
write(data.frame(p=global,pseudo_f=g[1,"F"],permutations=nrow(draw),loci=ncol(Y),groups=nrow(Y),
                 blocked=TRUE,constrained_rank=fit$CCA$rank,scope="conditional_exploratory"),"rda_global.tsv")
write(data.frame(axis=names(fit$CCA$eig),p=p,q=q,eligible=global<.05 & q<.05),"rda_axes.tsv")
for (pair in list(c("bp","rda_environment_arrows.tsv"),c("sites","rda_site_scores.tsv"))) {
  scores <- as.matrix(vegan::scores(fit,display=pair[1],choices=seq_len(fit$CCA$rank),scaling=2))
  write(cbind(data.frame(id=rownames(scores)),scores),pair[2])
}
