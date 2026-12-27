library(data.table)
setDTthreads(1)
dir.create('output',showWarnings=FALSE)
read=function(k)fread(paste0('input/',k,'.tsv'),sep='\t',quote='')
h=fread('input/human_map.tsv',header=FALSE,quote='',sep='\t')[V3=='protein_coding']
mods=read('modules');genes=split(mods$symbol,factor(mods$module,levels=unique(mods$module)))
ann=read('annotation')
loadset=function(k){
 x=read(k);y=as.matrix(x[,-1]);rownames(y)=x$id
 t=ann[match(colnames(y),gsm),title]
 if(k=='mouse'){
  ok=startsWith(t,'Young')
  stage=ifelse(grepl('Reloading',t),'R',ifelse(grepl('Unloading',t),'D','B'))
  id=sub('.*Number ([0-9]+) .*','\\1',t)
 }else{
  ok=rep(TRUE,length(t));st=tstrsplit(t,',');id=st[[3]];stage=c(Baseline='B',Atrophy='D',Recovery='R')[st[[2]]]
 }
 lapply(split(which(ok),stage[ok]),function(i)y[,i[order(id[i])],drop=FALSE])
}
z=list(adult=loadset('mouse'),long=loadset('long'))
common=function(...)Reduce(intersect,lapply(list(...),function(a)rownames(a$B)))
subsetg=function(a,g)lapply(a,function(x)x[g,,drop=F])
effects=function(a){
 b=rowMeans(a$B);d=rowMeans(a$D)
 list(A=d-b,C=if(!is.null(a$R))rowMeans(a$R)-d else NULL)
}
draw=function(a,paired=FALSE){
 ix=function(n)sample.int(n,n,replace=T)
 id=if(paired)ix(ncol(a$B))
 lapply(a,function(x)x[,if(paired)id else ix(ncol(x)),drop=F])
}
rho=function(x,y)cor(rank(x),rank(y))
delta=function(a,b,i){y=rank(b$C[i]);cor(rank(a$C[i]),y)-cor(rank(-a$A[i]),y)}
g=common(z$adult,z$long)
ids=h[V1%in%g]
sym=ids$V2[match(g,ids$V1)]
ix=lapply(names(genes),function(nm)which(sym%in%mods[module==nm,symbol]&!duplicated(sym)&!duplicated(sym,fromLast=T)))
names(ix)=names(genes)
base=subsetg(z$adult,g);human=subsetg(z$long,g)
run=function(j){
 if(j)set.seed(224900+j)
 ma=effects(if(j)draw(base) else base)
 hu=effects(if(j)draw(human,TRUE) else human)
 unlist(lapply(ix,function(i){
  if(length(i)<30)return(c(NA_real_,NA_real_))
  d=delta(ma,hu,i)
  c(d,d-delta(ma,hu,-i))
 }))
}
pt=run(0);print(lengths(ix));print(pt)
bt=do.call(rbind,parallel::mclapply(1:5000,run,mc.cores=4,mc.set.seed=FALSE))
stopifnot(nrow(bt)==5000)
p=sapply(seq_along(pt),function(i)if(is.na(pt[i]))NA_real_ else (1+sum(abs(bt[,i]-pt[i])>=abs(pt[i])))/5001)
i=seq(1,24,2)
sumr=data.table(module=names(genes),n=lengths(ix),delta=pt[i],gap=pt[i+1],p_delta=p[i],p_gap=p[i+1],q_delta=p.adjust(p[i],"BH",n=12),q_gap=p.adjust(p[i+1],"BH",n=12))
print(sumr[,.(module,n,delta,q_delta,q_gap)])
fwrite(sumr,'output/S10_mapping.tsv',sep='\t')
