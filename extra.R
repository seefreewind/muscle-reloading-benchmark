library(data.table)
setDTthreads(1)
dir.create('output',showWarnings=FALSE)
invisible(list2env(readRDS('input/extra.rds'),envir=.GlobalEnv))
out=function(x,name)fwrite(x,paste0("output/",name,".tsv"),sep="\t")
s=sim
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
setnames(s,c("scenario","scale","trial","truth","estimate","splitD","low","high"))
res=s[,{
 target=mean(estimate[trial<0]);k=trial>=0;l=low[k];u=high[k];v=estimate[k]
 p=list(percentile=l<=target&target<=u,basic=2*v-u<=target&target<=2*v-l,latent=l<=truth[1]&truth[1]<=u)
 w=function(b){n=length(b);z=qnorm(.975);q=mean(b);c(q,(q+z*z/2/n+c(-1,1)*z*sqrt(q*(1-q)/n+z*z/(4*n*n)))/(1+z*z/n))}
 vals=unlist(lapply(p,w))
 as.list(c(target=target,truth=truth[1],shared_diff=mean(estimate-splitD),setNames(vals,paste(rep(names(p),each=3),c("proportion","low","high"),sep="_"))))
},by=.(scenario,scale)]
out(res,"S1_calibration");print(res)
a=z$adult
d=rbindlist(lapply(c("long","early"),function(k){
 g=if(k=="long")common(a,z$long) else common(a,z$long,z$early)
 m=effects(subsetg(a,g));y=effects(subsetg(z[[k]],g))$C
 w=(0:10)/10
 data.table(cohort=k,N=length(g),weight=w,rho=sapply(w,function(j)rho((1-j)*rank(-m$A)+j*rank(m$C),y)))
}))
out(d,"S2_weights")
g=common(a,z$long)
x=effects(subsetg(a,g));y=effects(subsetg(z$long,g))$C
delta=function(ix)rho(x$C[ix],y[ix])-rho(-x$A[ix],y[ix])
m=rbindlist(lapply(seq_along(genes),function(i){
 ix=g%in%genes[[i]]
 d=delta(ix)
 v=b[,paste0('module',i)]
 h=if(sum(ix)>=30)d-delta(!ix) else NA_real_
 u=if(sum(ix)>=30)b[,paste0('gap',i)] else rep(NA_real_,5000)
 data.table(module=names(genes)[i],n=sum(ix),delta=d,low=quantile(v,.025),high=quantile(v,.975),gap=h,gap_low=quantile(u,.025,na.rm=T),gap_high=quantile(u,.975,na.rm=T),p=(1+sum(abs(u-h)>=abs(h)))/5001,within_p=if(sum(ix)>=30)(1+sum(abs(v-d)>=abs(d)))/5001 else NA_real_)
}))
m[,q:=p.adjust(p,'BH',n=12)]
m[,within_q:=p.adjust(within_p,'BH',n=12)]
out(m,'S3_modules')
