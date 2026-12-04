# 07.05d only. Source after existing validated helpers.
mask_d <- function(N) as.integer((!is.na(N)) %*% 2^(0:23))
fit_dss_d <- function(M,N,site,mincov=5L) {
 stopifnot(identical(dim(M),dim(N)),ncol(N)==length(site),all(is.na(M)==is.na(N)),all(N[!is.na(N)]>=mincov),all(M[!is.na(M)]>=0 & M[!is.na(M)]<=N[!is.na(N)]))
 inv<-rowSums(M,na.rm=TRUE)==0 | rowSums(N-M,na.rm=TRUE)==0
 p<-rep(NA_real_,nrow(N));p[inv]<-1; j<-which(!inv)
 if(length(j)) {
  mm<-M[j,,drop=FALSE];nn<-N[j,,drop=FALSE];mm[is.na(mm)]<-0;nn[is.na(nn)]<-0
  design<-data.frame(site=site);rownames(design)<-paste0('s',seq_along(site));colnames(mm)<-colnames(nn)<-rownames(design)
  bs<-bsseq::BSseq(chr=rep('pilot_row',length(j)),pos=seq_along(j),M=mm,Cov=nn,sampleNames=rownames(design))
  stopifnot(identical(as.character(colnames(bs)),rownames(design)))
  f<-DSS::DMLfit.multiFactor(bs,design=design,formula=~site,smoothing=FALSE)
  z<-DSS::DMLtest.multiFactor(f,term='site');stopifnot(!anyDuplicated(z$pos),all(z$pos %in% seq_along(j)), 'pvals' %in% names(z))
  p[j[z$pos]]<-z$pvals
 }
 p[!is.finite(p)|p<0|p>1]<-NA_real_
 data.table(p=p,status=ifelse(inv,'invariant_boundary',ifelse(is.finite(p),'ok','missing_or_nonfinite')))
}
fit_edge_mask_d <- function(M,N,site) {
 stopifnot(length(unique(mask_d(N)))==1L,all(is.na(M)==is.na(N)))
 obs<-!is.na(N[1,]);M<-M[,obs,drop=FALSE];N<-N[,obs,drop=FALSE];s<-factor(site[obs],levels=levels(site));k<-length(s)
 stopifnot(all(table(s)>=3),!anyNA(N),all(N>=5))
 inv<-rowSums(M)==0|rowSums(N-M)==0;j<-which(!inv);p<-rep(NA_real_,nrow(N));p[inv]<-1
 if(length(j)<100L)return(data.table(p=p,status=ifelse(inv,'invariant_boundary','insufficient_moderation_family')))
 X<-model.matrix(~s);dx<-edgeR::modelMatrixMeth(X);stopifnot(ncol(dx)==k+6L,qr(dx)$rank==k+6L)
 counts<-matrix(0,length(j),2*k);counts[,seq(1,2*k,2)]<-M[j,,drop=FALSE];counts[,seq(2,2*k,2)]<-N[j,,drop=FALSE]-M[j,,drop=FALSE]
 y<-edgeR::DGEList(counts=counts,lib.size=rep(1,2*k));y<-edgeR::estimateDisp(y,dx,robust=TRUE);f<-edgeR::glmQLFit(y,dx,robust=TRUE)
 z<-edgeR::glmQLFTest(f,coef=(k+2L):(k+6L));stopifnot(nrow(z$table)==length(j));p[j]<-z$table$PValue
 p[!is.finite(p)|p<0|p>1]<-NA_real_;data.table(p=p,status=ifelse(inv,'invariant_boundary',ifelse(is.finite(p),'ok','missing_or_nonfinite')))
}
# Conservative gate: descriptive error rates, not proof of genome-wide calibration.
# BH family includes all eligible simulated records, even failed fits.
cal_summary_d <- function(z) {
 z[,q:=p.adjust(p,'BH',n=.N),by=.(experiment,model,batch)]
 null<-z[effect_pp==0, .(n=.N,failed=sum(!is.finite(p)),p05=sum(p<=.05,na.rm=TRUE),p01=sum(p<=.01,na.rm=TRUE),p001=sum(p<=.001,na.rm=TRUE)),by=.(experiment,model,center,rho)]
 null[,`:=`(rate05=p05/n,rate01=p01/n,rate001=p001/n)]
 # Exact binomial tail is diagnostic under simulated independent draws; across-locus
 # moderation creates dependence, so flags are not formal calibration tests.
 null[,flag:=p05>qbinom(.99,n,.05)|p01>qbinom(.99,n,.01)|p001>qbinom(.99,n,.001)]
 mix<-rbindlist(lapply(c(.01,.05),function(t)z[,.(threshold=t,n=.N,failed=sum(!is.finite(p)),false=sum(q<=t & effect_pp==0,na.rm=TRUE),true=sum(q<=t & effect_pp>0,na.rm=TRUE),alternatives=sum(effect_pp>0)),by=.(experiment,model,batch)]))
 mix[,`:=`(FDP=false/pmax(1,false+true),detection=true/alternatives)]
 power<-z[effect_pp>0,.(n=.N,failed=sum(!is.finite(p)),nominal01=sum(p<=.01,na.rm=TRUE)/.N,BH05=sum(q<=.05,na.rm=TRUE)/.N),by=.(experiment,model,center,rho,effect_pp,pattern)]
 list(null=null,mix=mix,power=power)
}
