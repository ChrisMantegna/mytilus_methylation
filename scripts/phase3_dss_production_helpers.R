# 07.03c only; source after existing validation and hierarchical helpers.
# Preserve the calibrated DSS term test, not a custom Wald reference.
fit_site_batch <- function(q, site) {
 x <- get_matrices(q); M <- x$m; N <- x$d
 ans <- copy(q[,.(chr,start,end,strand)])
 ans[,`:=`(p=1,stat=NA_real_,phi=NA_real_,status='invariant_boundary')]
 design <- data.frame(site=site); rownames(design)<-paste0('s',seq_along(site))
 Xsite <- model.matrix(~site,data.frame(site=factor(levels(site),levels=levels(site))))
 pred <- matrix(NA_real_,nrow(q),6)
 invariant <- rowSums(M,na.rm=TRUE)==0 | rowSums(N-M,na.rm=TRUE)==0
 pred[invariant,] <- ifelse(rowSums(M[invariant,,drop=FALSE],na.rm=TRUE)==0,0,100)
 j <- which(!invariant)
 if(length(j)) {
  mm<-M[j,,drop=FALSE]; nn<-N[j,,drop=FALSE]; mm[is.na(mm)]<-0; nn[is.na(nn)]<-0
  colnames(mm)<-colnames(nn)<-rownames(design)
  bs<-bsseq::BSseq(chr=rep('pilot_row',length(j)),pos=seq_along(j),M=mm,Cov=nn,sampleNames=rownames(design))
  stopifnot(identical(as.character(colnames(bs)),rownames(design)))
  fit<-DSS::DMLfit.multiFactor(bs,design=design,formula=~site,smoothing=FALSE)
  res<-DSS::DMLtest.multiFactor(fit,term='site')
  stopifnot(!anyDuplicated(res$pos),all(res$pos %in% seq_along(j)),all(c('stat','pvals') %in% names(res)))
  ans[j,`:=`(p=NA_real_,status='missing_or_nonfinite')]
  k<-j[res$pos]; good<-is.finite(res$pvals)&res$pvals>=0&res$pvals<=1
  ans[k,`:=`(p=ifelse(good,res$pvals,NA_real_),stat=res$stat,status=ifelse(good,'ok','missing_or_nonfinite'))]
  beta<-fit$fit$beta; stopifnot(is.matrix(beta),nrow(beta)==length(j),ncol(beta)==6L)
  eta<-beta%*%t(Xsite); eta[abs(eta)>pi/2]<-NA_real_; pred[j,]<-100*(sin(eta)+1)/2
  if(length(fit$fit$phi)==length(j)) ans[j,phi:=as.numeric(fit$fit$phi)]
 }
 # Calculate descriptive methylation metrics for each site
 for (i in seq_along(levels(site))) {
   
   # Identify individuals belonging to the current site
   k <- which(site == levels(site)[i])
   
   # Preserve matrix dimensions
   site_depth <- N[, k, drop = FALSE]
   site_methylated <- M[, k, drop = FALSE]
   
   # Calculate individual methylation percentages
   site_pct <- 100 * site_methylated / site_depth
   
   # Verify dimensions and representation
   stopifnot(
     is.matrix(site_depth),
     is.matrix(site_methylated),
     is.matrix(site_pct),
     identical(dim(site_depth), dim(site_pct)),
     nrow(site_pct) == nrow(ans),
     all(rowSums(!is.na(site_depth)) >= 3L)
   )
   
   # Calculate metrics outside data.table evaluation
   site_n <- rowSums(!is.na(site_depth))
   
   site_coverage <- rowSums(
     site_depth,
     na.rm = TRUE
   )
   
   site_mean <- rowMeans(
     site_pct,
     na.rm = TRUE
   )
   
   site_weighted <- 100 *
     rowSums(site_methylated, na.rm = TRUE) /
     site_coverage
   
   site_sd <- apply(
     site_pct,
     1,
     sd,
     na.rm = TRUE
   )
   
   site_range <- apply(
     site_pct,
     1,
     function(v) diff(range(v, na.rm = TRUE))
   )
   
   # Assign calculated metrics directly
   data.table::set(
     ans, j = paste0("S", i, "_n"),
     value = site_n
   )
   
   data.table::set(
     ans, j = paste0("S", i, "_coverage"),
     value = site_coverage
   )
   
   data.table::set(
     ans, j = paste0("S", i, "_mean_pp"),
     value = site_mean
   )
   
   data.table::set(
     ans, j = paste0("S", i, "_weighted_pp"),
     value = site_weighted
   )
   
   data.table::set(
     ans, j = paste0("S", i, "_sd_pp"),
     value = site_sd
   )
   
   data.table::set(
     ans, j = paste0("S", i, "_range_pp"),
     value = site_range
   )
   
   data.table::set(
     ans, j = paste0("S", i, "_fitted_pp"),
     value = pred[, i]
   )
 }
 a<-as.matrix(ans[,paste0('S',1:6,'_mean_pp'),with=FALSE]); ans[,observed_range_pp:=apply(a,1,function(v)diff(range(v)))]
 ans[,fitted_range_pp:=apply(pred,1,function(v)if(all(is.finite(v)))diff(range(v)) else NA_real_)]
 ans
}
# Same column schema and eligibility rules as scan_panel.
parse_site_chunk <- function(lines, u) {
 idx<-as.integer(slot(u,'coverage.index')); ci<-as.integer(slot(u,'numCs.index')); ti<-as.integer(slot(u,'numTs.index'))
 stopifnot(identical(idx,seq(5L,74L,3L)),identical(ci,idx+1L),identical(ti,idx+2L))
 z<-fread(text=paste(lines,collapse='\n'),sep='\t',header=FALSE,na.strings=c('NA','NaN','.'),nThread=1L)
 stopifnot(ncol(z)==76L,nrow(z)==length(lines))
 d<-as.matrix(z[,idx,with=FALSE]); m<-as.matrix(z[,ci,with=FALSE]); t<-as.matrix(z[,ti,with=FALSE]); obs<-!is.na(d)&d>0
 stopifnot(all(is.na(d)|(is.finite(d)&d>=0)),all(d[obs]>=5),all(d[obs]==floor(d[obs])),all(is.finite(m[obs])),all(is.finite(t[obs])),all(m[obs]>=0&t[obs]>=0),all(m[obs]==floor(m[obs])&t[obs]==floor(t[obs])),all(m[obs]+t[obs]==d[obs]))
 stopifnot(all(rowSums(obs[,metadata$treatment==0,drop=FALSE])>=1),all(rowSums(obs[,metadata$treatment==1,drop=FALSE])>=1))
 keep<-which(Reduce(`&`,lapply(site_indices,function(j)rowSums(obs[,j,drop=FALSE])>=3)))
 d[!obs]<-NA_real_;m[!obs]<-NA_real_
 q<-data.table(chr=z[[1]][keep],start=z[[2]][keep],end=z[[3]][keep],strand=z[[4]][keep])
 q<-cbind(q,as.data.table(d[keep,,drop=FALSE]),as.data.table(m[keep,,drop=FALSE]));setnames(q,c('chr','start','end','strand',paste0('d',1:24),paste0('m',1:24)))
 q
}
write_new_rds <- function(x,path) {
 stopifnot(!file.exists(path)); tmp<-tempfile(tmpdir=dirname(path)); on.exit(unlink(tmp)); saveRDS(x,tmp);stopifnot(file.rename(tmp,path))
}
