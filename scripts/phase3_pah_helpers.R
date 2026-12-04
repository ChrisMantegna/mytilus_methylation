# Pure matrix calculations; all measurements in percentage points.
permutation_effects <- function(x, permutations=combn(6,3)) {
 stopifnot(is.matrix(x),ncol(x)==6L,all(is.finite(x)))
 vapply(seq_len(ncol(permutations)),function(k){j<-permutations[,k];rowMeans(x[,j,drop=FALSE])-rowMeans(x[,-j,drop=FALSE])},numeric(nrow(x))) |>
  matrix(nrow=nrow(x),ncol=ncol(permutations))
}
pah_metrics <- function(x, high, tol=1e-10) {
 stopifnot(is.matrix(x),ncol(x)==6L,nrow(x)>0,length(high)==3L,!anyDuplicated(high),all(high %in% 1:6),all(is.finite(x)),all(x>=0&x<=100))
 low <- setdiff(1:6,high); h<-x[,high,drop=FALSE];l<-x[,low,drop=FALSE]
 hm<-rowMeans(h);lm<-rowMeans(l);delta<-hm-lm
 # All 20 labelled allocations, including actual and its complement; ties included.
 d<-permutation_effects(x);p_abs<-rowMeans(abs(d)>=abs(delta)-tol)
 # Cross-class pairs are descriptive, not nine independent replicates.
 pair<-do.call(cbind,lapply(high,function(i)do.call(cbind,lapply(low,function(j)x[,i]-x[,j]))))
 pair<-matrix(pair,nrow=nrow(x),ncol=9)
 sign_full<-ifelse(abs(delta)<=tol,0,sign(delta))
 # A positive separation margin means every high site exceeds every low site,
 # or vice versa according to the direction of the full contrast.
 margin<-ifelse(sign_full>0,apply(pair,1,min),ifelse(sign_full<0,-apply(pair,1,max),0))
 loo<-do.call(cbind,lapply(1:6,function(i)rowMeans(x[,setdiff(high,i),drop=FALSE])-rowMeans(x[,setdiff(low,i),drop=FALSE])))
 loo<-matrix(loo,nrow=nrow(x),ncol=6)
 stable<-sign_full!=0 & rowSums(loo*sign_full>tol)==6
 ans<-data.table::data.table(high_mean_pp=hm,low_mean_pp=lm,delta_pp=delta,
   high_site_sd_pp=apply(h,1,sd),low_site_sd_pp=apply(l,1,sd),
   site_range_pp=apply(x,1,max)-apply(x,1,min),
   separation_margin_pp=margin,strict_separation=margin>tol,
   cross_pairs_positive=rowSums(pair>tol),cross_pairs_negative=rowSums(pair< -tol),
   cross_pairs_tied=rowSums(abs(pair)<=tol),permutation_p_abs=p_abs,
   loo_min_abs_pp=apply(abs(loo),1,min),loo_max_abs_pp=apply(abs(loo),1,max),
   loo_max_shift_pp=apply(abs(loo-delta),1,max),loo_direction_stable=stable)
 for(i in 1:6)data.table::set(ans,j=paste0('omit_S',i,'_delta_pp'),value=loo[,i])
 ans
}
