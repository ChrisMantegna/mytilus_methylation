# 07.03b only. No modification of existing helpers/checkpoints.
# Batch models use artificial row IDs solely for lossless mapping; smoothing is off.
fit_batch <- function(M,N,site,ids,method) {
 stopifnot(is.matrix(M),is.matrix(N),identical(dim(M),dim(N)),ncol(N)==length(site),length(ids)==nrow(N),!anyDuplicated(ids),all(is.na(M)==is.na(N)))
 stopifnot(all(N[!is.na(N)]>=5),all(M[!is.na(M)]>=0),all(M[!is.na(M)]<=N[!is.na(N)]))
 ans <- data.table(id=ids,model=method,p=NA_real_,status='not_tested',fitted_contrast_pp=NA_real_,fitted_range_pp=NA_real_)
 complete <- rowSums(is.na(N))==0
 eligible <- if(method=='edgeR_QL_R4') complete else rep(TRUE,nrow(N))
 ans[!eligible,status:='not_supported_missing']
 invariant <- rowSums(M,na.rm=TRUE)==0 | rowSums(N-M,na.rm=TRUE)==0
 ans[eligible & invariant,`:=`(p=1,status='invariant_boundary',fitted_contrast_pp=0,fitted_range_pp=0)]
 j <- which(eligible & !invariant); if(!length(j)) return(ans)
 mm <- M[j,,drop=FALSE]; nn <- N[j,,drop=FALSE]
 design <- data.frame(site=site); rownames(design) <- paste0('s',seq_along(site))
 X <- model.matrix(~site,design); stopifnot(ncol(X)==6L)
 Xsite <- model.matrix(~site,data.frame(site=factor(levels(site),levels=levels(site))))
 t0 <- proc.time()[3]; warns <- character()
 result <- tryCatch(withCallingHandlers({
  if(method=='DSS_general') {
   # Zero total coverage is absence, not a 0% methylation observation.
   mm[is.na(mm)] <- 0; nn[is.na(nn)] <- 0
   colnames(mm) <- colnames(nn) <- rownames(design)
   bs <- bsseq::BSseq(chr=rep('pilot_row',length(j)),pos=seq_along(j),M=mm,Cov=nn,sampleNames=rownames(design))
   stopifnot(identical(as.character(colnames(bs)),rownames(design)))
   fit <- DSS::DMLfit.multiFactor(bs,design=design,formula=~site,smoothing=FALSE)
   res <- DSS::DMLtest.multiFactor(fit,term='site')
   stopifnot(all(c('pos','pvals') %in% names(res)),!anyDuplicated(res$pos),all(res$pos %in% seq_along(j)))
   pp <- rep(NA_real_,length(j)); pp[res$pos] <- res$pvals
   # Coefficients are on arcsine scale; invert only predictions within domain.
   beta <- fit$fit$beta
   stopifnot(is.matrix(beta),nrow(beta)==length(j),ncol(beta)==6L)
   eta <- beta %*% t(Xsite); eta[abs(eta)>pi/2] <- NA_real_
   pred <- (sin(eta)+1)/2
  } else if(method=='edgeR_QL_R4') {
   stopifnot(!anyNA(mm),nrow(mm)>=20L)
   counts <- matrix(0,nrow(mm),2*ncol(mm)); counts[,seq(1,ncol(counts),2)] <- mm; counts[,seq(2,ncol(counts),2)] <- nn-mm
   dx <- edgeR::modelMatrixMeth(X)
   stopifnot(nrow(dx)==ncol(counts),ncol(dx)==ncol(mm)+6L,qr(dx)$rank==ncol(dx))
   # Equal offsets: paired sample terms account for total coverage, no TMM.
   obj <- edgeR::DGEList(counts=counts,lib.size=rep(1,ncol(counts)))
   obj <- edgeR::estimateDisp(obj,dx,robust=TRUE)
   fit <- edgeR::glmQLFit(obj,dx,robust=TRUE)
   res <- edgeR::glmQLFTest(fit,coef=(ncol(mm)+2L):(ncol(mm)+6L))
   pp <- res$table$PValue
   pred <- plogis(fit$coefficients[,(ncol(mm)+1L):(ncol(mm)+6L),drop=FALSE] %*% t(Xsite))
  } else stop('unknown method')
  stopifnot(length(pp)==length(j),nrow(pred)==length(j),ncol(pred)==6L)
  list(p=pp,pred=pred)
 },warning=function(w){warns <<- c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
 elapsed <- unname(proc.time()[3]-t0)
 if(inherits(result,'error')) ans[j,status:=paste('batch_failure:',conditionMessage(result))] else {
  pp <- result$p; pp[!is.finite(pp)|pp<0|pp>1] <- NA_real_
  ans[j,`:=`(p=pp,status=ifelse(is.na(pp),'nonfinite_or_missing','ok'),fitted_contrast_pp=100*(rowMeans(result$pred[,4:6,drop=FALSE])-rowMeans(result$pred[,1:3,drop=FALSE])),fitted_range_pp=100*apply(result$pred,1,function(v)diff(range(v))))]
 }
 ans[,`:=`(batch_seconds=elapsed,batch_warnings=paste(unique(warns),collapse=' | '))]; ans
}
# Simulation uses actual coverage templates; no site-level PAH inference.
make_sim <- function(N,site,representation,replicate_id,nnull,nalt) {
 grid <- CJ(center=c(.05,.2,.5,.8,.95),rho=c(0,.05,.2),effect_pp=c(0,25,55),pattern=c('coordinated','single_site'))
 grid <- grid[(effect_pp==0 & pattern=='coordinated') | (effect_pp>0 & center-effect_pp/200>0 & center+effect_pp/200<1)]
 g <- grid[rep(seq_len(nrow(grid)),ifelse(grid$effect_pp==0,nnull,nalt))]
 g[,`:=`(batch=replicate_id,representation=representation,id=seq_len(.N))]
 pool <- if(representation=='R4') which(rowSums(is.na(N))==0) else which(rowSums(is.na(N))>0)
 stopifnot(length(pool)>0); g[,template_row:=sample(pool,.N,replace=TRUE)]
 D <- N[g$template_row,,drop=FALSE]; Y <- D*NA_real_
 for(i in seq_len(nrow(g))) {
  a <- g[i]; mu <- rep(a$center,length(site));
  if(a$effect_pp>0) {
   mu <- if(a$pattern=='coordinated') a$center+ifelse(as.integer(site)<=3,-1,1)*a$effect_pp/200 else a$center+ifelse(as.integer(site)==6,1,-1)*a$effect_pp/200
  }
  q <- mu; if(a$rho>0) {k <- (1-a$rho)/a$rho;q <- rbeta(length(mu),mu*k,(1-mu)*k)}
  ok <- !is.na(D[i,]); Y[i,ok] <- rbinom(sum(ok),D[i,ok],q[ok])
 }
 g[,true_contrast_pp:=ifelse(pattern=='single_site',effect_pp/3,effect_pp)]
 list(M=Y,N=D,truth=g)
}
legacy_batch <- function(M,N,site,ids) {
 rbindlist(lapply(seq_along(ids),function(i){z<-fit_all(M[i,],N[i,],site);z[,.(id=ids[i],model,p,status,fitted_contrast_pp=contrast_pp,fitted_range_pp,batch_seconds=seconds,batch_warnings=warnings)]}))
}
# Targeted parametric bootstrap of legacy BB statistic, represented by monotone p-value.
# Fitted null uses same bounds and multistart as original helper. Failed draws invalidate result.
bootstrap_one <- function(y,d,site,B) {
 ok <- !is.na(d); y0 <- y[ok]; d0 <- d[ok]
 p0 <- fit_all(y,d,site)[model=='beta_binomial',p]
 if(!is.finite(p0)) return(data.table(p_asym=p0,p_boot=NA_real_,valid=0L,status='observed_failure'))
 if(all(y0==0)||all(y0==d0)) return(data.table(p_asym=1,p_boot=1,valid=B,status='invariant_boundary'))
 fn <- function(v){mu<-plogis(v[1]);rho<-plogis(v[2]);k<-(1-rho)/rho;-sum(lchoose(d0,y0)+lbeta(y0+mu*k,d0-y0+(1-mu)*k)-lbeta(mu*k,(1-mu)*k))}
 fits <- lapply(c(.01,.15,.5),function(r)tryCatch(optim(c(qlogis(sum(y0)/sum(d0)),qlogis(r)),fn,method='L-BFGS-B',lower=c(-16,qlogis(1e-6)),upper=c(16,qlogis(.95)),control=list(maxit=200)),error=function(e)NULL))
 fits <- Filter(function(z)!is.null(z)&&z$convergence==0&&is.finite(z$value),fits)
 if(!length(fits)) return(data.table(p_asym=p0,p_boot=NA_real_,valid=0L,status='null_failure'))
 f <- fits[[which.min(vapply(fits,function(z)z$value,numeric(1)))]]; mu <- plogis(f$par[1]);rho<-plogis(f$par[2]);k<-(1-rho)/rho
 ps <- replicate(B,{ys<-y;ys[ok]<-rbinom(sum(ok),d0,rbeta(sum(ok),mu*k,(1-mu)*k));fit_all(ys,d,site)[model=='beta_binomial',p]})
 valid<-sum(is.finite(ps));data.table(p_asym=p0,p_boot=if(valid==B)(1+sum(ps<=p0))/(B+1) else NA_real_,valid=valid,status=if(valid==B)'ok' else 'bootstrap_failure',null_mu=mu,null_rho=rho)
}
