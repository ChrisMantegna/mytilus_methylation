# 07.05 only. No writes to earlier runs. Coordinates are exact four-field keys.
keys05 <- c('chr','start','end','strand')
tol05 <- 1e-8
ge05 <- function(x,t) x >= t-tol05
sg05 <- function(x) ifelse(abs(x)<=tol05,0,sign(x))
check_keys05 <- function(x) stopifnot(all(keys05 %in% names(x)),!anyNA(x[,..keys05]),!anyDuplicated(x[,..keys05]))
new_rds05 <- function(x,path) {stopifnot(!file.exists(path)); tmp<-tempfile(tmpdir=dirname(path));on.exit(unlink(tmp));saveRDS(x,tmp);stopifnot(file.rename(tmp,path))}
init05 <- function(profile, pah_dir=NULL) {
 stopifnot(profile %in% c('smoke','production'))
 phase3 <- file.path(run_dir,'07_hierarchical_analysis')
 prod <- file.path(phase3,'04_site_contrasts','07.03c','C5_R3_DSS258_v1')
 if(is.null(pah_dir)) {pah_dir<-list.dirs(file.path(phase3,'05_PAH_contrasts','07.04'),recursive=FALSE);pah_dir<-pah_dir[startsWith(basename(pah_dir),'production_') & file.exists(file.path(pah_dir,'COMPLETE.txt'))];stopifnot(length(pah_dir)==1L)}
 stopifnot(identical(readLines(file.path(pah_dir,'COMPLETE.txt'))[1:2],c('Completed','production')))
 pm<-readRDS(file.path(pah_dir,'manifest.rds')); sm<-readRDS(file.path(prod,'manifest.rds'))
 stopifnot(pm$profile=='production',identical(pm$production_manifest,sm),fingerprints_match(as.data.table(sm$input),as.data.table(fingerprint(paths))),identical(sm$metadata,tools::md5sum(file.path(metadata_dir,'metadata_analysis.csv'))),identical(sm$site,as.character(factor(metadata$site_name))),identical(pm$input,tools::md5sum(file.path(prod,'all_site_results.csv.gz'))))
 site<-factor(metadata$site_name); groups<-unique(as.data.table(metadata)[,.(site_name,pah_group)])
 smap<-fread(file.path(pah_dir,'site_order_PAH.csv'));setorder(smap,site_id)
 stopifnot(identical(smap$site_name,levels(site)),identical(smap$pah_group,groups$pah_group[match(smap$site_name,groups$site_name)]),all(table(smap$pah_group)==3L))
 list(phase3=phase3,prod=prod,pah=pah_dir,site=site,high=which(smap$pah_group=='High'),site_map=smap,source=tools::md5sum(file.path(pah_dir,'all_PAH_results.csv.gz')))
}
# Call after validation; verified database columns and sample order.
scan05 <- function(s,limit=Inf,chunk=10000L,FUN) {
 u<-readRDS(united_files[s])$object;k<-scenarios$minimum_coverage[s];cap<-scenarios$policy[s]=='max100'
 idx<-as.integer(slot(u,'coverage.index'));ci<-as.integer(slot(u,'numCs.index'));ti<-as.integer(slot(u,'numTs.index'))
 stopifnot(identical(idx,seq(5L,74L,3L)),identical(ci,idx+1L),identical(ti,idx+2L))
 con<-gzfile(getDBPath(u),'rt');on.exit(close(con));n<-0; b<-0L
 repeat {
  if(n>=limit)break
  lines<-readLines(con,n=as.integer(min(chunk,limit-n)),warn=FALSE);if(!length(lines))break
  lines<-lines[nzchar(lines)&!startsWith(lines,'#')];if(!length(lines))next
  z<-fread(text=paste(lines,collapse='\n'),sep='\t',header=FALSE,na.strings=c('NA','NaN','.'),nThread=1L)
  stopifnot(ncol(z)==76L,nrow(z)==length(lines))
  d<-as.matrix(z[,idx,with=FALSE]);m<-as.matrix(z[,ci,with=FALSE]);t<-as.matrix(z[,ti,with=FALSE]);obs<-!is.na(d)&d>0
  stopifnot(all(is.na(d)|(is.finite(d)&d>=0)),all(d[obs]>=k),all(d[obs]==floor(d[obs])),all(is.finite(m[obs])),all(is.finite(t[obs])),all(m[obs]>=0&t[obs]>=0),all(m[obs]==floor(m[obs])&t[obs]==floor(t[obs])),all(m[obs]+t[obs]==d[obs]))
  if(cap)stopifnot(all(d[obs]<=100))
  d[!obs]<-NA_real_;m[!obs]<-NA_real_
  ns<-do.call(cbind,lapply(site_indices,function(j)rowSums(obs[,j,drop=FALSE])))
  q<-data.table(chr=z[[1]],start=z[[2]],end=z[[3]],strand=z[[4]]);check_keys05(q)
  n<-n+nrow(q);b<-b+1L;FUN(q,d,m,ns,b)
 }
 if(is.infinite(limit))stopifnot(n==as.numeric(slot(u,'num.records')))
 invisible(n)
}
means05 <- function(d,m) {
 p<-100*m/d
 x<-do.call(cbind,lapply(site_indices,function(j)rowMeans(p[,j,drop=FALSE],na.rm=TRUE)))
 w<-do.call(cbind,lapply(site_indices,function(j)100*rowSums(m[,j,drop=FALSE],na.rm=TRUE)/rowSums(d[,j,drop=FALSE],na.rm=TRUE)))
 list(x=x,w=w,p=p)
}
metrics05 <- function(q,d,m,high) {
 a<-means05(d,m);v<-pah_metrics(a$x,high);lo<-setdiff(1:6,high)
 ans<-cbind(copy(q),v[,.(delta_pp,site_range_pp,separation_margin_pp,strict_separation,loo_min_abs_pp,loo_direction_stable,permutation_p_abs)])
 ans[,weighted_delta_pp:=rowMeans(a$w[,high,drop=FALSE])-rowMeans(a$w[,lo,drop=FALSE])]
 ans[,`:=`(delta25=ge05(abs(delta_pp),25),delta55=ge05(abs(delta_pp),55),robust25=ge05(loo_min_abs_pp,25)&loo_direction_stable,range55=ge05(site_range_pp,55))]
 ans
}
raw05 <- function(q,d,m) {z<-cbind(copy(q),as.data.table(d),as.data.table(m));setnames(z,c(keys05,paste0('d',1:24),paste0('m',1:24)));z}
find_a05 <- function(ctx, profile, a_dir = NULL) {
  
  # Identify the completed 07.05a run
  if (is.null(a_dir)) {
    
    a_dir <- list.dirs(
      file.path(
        ctx$phase3,
        "06_robustness",
        "07.05a"
      ),
      recursive = FALSE
    )
    
    a_dir <- a_dir[
      startsWith(
        basename(a_dir),
        paste0(profile, "_")
      ) &
        file.exists(file.path(a_dir, "COMPLETE.txt"))
    ]
    
    stopifnot(
      "Expected exactly one completed 07.05a run" =
        length(a_dir) == 1L
    )
  }
  
  stopifnot(
    "07.05a completion marker missing" =
      file.exists(file.path(a_dir, "COMPLETE.txt"))
  )
  
  # Load the existing manifest
  a <- readRDS(
    file.path(a_dir, "manifest.rds")
  )
  
  # Compare site maps by content rather than
  # data.table-specific attributes
  saved_map <- as.data.frame(a$site_map)
  current_map <- as.data.frame(ctx$site_map)
  
  map_match <-
    identical(names(saved_map), names(current_map)) &&
    nrow(saved_map) == nrow(current_map) &&
    all(vapply(
      names(saved_map),
      function(nm) {
        identical(
          saved_map[[nm]],
          current_map[[nm]]
        )
      },
      logical(1)
    ))
  
  # Preserve all original verification requirements
  stopifnot(
    "Execution profile differs" =
      identical(a$profile, profile),
    
    "07.04 source checksum differs" =
      identical(a$source, ctx$source),
    
    "Site map contents or order differ" =
      map_match,
    
    "Database fingerprints differ" =
      fingerprints_match(
        as.data.table(a$db),
        as.data.table(fingerprint(paths))
      )
  )
  
  message(
    "PASS: 07.05a manifest, site mapping, ",
    "source checksum and database fingerprints verified."
  )
  
  a_dir
}