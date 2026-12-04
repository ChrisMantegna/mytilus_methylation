# Source after phase3_validate_inputs.R. Counts remain unnormalized.
set.seed(70102)
site_indices <- split(seq_len(nrow(metadata)), metadata$site_name)
stopifnot(length(site_indices)==6L, all(lengths(site_indices)==4L))
branch_name <- function(k,r,policy) paste0('C',k,'_R',r,if(policy=='max100') '_max100' else '')
# Uniform random-priority sampling without replacement, bounded by chunk + panel size.
scan_panel <- function(u,k,policy,limit=20000L,chunk=10000L) {
  idx <- as.integer(slot(u,'coverage.index'))
  ci <- as.integer(slot(u,'numCs.index')); ti <- as.integer(slot(u,'numTs.index'))
  stopifnot(identical(idx,seq(5L,74L,3L)), identical(ci,idx+1L), identical(ti,idx+2L))
  con <- gzfile(getDBPath(u),'rt'); on.exit(close(con))
  panels <- vector('list',3); totals <- numeric(3); contributions <- matrix(0,3,24); universe <- 0
  repeat {
    lines <- readLines(con,n=chunk,warn=FALSE); if(!length(lines)) break
    lines <- lines[nzchar(lines)&!startsWith(lines,'#')]; if(!length(lines)) next
    z <- fread(text=paste(lines,collapse='\n'),sep='\t',header=FALSE,na.strings=c('NA','NaN','.'),nThread=1L)
    stopifnot(ncol(z)==76L,nrow(z)==length(lines))
    d <- as.matrix(z[,idx,with=FALSE]); m <- as.matrix(z[,ci,with=FALSE]); t <- as.matrix(z[,ti,with=FALSE])
    obs <- !is.na(d)&d>0
    stopifnot(all(is.na(d)| (is.finite(d)&d>=0)),all(d[obs]>=k),all(d[obs]==floor(d[obs])),all(is.finite(m[obs])),all(is.finite(t[obs])),all(m[obs]>=0&t[obs]>=0),all(m[obs]==floor(m[obs])&t[obs]==floor(t[obs])),all(m[obs]+t[obs]==d[obs]))
    if(policy=='max100') stopifnot(all(d[obs]<=100))
    stopifnot(all(rowSums(obs[,metadata$treatment==0,drop=FALSE])>=1),all(rowSums(obs[,metadata$treatment==1,drop=FALSE])>=1))
    d[!obs] <- NA_real_; m[!obs] <- NA_real_
    ns <- do.call(cbind,lapply(site_indices,function(j) rowSums(obs[,j,drop=FALSE])))
    mn <- apply(ns,1,min); priority <- runif(nrow(z)); universe <- universe+nrow(z)
    for(r in 2:4) {
      a <- r-1L; keep <- which(mn>=r); totals[a] <- totals[a]+length(keep)
      contributions[a,] <- contributions[a,]+colSums(obs[keep,,drop=FALSE])
      if(!length(keep)) next
      keep <- keep[order(priority[keep])[seq_len(min(limit,length(keep)))]]
      q <- data.table(chr=z[[1]][keep],start=z[[2]][keep],end=z[[3]][keep],strand=z[[4]][keep],priority=priority[keep])
      q <- cbind(q,as.data.table(d[keep,,drop=FALSE]),as.data.table(m[keep,,drop=FALSE]))
      setnames(q,c('chr','start','end','strand','priority',paste0('d',1:24),paste0('m',1:24)))
      q <- rbindlist(list(panels[[a]],q)); setorder(q,priority); panels[[a]] <- head(q,limit)
    }
  }
  stopifnot(universe==as.numeric(slot(u,'num.records')))
  pp <- policy; expected <- rule_summary[minimum_coverage==k & policy==pp & min_per_group==1L & min_per_site %in% 2:4][order(min_per_site)]
  # policy is also a column; explicit external name avoids data.table masking.
  stopifnot(nrow(expected)==3L,all(expected$eligible_positions==totals))
  list(panels=panels,totals=totals,contributions=contributions,universe=universe)
}
get_matrices <- function(q) {
  d <- as.matrix(q[,paste0('d',1:24),with=FALSE]); m <- as.matrix(q[,paste0('m',1:24),with=FALSE]); p <- 100*m/d
  colnames(p)<-colnames(d)<-colnames(m)<-metadata$sample_code
  list(d=d,m=m,p=p)
}
qstat <- function(x,p) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],p)) else NA_real_
meanfinite <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
