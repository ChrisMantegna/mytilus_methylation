# Shared functions; source after loading methylKit, data.table and metadata.
inside <- function(paths, dir) {
  paths <- normalizePath(paths, mustWork=TRUE)
  stopifnot(all(startsWith(paths,paste0(normalizePath(dir,mustWork=TRUE),"/"))))
  paths
}
check_index <- function(paths) {
  stopifnot(all(file.exists(paths)),all(file.info(paths)$size>0), all(file.exists(paste0(paths,".tbi")) | file.exists(paste0(paths,".csi"))))
  for(p in paths) {
    tf <- Rsamtools::TabixFile(p); open(tf); tryCatch(stopifnot(length(Rsamtools::seqnamesTabix(tf))>0),finally=close(tf))
  }
  invisible(paths)
}
check_raw <- function(x, dir) {
  stopifnot(inherits(x,"methylRawListDB"), length(x)==24L,
    identical(as.character(unlist(getSampleID(x))),as.character(metadata$sample_code)),
    identical(as.integer(getTreatment(x)),as.integer(metadata$treatment)))
  paths <- inside(unlist(lapply(x,getDBPath),use.names=FALSE),dir)
  stopifnot(length(paths)==24L,!anyDuplicated(paths))
  check_index(paths); paths
}
# Protect against package defaults that use the current working directory.
in_dir <- function(d, expr) {
  old <- getwd(); on.exit(setwd(old),add=TRUE); setwd(d); force(expr)
}
# Fresh attempt directory: never overwrite failed databases or move a live checkpoint.
new_attempt <- function(parent) {
  dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  d <- tempfile("attempt_",tmpdir=parent)
  stopifnot(dir.create(d)); normalizePath(d,mustWork=TRUE)
}
atomic_rds <- function(x,path) {
  stopifnot(!file.exists(path)); tmp <- tempfile(tmpdir=dirname(path)); saveRDS(x,tmp)
  stopifnot(file.rename(tmp,path))
}
# Validate actual database rows, not the cached num.records slot alone.
scan_raw <- function(path, code, k, cap=NULL, chunk=100000L, reference=h, baseline=FALSE) {
  con <- gzfile(path,"rt"); on.exit(close(con),add=TRUE)
  hist <- numeric(0); total <- 0; min_depth <- Inf; max_depth <- 0
  repeat {
    lines <- readLines(con,n=chunk,warn=FALSE)
    if(!length(lines)) break
    lines <- lines[nzchar(lines) & !startsWith(lines,"#")]
    if(!length(lines)) next
    z <- fread(text=paste(lines,collapse="\n"),sep="\t",header=FALSE,nThread=1L,showProgress=FALSE)
    stopifnot(ncol(z)==7L,nrow(z)==length(lines))
    dep <- z[[5]]; cs <- z[[6]]; ts <- z[[7]]
    stopifnot(all(is.finite(dep)),all(dep==floor(dep)),all(dep>=k),all(cs>=0 & ts>=0),all(cs+ts==dep))
    if(!is.null(cap)) stopifnot(all(dep<=cap))
    b <- tabulate(as.integer(dep),nbins=max(dep)); L <- max(length(b),length(hist))
    length(hist) <- L; length(b) <- L; hist[is.na(hist)] <- 0; b[is.na(b)] <- 0; hist <- hist+b
    total <- total+nrow(z); min_depth <- min(min_depth,min(dep)); max_depth <- max(max_depth,max(dep))
  }
  expected <- reference[sample_code==code & depth>=k]
  if(!is.null(cap)) expected <- expected[depth<=cap]
  actual <- data.table(depth=which(hist>0),n=hist[hist>0]); setorder(expected,depth)
  stopifnot(total>0)
  comparison <- merge(actual,expected[,.(depth,n)],by="depth",all=TRUE,suffixes=c("_actual","_expected"))
  comparison[is.na(n_actual),n_actual:=0]; comparison[is.na(n_expected),n_expected:=0]
  comparison[,delta:=n_actual-n_expected]
  if(baseline) {
    # Report any discrepancy; only permit at most one missing source row per sample.
    stopifnot(all(comparison$delta<=0),sum(abs(comparison$delta))<=1)
    actual[,sample_code:=code]
    return(list(hist=actual,summary=data.table(sample_code=code,source_records=sum(expected$n),raw_records=total,source_minus_raw=sum(expected$n)-total)))
  }
  if (any(comparison$delta != 0)) {
    message("Filtered depth-frequency discrepancy: ", code, " (minimum ", k,
            ", maximum ", if (is.null(cap)) "uncapped" else cap, ")")
    print(comparison[delta != 0])
    stop("Filtered database differs from verified raw baseline: ", path, call.=FALSE)
  }
  data.table(sample_code=code,retained_records=total,expected_records=sum(expected$n),min_observed_depth=min_depth,max_observed_depth=max_depth)
}
# Checkpoint fingerprints detect later replacement (size + modification time, not cryptographic identity).
fingerprint <- function(paths) {
  idx <- ifelse(file.exists(paste0(paths,".tbi")),paste0(paths,".tbi"),paste0(paths,".csi"))
  p <- c(paths,idx); f <- file.info(p)
  stopifnot(!anyNA(f$size),!anyNA(f$mtime))
  data.table(path=p,bytes=f$size,mtime=as.numeric(f$mtime))
}

source_fingerprint <- function(paths) {
  p <- normalizePath(paths,mustWork=TRUE); f <- file.info(p)
  stopifnot(all(f$size>0),!anyNA(f$mtime))
  data.table(path=p,bytes=f$size,mtime=as.numeric(f$mtime))
}

# --------------------------------------------------
# Compare file fingerprints
# --------------------------------------------------
# Compare actual file properties rather than internal
# data.table attributes that may change following
# serialization and reopening of RDS files.
#
# Retains exact comparison of paths, file sizes,
# modification timestamps and file order.

fingerprints_match <- function(saved, current) {
  
  required_columns <- c("path", "bytes", "mtime")
  
  if (!all(required_columns %in% names(saved)) ||
      !all(required_columns %in% names(current))) {
    return(FALSE)
  }
  
  if (nrow(saved) != nrow(current)) {
    return(FALSE)
  }
  
  if (anyNA(saved[, required_columns, with = FALSE]) ||
      anyNA(current[, required_columns, with = FALSE])) {
    return(FALSE)
  }
  
  identical(
    as.character(saved$path),
    as.character(current$path)
  ) &&
    identical(
      as.numeric(saved$bytes),
      as.numeric(current$bytes)
    ) &&
    identical(
      as.numeric(saved$mtime),
      as.numeric(current$mtime)
    )
}