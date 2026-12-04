# New helper, not part of existing panel fingerprint. Base R + data.table.
wilson <- function(k,n) {
 p <- k/n; z <- qnorm(.975); den <- 1+z*z/n
 c((p+z*z/(2*n)-z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/den,
   (p+z*z/(2*n)+z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/den)
}
fit_all <- function(y,d,site) {
 stopifnot(length(y)==length(d),length(d)==length(site),all(is.na(y)==is.na(d)))
 keep <- !is.na(d); y <- y[keep]; d <- d[keep]; site <- droplevels(site[keep]); k <- nlevels(site)
 stopifnot(k==6L,all(table(site)>=3L),all(d>=5),all(y>=0 & y<=d),all(y==floor(y)),all(d==floor(d)))
 # Equal-site, equal-individual descriptive estimate, not model fitted contrast.
 desc <- as.numeric(tapply(y/d,site,mean)); contrast <- function(p) 100*(mean(p[4:6])-mean(p[1:3]))
 models <- c('binomial','quasibinomial','beta_binomial')
 one <- function(model) {
  t0 <- proc.time()[3]; warnings <- character(); status <- 'ok'; p <- NA_real_; disp <- NA_real_; pred <- rep(NA_real_,6); boundary <- FALSE
  if(all(y==0)||all(y==d)) { p <- 1; pred <- rep(y[1]/d[1],6); status <- 'invariant_boundary'; boundary <- TRUE }
  else {
   tryCatch(withCallingHandlers({
    if(model %in% c('binomial','quasibinomial')) {
     fam <- if(model=='binomial') binomial() else quasibinomial()
     a <- glm(cbind(y,d-y)~1,family=fam,control=glm.control(maxit=100))
     b <- glm(cbind(y,d-y)~site,family=fam,control=glm.control(maxit=100))
     pred <- as.numeric(tapply(fitted(b),site,mean)); boundary <- any(pred<1e-7|pred>1-1e-7)
     if(!a$converged||!b$converged) stop('GLM convergence failure')
     dev <- max(0,deviance(a)-deviance(b)); df <- df.residual(a)-df.residual(b)
     if(model=='binomial') { disp <- 1; p <- pchisq(dev,df,lower.tail=FALSE) }
     else {
      # Pearson dispersion; floor at 1 to avoid artificially increased precision.
      disp <- max(1,sum(residuals(b,type='pearson')^2)/df.residual(b))
      p <- pf(dev/df/disp,df,df.residual(b),lower.tail=FALSE)
     }
    } else {
     # Shared within-locus dispersion; bounded means and rho; multistart optimization.
     # LRT chi-square is approximate, especially with only 3–4 individuals/site.
     fit_bb <- function(groups) {
      ng <- max(groups); pool <- as.numeric(tapply(y,groups,sum)/tapply(d,groups,sum))
      fn <- function(v) {
       mu <- plogis(v[seq_len(ng)])[groups]; rho <- plogis(v[ng+1L]); c <- (1-rho)/rho
       -sum(lchoose(d,y)+lbeta(y+mu*c,d-y+(1-mu)*c)-lbeta(mu*c,(1-mu)*c))
      }
      starts <- c(.01,.15,.5)
      fits <- lapply(starts,function(r) tryCatch(optim(c(qlogis(pmin(.999999,pmax(.000001,pool))),qlogis(r)),fn,method='L-BFGS-B',lower=c(rep(-16,ng),qlogis(1e-6)),upper=c(rep(16,ng),qlogis(.95)),control=list(maxit=200)),error=function(e) NULL))
      good <- Filter(function(f) !is.null(f)&&f$convergence==0&&is.finite(f$value),fits)
      if(!length(good)) stop('beta-binomial optimization failed')
      good[[which.min(vapply(good,function(f) f$value,numeric(1)))]]
     }
     a <- fit_bb(rep(1L,length(y))); b <- fit_bb(as.integer(site))
     if(b$value>a$value+1e-5) stop('full likelihood worse than null')
     pred <- plogis(b$par[1:6]); disp <- plogis(b$par[7]); boundary <- any(abs(b$par[1:6])>15.9)||disp<1.1e-6||disp>.949
     p <- pchisq(max(0,2*(a$value-b$value)),5,lower.tail=FALSE)
    }
   },warning=function(w) {warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e) {status <<- paste('failed:',conditionMessage(e)); p <<- NA_real_; pred <<- rep(NA_real_,6)})
   if(!is.finite(p)) {p <- NA_real_; if(status=='ok') status <- 'failed: nonfinite p'}
  }
  ans <- data.table(model=model,status=status,p=p,dispersion=disp,boundary=boundary,warnings=paste(unique(warnings),collapse=' | '),seconds=unname(proc.time()[3]-t0),contrast_pp=contrast(pred),descriptive_contrast_pp=contrast(desc),fitted_range_pp=100*diff(range(pred)))
  for(j in seq_len(6)) ans[[paste0('fit_site_',j)]] <- 100*pred[j]
  ans
 }
 rbindlist(lapply(models,one))
}
