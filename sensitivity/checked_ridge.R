# Version 2.1: checked warm-start ridge path; no fitting occurs when this file is sourced.
# Retain lambda=0.001. Numerical checks use the weighted penalised logistic objective.
fit_ridge_checked <- function(x,y,w,context="ridge",lambda=.001) {
 need("glmnet")
 audit<-list(phase=getOption("ndhs.fit.phase","point"),context=context,n=length(y),
             status="failed",jerr=NA_integer_,npasses=NA_integer_,requested_lambda=lambda,
             fitted_lambda=NA_real_,kept_columns=NA_integer_,dropped_columns="",
             max_standardised_beta=NA_real_,kkt_residual=NA_real_,objective=NA_real_,
             intercept_only_objective=NA_real_,error="")
 on.exit({
  path<-getOption("ndhs.ridge.audit",NULL)
  if(!is.null(path))data.table::fwrite(as.data.frame(audit),path,append=file.exists(path),col.names=!file.exists(path))
 },add=TRUE)
 tryCatch({
  x<-as.matrix(x);storage.mode(x)<-"double"
  if(nrow(x)!=length(y)||length(w)!=length(y)||any(!is.finite(x))||
     any(!is.finite(w)|w<=0)||any(!is.finite(y)|!y%in%0:1)||length(unique(y))!=2)
   stop("Invalid ridge inputs or training sample with one outcome class")
  if(is.null(colnames(x))||anyDuplicated(colnames(x)))stop("Ridge columns must have unique names")
  wn<-w/sum(w);centre<-colSums(x*wn);xc<-sweep(x,2,centre,"-")
  scale<-sqrt(colSums(xc^2*wn))
  # Remove constant / numerically constant columns using only positive-weight training rows.
  magnitude<-apply(abs(x),2,max);keep<-is.finite(scale)&scale>1e-10*pmax(1,magnitude)
  audit$kept_columns<-sum(keep);audit$dropped_columns<-paste(colnames(x)[!keep],collapse=";")
  if(sum(keep)<2)stop("Fewer than two supported ridge columns")
  centre<-centre[keep];scale<-scale[keep];xs<-sweep(xc[,keep,drop=FALSE],2,scale,"/")
  path<-sort(unique(c(10^seq(2,log10(lambda),length.out=101),lambda)),decreasing=TRUE)
  fit<-withCallingHandlers(glmnet::glmnet(xs,y,weights=w/mean(w),family="binomial",
    alpha=0,lambda=path,standardize=FALSE,control=list(thresh=1e-10,maxit=1000000)),
    warning=function(w)stop("glmnet warning: ",conditionMessage(w),call.=FALSE))
  audit$jerr<-fit$jerr;audit$npasses<-fit$npasses
  if(length(fit$jerr)!=1||!is.finite(fit$jerr)||fit$jerr!=0)stop("Nonzero glmnet convergence code")
  ix<-which(is.finite(fit$lambda)&abs(fit$lambda-lambda)<=lambda*1e-10)
  if(length(ix)!=1)stop("Requested penalty not reached; no interpolation/extrapolation permitted")
  audit$fitted_lambda<-fit$lambda[ix]
  beta<-as.numeric(fit$beta[,ix]);intercept<-as.numeric(fit$a0[ix])
  if(any(!is.finite(c(beta,intercept)))||!is.finite(fit$dev.ratio[ix]))stop("Nonfinite fitted coefficients/deviance")
  eta<-as.numeric(intercept+xs%*%beta);p<-plogis(eta)
  # KKT score for mean weighted log loss plus lambda * ||beta||^2 / 2.
  score<-wn*(p-y);gradient<-as.numeric(crossprod(xs,score))+lambda*beta
  audit$kkt_residual<-max(abs(c(sum(score),gradient)))
  audit$max_standardised_beta<-max(abs(beta))
  softplus<-pmax(eta,0)+log1p(exp(-abs(eta)))
  audit$objective<-sum(wn*(softplus-y*eta))+lambda*sum(beta^2)/2
  ybar<-sum(wn*y);audit$intercept_only_objective<--ybar*log(ybar)-(1-ybar)*log1p(-ybar)
  if(!is.finite(audit$kkt_residual)||audit$kkt_residual>1e-4)
   stop("Penalised score/KKT residual exceeds 1e-4")
  if(!is.finite(audit$objective)||audit$objective>audit$intercept_only_objective+1e-6)
   stop("Penalised objective is worse than the intercept-only feasible solution")
  audit$status<-"passed"
  list(coefficients=beta,intercept=intercept,columns=colnames(xs),centre=centre,
       scale=scale,lambda=lambda,diagnostics=audit)
 },error=function(e){audit$error<<-conditionMessage(e);stop(context,": ",conditionMessage(e),call.=FALSE)})
}
predict_ridge_checked <- function(f,x) {
 if(!identical(f$diagnostics$status,"passed"))stop("Prediction requested from unchecked fit")
 x<-as.matrix(x)
 if(!all(f$columns%in%colnames(x)))stop("Required prediction columns absent")
 x<-x[,f$columns,drop=FALSE]
 if(any(!is.finite(x)))stop("Nonfinite prediction inputs")
 xs<-sweep(sweep(x,2,f$centre,"-"),2,f$scale,"/")
 p<-plogis(as.numeric(f$intercept+xs%*%f$coefficients))
 if(length(p)!=nrow(x)||any(!is.finite(p)|p<0|p>1))stop("Invalid predicted probabilities")
 p
}
reuse_psu_folds <- function(frame,cfg,filename) {
 if(!nzchar(cfg$fold_source))stop("A saved original fold directory is required for this amendment")
 p<-file.path(cfg$fold_source,filename);if(!file.exists(p))stop("Missing original folds: ",p)
 ps<-data.table::fread(p)
 if(!all(c("psu","zone","fold")%in%names(ps))||anyDuplicated(ps$psu)||anyNA(ps$fold)||
    !setequal(unique(ps$fold),1:5))stop("Invalid saved fold assignment")
 actual<-unique(frame[,.(psu,zone)])
 j<-match(actual$psu,ps$psu)
 if(anyNA(j)||!setequal(actual$psu,ps$psu)||any(actual$zone!=ps$zone[j]))
  stop("Current PSU/zone frame differs from original folds; investigate before refitting")
 ps
}
