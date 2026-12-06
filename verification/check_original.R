# Verify the original frozen-model results and generate the two-round cohort audit.
root <- normalizePath(".")
Sys.setenv(DHS_SAP_TEST="1", DHS_SAP_COMMON=file.path(root,"original/common.R"))
source(file.path(root,"original/02_childhood_anaemia.R"))
data.table::setDTthreads(1)
options(ranger.num.threads=1)
b <- file.path(root,"results","original")
out <- file.path(root,"results","verification")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
# Verify saved bootstrap estimates and paired uncertainty from the actual joint draws.
check<-list();contrasts<-list()
for(n in c("development_cluster_cv","development_leave_zone_out","external_2024","external_2024_threshold_shift")){
 t<-data.table::fread(file.path(b,paste0(n,".csv")));bb<-readRDS(file.path(b,paste0(n,"_bootstrap.rds")))
 stopifnot(nrow(bb)==1000,identical(colnames(bb),t$term))
 se<-apply(bb,2,sd,na.rm=TRUE);lo<-apply(bb,2,quantile,.025,na.rm=TRUE);hi<-apply(bb,2,quantile,.975,na.rm=TRUE)
 stopifnot(max(abs(se-t$se))<1e-10,max(abs(lo-t$lower))<1e-10,max(abs(hi-t$upper))<1e-10)
 for(metric in c("brier","auc")){
  delta<-bb[,paste0("forest:",metric)]-bb[,paste0("logistic:",metric)]
  point<-t[term==paste0("forest:",metric),estimate]-t[term==paste0("logistic:",metric),estimate]
  contrasts[[length(contrasts)+1]]<-data.table::data.table(evaluation=n,metric=metric,forest_minus_logistic=point,lower=quantile(delta,.025),upper=quantile(delta,.975),analysis_status=if(metric=="brier")"Prespecified primary metric contrast"else"Post-hoc review contrast from stored joint draws")
 }
 err<-data.table::fread(file.path(b,paste0(n,"_bootstrap_diagnostics.csv")))
 check[[n]]<-data.table::data.table(evaluation=n,replicates=nrow(bb),terms=ncol(bb),nonfinite_draws=sum(!is.finite(bb)),failed_terms=sum(!t$inference_released),logged_errors=sum(!is.na(err$error)&nzchar(err$error)),max_interval_reconstruction_error=max(abs(c(lo-t$lower,hi-t$upper))))
}
data.table::fwrite(data.table::rbindlist(check),file.path(out,"bootstrap_verification.csv"));data.table::fwrite(data.table::rbindlist(contrasts),file.path(out,"paired_model_contrasts.csv"))
# Supplemental two-wave descriptive audit repairs a reporting omission in the run folder,
# without modifying that folder or changing the frozen model.
cfg<-list(root=normalizePath(Sys.getenv("DHS_PROJECT_ROOT",getwd())),out=file.path(out,"anaemia_supplemental_audit"),mode="audit",spatial=FALSE,bootstrap=1000,seed=20261203L)
dir.create(cfg$out,recursive=TRUE,showWarnings=FALSE)
d<-prepare_anaemia(cfg,c(2018,2024));audit_cohort(d,cfg,c("anaemia","threshold_only","who2024","legacy_mismatch"))
need(c("glmnet","ranger"));f<-readRDS(file.path(b,"FROZEN_2018_models.rds"));z18<-d[year==2018&eligible%in%TRUE&!is.na(anaemia)];z24<-d[year==2024&eligible%in%TRUE&!is.na(anaemia)]
breast_audit<-d[eligible%in%TRUE,.(n=.N,missing_breastfeeding=sum(is.na(breastfeeding)),missing_percent=100*mean(is.na(breastfeeding)),linked=sum(maternal_linked==1),missing_among_linked=sum(is.na(breastfeeding)&maternal_linked==1)),by=.(year,age_band=cut(age,c(6,12,24,36,48,60),right=FALSE))]
data.table::fwrite(breast_audit,file.path(out,"breastfeeding_availability_by_age.csv"))
x<-apply_preprocessor(z24,f$model$medians)
p<-cbind(logistic=as.numeric(predict(f$model$logistic,newx=as.matrix(x),type="response",s=.001)),forest=as.numeric(predict(f$model$forest,data=x,num.threads=1)$predictions[,"1"]))
verification<-data.table::rbindlist(lapply(colnames(p),function(k){q<-prediction_metrics(z24$anaemia,p[,k],z24$w);data.table::data.table(term=paste(k,names(q),sep=":"),recomputed=as.numeric(q))}))
saved<-data.table::fread(file.path(b,"external_2024.csv"));verification<-merge(verification,saved[,.(term,saved=estimate)],by="term");verification[,absolute_difference:=abs(recomputed-saved)];stopifnot(max(verification$absolute_difference)<1e-10)
data.table::fwrite(verification,file.path(out,"frozen_external_metric_verification.csv"))
p0<-wm(z18$anaemia,z18$w);p24<-wm(z24$anaemia,z24$w)
bench<-data.table::data.table(model=c("Frozen 2018 prevalence constant","Frozen ridge logistic","Frozen random forest","2024 prevalence reference (uses test outcomes; descriptive only)"),brier=c(wm((z24$anaemia-p0)^2,z24$w),wm((z24$anaemia-p[,1])^2,z24$w),wm((z24$anaemia-p[,2])^2,z24$w),p24*(1-p24)),mean_prediction=c(p0,wm(p[,1],z24$w),wm(p[,2],z24$w),p24),observed_2024=p24)
data.table::fwrite(bench,file.path(out,"posthoc_brier_context.csv"))
# Year-specific frozen-encoding coverage; no feature selection based on this inspection.
coverage<-list()
for(y in c(2018,2024)){
 z<-if(y==2018)z18 else z24
 for(v in names(f$model$medians$levels)){lev<-as.character(z[[v]]);coverage[[length(coverage)+1]]<-data.table::data.table(year=y,variable=v,n=nrow(z),missing=sum(is.na(lev)),unseen=sum(!is.na(lev)&!lev%in%f$model$medians$levels[[v]]))}
}
data.table::fwrite(data.table::rbindlist(coverage),file.path(out,"frozen_nominal_coverage.csv"))
# Lightweight stored INLA diagnostic extraction, never another fit.
spatial<-list()
for(dir in b)for(path in list.files(dir,"_(iid|bym2)[.]rds$",full.names=TRUE)){
 fit<-readRDS(path);hyp<-fit$summary.hyperpar;phi<-hyp[grepl("Phi",rownames(hyp)),,drop=FALSE]
 spatial[[length(spatial)+1]]<-data.table::data.table(file=basename(path),waic=fit$waic$waic,cpo_fail=sum(fit$cpo$failure>0,na.rm=TRUE),nonfinite_cpo=sum(!is.finite(fit$cpo$cpo)),phi_mean=if(nrow(phi))phi$mean else NA_real_,phi_lower=if(nrow(phi))phi$`0.025quant`else NA_real_,phi_upper=if(nrow(phi))phi$`0.975quant`else NA_real_)
}
data.table::fwrite(data.table::rbindlist(spatial),file.path(out,"stored_spatial_diagnostics.csv"))
