#!/usr/bin/env Rscript
script<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]);source(Sys.getenv("DHS_SAP_COMMON",file.path(dirname(script),"common.R")))
prepare_anaemia<-function(cfg,years){
 data.table::rbindlist(lapply(years,function(y){
  vars<-c(design_vars(),"hv103","hv104","hv042","hv270","hv009","hc1","hc53","hc55","hc56","hc57","hc56a","hc57a","hc70","hc71","hc72",household_fields())
  r<-raw_read(cfg,y,"PR",vars,setdiff(vars,c("hc56a","hc57a")))
  d<-add_household(make_design_fields(r,y),r);d$age<-num(r$hc1);d$sex<-num(r$hv104);d$wealth<-num(r$hv270);d$hhsize<-num(r$hv009)
  d$eligible<-num(r$hv103)==1&num(r$hv042)==1&d$age>=6&d$age<60&d$sex%in%1:2
  d$measured<-num(r$hc55)==0&!is.na(r$hc55);h<-num(r$hc56);h[!d$measured|h<=0|h>=900]<-NA
  d$hb<-h/10;d$anaemia<-as.numeric(h<110)
  d$threshold_only<-as.numeric(h<ifelse(d$age<24,105,110))
  d$who2024<-if("hc57a"%in%names(r))ifelse(num(r$hc57a)%in%1:4,as.numeric(num(r$hc57a)<4),NA_real_)else NA_real_
  d$legacy_mismatch<-ifelse(num(r$hc57)%in%1:4,as.numeric(d$anaemia!=(num(r$hc57)<4)),NA_real_)
  d$hc70<-valid_num(r,"hc70",-600,600)/100;d$hc71<-valid_num(r,"hc71",-600,500)/100;d$hc72<-valid_num(r,"hc72",-500,500)/100
  kv<-c("v001","v002","b16","b4","bord","b11","h11","h22","h31","h43","m4",woman_fields)
  kr<-raw_read(cfg,y,"KR",kv);kk<-paste(num(kr$v001),num(kr$v002),num(kr$b16),sep=":")
  valid<-num(kr$b16)>0&num(kr$b16)<999;valid[is.na(valid)]<-FALSE
  ambiguous<-unique(kk[valid][duplicated(kk[valid])|duplicated(kk[valid],fromLast=TRUE)])
  valid[kk%in%ambiguous]<-FALSE # retain PR child; leave ambiguous maternal covariates unknown
  j<-match(paste(num(r$hv001),num(r$hv002),num(r$hvidx),sep=":"),kk[valid]);ki<-which(valid)[j]
  mismatch<-!is.na(ki)&num(kr$b4[ki])!=d$sex;ki[mismatch%in%TRUE]<-NA_integer_
  context<-add_woman(data.table::data.table(row=seq_len(nrow(kr))),kr)
  for(v in setdiff(names(context),"row"))d[[v]]<-context[[v]][ki]
  d$birth_order<-valid_num(kr,"bord",1,30)[ki];d$birth_interval<-valid_num(kr,"b11",0,240)[ki]
  for(pair in list(c("diarrhoea","h11"),c("fever","h22"),c("cough","h31"),c("dewormed","h43"))){v<-valid_num(kr,pair[2],0,if(pair[2]%in%c("h11","h31"))2 else 1);d[[pair[1]]]<-ifelse(is.na(v),NA_real_,as.numeric(v>0))[ki]}
  bf<-valid_num(kr,"m4",0,96);d$breastfeeding<-ifelse(is.na(bf),NA_real_,as.numeric(bf==95))[ki]
  d$maternal_linked<-as.numeric(!is.na(ki));write_tab(data.frame(year=y,linked=sum(d$eligible%in%TRUE&!is.na(ki)),eligible=sum(d$eligible%in%TRUE),sex_mismatches=sum(mismatch%in%TRUE),ambiguous_link_keys=length(ambiguous)),cfg,paste0("maternal_link_",y))
  stage<-ifelse(num(r$hv042)!=1|is.na(r$hv042),"Outside biomarker household selection",ifelse(num(r$hv103)!=1|is.na(r$hv103),"Not de facto",ifelse(!(d$eligible%in%TRUE),"Outside age/sex eligibility",ifelse(is.na(d$anaemia),"Eligible without classified Hb","Eligible classified Hb"))))
  write_tab(data.table::data.table(stage)[,.N,by=stage],cfg,paste0("cohort_stages_",y))
  d$cell<-interaction(cut(d$age,c(6,24,36,48,60),right=FALSE),d$sex);d
 }))
}
features<-c("age","sex","urban","wealth","hhsize","electricity","under5_count","rooms","head_age","head_sex","maternal_age","education","birth_order","birth_interval","diarrhoea","fever","cough","dewormed","employed","insured","media","hc70","hc71","hc72","maternal_linked")
anaemia_categories<-c("zone","water","sanitation","fuel","religion","ethnicity","marital")
fit_preprocessor<-function(d)fit_encoding(d,features,anaemia_categories)
apply_preprocessor<-function(d,m){z<-apply_encoding(d,m);z$age_squared<-(z$age/60)^2;z}
fit_predictors<-function(d,w){
 need(c("ranger","glmnet"));m<-fit_preprocessor(d);x<-apply_preprocessor(d,m);ww<-w/mean(w)
 if(any(grepl("^breastfeeding",names(x))))stop("Breastfeeding leakage into sensitivity feature matrix")
 logistic<-fit_ridge_checked(as.matrix(x),d$anaemia,ww,"SAP2:no_breastfeeding")
 rf<-ranger::ranger(x=x,y=factor(d$anaemia,levels=0:1),probability=TRUE,case.weights=ww,num.trees=500,mtry=max(1,floor(sqrt(ncol(x)))),min.node.size=20,seed=getOption("ndhs.model.seed",20261203L),num.threads=2)
 list(medians=m,logistic=logistic,forest=rf)
}
predict_models<-function(f,d){
 x<-apply_preprocessor(d,f$medians)
 p<-cbind(logistic=predict_ridge_checked(f$logistic,as.matrix(x)),forest=as.numeric(predict(f$forest,data=x)$predictions[,"1"]))
 if(nrow(p)!=nrow(d)||any(!is.finite(p)|p<0|p>1))stop("Invalid model predictions; no records may be silently dropped")
 p
}

prediction_metrics<-function(y,p,w){
 if(any(is.finite(p)&(p<0|p>1)))stop("Prediction outside [0,1]")
 ok<-is.finite(y)&is.finite(p)&is.finite(w)&w>0;y<-y[ok];p<-p[ok];w<-w[ok];p_log<-pmin(1-1e-6,pmax(1e-6,p))
 if(length(unique(y))<2)return(setNames(rep(NA_real_,7),c("brier","log_loss","auc","average_precision","calibration_intercept","calibration_slope","observed_minus_expected")))
 a<-data.table::data.table(p=p,pos=w*y,neg=w*(1-y))[,.(pos=sum(pos),neg=sum(neg)),by=p][order(p)]
 auc<-sum(a$pos*(cumsum(a$neg)-a$neg/2))/(sum(a$pos)*sum(a$neg))
 a<-a[order(-p)];ap<-sum(a$pos*cumsum(a$pos)/cumsum(a$pos+a$neg))/sum(a$pos)
 lp<-qlogis(p_log);cc<-suppressWarnings(glm(y~lp,weights=w/mean(w),family=quasibinomial()))
 ci<-suppressWarnings(glm(y~1+offset(lp),weights=w/mean(w),family=quasibinomial()))
 c(brier=wm((y-p)^2,w),log_loss=wm(-y*log(p_log)-(1-y)*log1p(-p_log),w),auc=auc,average_precision=ap,calibration_intercept=if(ci$converged)unname(coef(ci)[1])else NA_real_,calibration_slope=if(cc$converged)unname(coef(cc)[2])else NA_real_,observed_minus_expected=wm(y-p,w))
}
evaluate_predictions<-function(frame,z,p,cfg,name){
 # Keep the full PR survey frame in bootstrap draws. Evaluation models stay frozen.
 z<-data.table::copy(z);z$frame_index<-as.integer(z$frame_index)
 fn<-function(d,w){
  ww<-w[z$frame_index];a<-unlist(lapply(colnames(p),function(k){q<-prediction_metrics(z$anaemia,p[,k],ww);setNames(q,paste(k,names(q),sep=":"))}))
  c(a,forest_minus_logistic_brier=wm((z$anaemia-p[,"forest"])^2-(z$anaemia-p[,"logistic"])^2,ww))
 }
 boot_estimator(frame,fn,cfg,name)
 prediction_figures(frame,z,p,cfg,name)
 groups<-data.table::rbindlist(lapply(c("sex","urban","wealth","zone"),function(v)data.table::rbindlist(lapply(sort(unique(z[[v]])),function(g){
  ix<-z[[v]]==g;data.table::rbindlist(lapply(colnames(p),function(k){q<-prediction_metrics(z$anaemia[ix],p[ix,k],z$w[ix]);data.table::data.table(group=v,level=as.character(g),model=k,metric=names(q),value=as.numeric(q),n=sum(ix))}))
 }))))
 write_tab(groups,cfg,paste0(name,"_subgroups_descriptive"))
}
main<-function(){
 cfg<-cli("02_childhood_anaemia")
 writeLines(c("Post-hoc sensitivity: breastfeeding and its missingness indicator excluded.",
   "2024 outcomes were examined before this amendment; this is not untouched validation.",
   "Ridge optimisation uses a checked penalty path; neither model is recalibrated on 2024 outcomes.",
   "Other covariate routing remains subject to documentary review."),file.path(cfg$out,"ANALYSIS_SCOPE.txt"))
 if("breastfeeding"%in%features)stop("Breastfeeding was not excluded")
 if(cfg$mode=="audit"){d<-prepare_anaemia(cfg,c(2018,2024));audit_cohort(d,cfg,c("anaemia","threshold_only","who2024","legacy_mismatch"));write_concept_dag(cfg,"anaemia");finish(cfg);return(invisible(NULL))}
 d<-prepare_anaemia(cfg,2018);d$frame_index<-seq_len(nrow(d));audit_cohort(d,cfg,c("anaemia","threshold_only"))
 z<-d[eligible%in%TRUE&!is.na(anaemia)];check_design(d)
 # Fold assignment by PSU; fixed before fitting, with geography balanced across folds.
 ps<-reuse_psu_folds(z,cfg,"development_psu_folds.csv");z$fold<-ps$fold[match(z$psu,ps$psu)]
 oof<-matrix(NA_real_,nrow(z),2,dimnames=list(NULL,c("logistic","forest")))
 for(k in 1:5){options(ndhs.fit.phase=paste0("SAP2:PSU_fold:",k));oof[z$fold==k,]<-predict_models(fit_predictors(z[fold!=k],z$w[z$fold!=k]),z[fold==k])}
 write_tab(ps,cfg,"development_psu_folds");evaluate_predictions(d,z,oof,cfg,"development_cluster_cv")
 # Separate leave-zone-out geographical challenge, with training-only imputation.
 geo<-oof
 for(g in unique(z$zone)){options(ndhs.fit.phase=paste0("SAP2:leave_zone_out:",g));geo[z$zone==g,]<-predict_models(fit_predictors(z[zone!=g],z$w[z$zone!=g]),z[zone==g])}
 evaluate_predictions(d,z,geo,cfg,"development_leave_zone_out")
 options(ndhs.fit.phase="SAP2:final_2018");fit<-fit_predictors(z,z$w);saveRDS(list(model=fit,features=features,analysis_version=cfg$analysis_version,analysis_scope="Post-hoc no-breastfeeding sensitivity; 2024 previously examined",training_year=2018,endpoint="legacy hc56 < 110; hc55=0",seed=cfg$seed),file.path(cfg$out,"FROZEN_2018_models.rds"))
 if(cfg$evaluate_2024){
  # 2024 outcomes enter only after the development models have been saved.
  v<-prepare_anaemia(cfg,2024);v$frame_index<-seq_len(nrow(v));zz<-v[eligible%in%TRUE&!is.na(anaemia)]
  pp<-predict_models(fit,zz);evaluate_predictions(v,zz,pp,cfg,"external_2024")
  zz2<-data.table::copy(zz);zz2$anaemia<-zz2$threshold_only;evaluate_predictions(v,zz2,pp,cfg,"external_2024_threshold_shift")
  d<-data.table::rbindlist(list(d,v))
  audit_cohort(d,cfg,c("anaemia","threshold_only","who2024","legacy_mismatch"))
 }else writeLines("2024 predictive performance not evaluated. Use --evaluate-2024=true only after protocol/model approval.",file.path(cfg$out,"HOLDOUT_NOT_EVALUATED.txt"))
 ref<-reference_cells(d,2018)
 d$legacy_minus_threshold<-d$anaemia-d$threshold_only
 write_tab(direct_table(d,"legacy_minus_threshold",ref),cfg,"paired_anaemia_definition_contrasts")
 write_tab(data.table::rbindlist(lapply(c("anaemia","threshold_only","who2024"),function(v)direct_table(d,v,ref))),cfg,"definition_sensitivity_prevalence")
 for(y in unique(d$year)){t<-direct_table(d[year==y],"anaemia",ref);write_tab(t,cfg,paste0("standardised_anaemia_",y));labelled_map(t,cfg,paste0("labelled_anaemia_",y),y,"Anaemia, de facto children aged 6–59 months",population="Valid legacy haemoglobin in selected households; 2018 age/sex standard");spatial_fit(t,cfg,paste0("anaemia_",y),y)}
 write_concept_dag(cfg,"anaemia");finish(cfg)
}
if(Sys.getenv("DHS_SAP_TEST")!="1")main()
