.sap_r_dir<-dirname(normalizePath(Sys.getenv("DHS_SAP_COMMON",sys.frame(1)$ofile),mustWork=TRUE))
# Shared implementation. Source data are read-only; outputs go to a new run directory.
need <- function(pkgs) for(p in pkgs) if(!requireNamespace(p,quietly=TRUE)) stop("Install required package: ",p,call.=FALSE)
need(c("data.table","haven","survey","jsonlite"))
options(survey.lonely.psu="adjust",survey.adjust.domain.lonely=TRUE)
assign("%||%",function(a,b)if(is.null(a))b else a)
num <- function(x) as.numeric(haven::zap_labels(x))
canon <- function(x) {x<-tolower(gsub("[^a-zA-Z0-9]","",x));x[grepl("abuja|^fct",x)]<-"fct";x}
cli <- function(study) {
 cfg<-list(mode="audit",root=Sys.getenv("DHS_PROJECT_ROOT",getwd()),bootstrap=500L,spatial=TRUE,evaluate_2024=FALSE,seed=20261203L,fold_source="",analysis_version="2.1-refit-2026-12-05")
 for(s in commandArgs(TRUE)){v<-strsplit(sub("^--","",s),"=",fixed=TRUE)[[1]];if(length(v)!=2)stop("Use --key=value");key<-gsub("-","_",v[1]);if(!key%in%c(names(cfg),"output"))stop("Unknown option: ",key);cfg[[key]]<-v[2]}
 cfg$bootstrap<-as.integer(cfg$bootstrap);cfg$seed<-as.integer(cfg$seed);cfg$spatial<-tolower(as.character(cfg$spatial))=="true";cfg$evaluate_2024<-tolower(as.character(cfg$evaluate_2024))=="true"
 stopifnot(cfg$mode%in%c("audit","run"),cfg$bootstrap>=20)
 cfg$root<-normalizePath(cfg$root,mustWork=TRUE)
 cfg$out<-cfg$output %||% file.path(cfg$root,"SAP/priority_outcomes_review_2026-12-04/output",study,paste0(cfg$mode,"_",format(Sys.time(),"%Y%m%dT%H%M%S")))
 if(dir.exists(cfg$out)&&length(list.files(cfg$out)))stop("Output directory nonempty; use a new --output path.")
 dir.create(cfg$out,recursive=TRUE,showWarnings=FALSE);set.seed(cfg$seed);options(ndhs.model.seed=cfg$seed);data.table::setDTthreads(2)
 jsonlite::write_json(cfg,file.path(cfg$out,"run_config.json"),pretty=TRUE,auto_unbox=TRUE)
 options(ndhs.ridge.audit=file.path(cfg$out,"ridge_fit_diagnostics.csv"))
 writeLines(capture.output(sessionInfo()),file.path(cfg$out,"sessionInfo.txt"));cfg
}
write_tab <- function(x,cfg,name) {
 data.table::fwrite(x,file.path(cfg$out,paste0(name,".csv")),na="NA")
 if(exists("render_publication_table")&&!grepl("bootstrap_diagnostics$",name)&&grepl("cohort_stages|ascertainment_stages|prevalence|standardised_change|definition_contrasts|selection_estimates|current_status_change|complete_case|_lbw$|age_standardised|standardised_anaemia|sensitivity$|associations|development_cluster_cv$|development_leave_zone_out$|external_2024$|external_2024_threshold_shift$|weibull_[0-9]+$|lognormal_sensitivity_[0-9]+$",name)){
  render_publication_table(x,cfg,name);manuscript_result(x,cfg,name)
 }
}
raw_read <- function(cfg,year,recode,vars,required=vars) {
 paths<-list.files(file.path(cfg$root,"data/unpacked"),"[.]sav$",recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
 p<-paths[grepl(paste0("/",year,"/"),paths,fixed=TRUE)&substr(toupper(basename(paths)),3,4)==recode]
 if(length(p)!=1)stop("Expected one ",year," ",recode," source; found ",length(p))
 meta<-haven::read_sav(p,n_max=0);n<-names(meta);sel<-n[tolower(n)%in%vars]
 if(length(setdiff(required,tolower(n))))stop("Missing columns: ",paste(setdiff(required,tolower(n)),collapse=","))
 d<-data.table::as.data.table(haven::read_sav(p,col_select=tidyselect::all_of(sel)));data.table::setnames(d,tolower(names(d)))
 a<-data.table::rbindlist(lapply(names(d),function(v)data.table::data.table(year=year,recode=recode,variable=v,label=attr(d[[v]],"label")%||%"",value_labels=paste(names(attr(d[[v]],"labels")),attr(d[[v]],"labels"),collapse="; "),nonmissing=sum(!is.na(d[[v]])),n=nrow(d),file=p)),fill=TRUE)
 write_tab(a,cfg,paste0("dictionary_",year,"_",recode))
 write_tab(data.frame(file=p,size=file.info(p)$size,modified=as.character(file.info(p)$mtime)),cfg,paste0("source_",year,"_",recode));d
}
design_vars <- function(prefix="hv") c(paste0(prefix,c("001","002","005","021","022","024","025")),if(prefix=="hv")c("hvidx","shstate")else c("v003","sstate"))
make_design_fields <- function(d,year,prefix="hv") {
 get<-function(s)num(d[[paste0(prefix,s)]])
 data.table::data.table(year=year,w=get("005")/1e6,psu=paste(year,get("021"),sep=":"),stratum=paste(year,get("022"),sep=":"),hh=paste(year,get("001"),get("002"),sep=":"),
 state=canon(as.character(haven::as_factor(d[[if(prefix=="hv")"shstate"else"sstate"]]))),
 zone=canon(as.character(haven::as_factor(d[[paste0(prefix,"024")]]))),urban=ifelse(get("025")==1,1,ifelse(get("025")==2,0,NA_real_)))
}
check_design <- function(d) {
 if(any(!is.finite(d$w)|d$w<=0|grepl("NA",d$psu)|grepl("NA",d$stratum)))stop("Invalid sampling design")
 if(any(d[,data.table::uniqueN(stratum),by=psu]$V1!=1))stop("PSU spans strata");invisible(TRUE)
}
survey_design <- function(d) {check_design(d);survey::svydesign(ids=~psu,strata=~stratum,weights=~w,data=as.data.frame(d),nest=TRUE)}
audit_cohort <- function(d,cfg,ys) {
 check_design(d)
 strata<-unique(d[,.(psu,stratum)])[,.(psus=.N),by=stratum];write_tab(strata,cfg,"stratum_psu_support")
 a<-data.table::rbindlist(lapply(ys,function(v)d[,.(records=.N,eligible=sum(eligible%in%TRUE),known=sum(eligible%in%TRUE&!is.na(get(v))),events=sum(eligible%in%TRUE&get(v)==1,na.rm=TRUE),psus=data.table::uniqueN(psu[eligible%in%TRUE]),missing_eligible=sum(eligible%in%TRUE&is.na(get(v)))),by=year][,outcome:=v]))
 write_tab(a,cfg,"cohort_audit");primary<-intersect(c("severe","anaemia","lbw","union_indicator","cut"),names(d))[1];if(exists("publication_cohort")&&!is.na(primary))publication_cohort(d,cfg,primary);write_tab(d[eligible%in%TRUE,.(n=.N,psus=data.table::uniqueN(psu),weight_sum=sum(w)),by=.(year,state)],cfg,"geographic_support")
}
wm <- function(x,w) {ok<-is.finite(x)&is.finite(w)&w>0;if(!any(ok))return(NA_real_);sum(x[ok]*w[ok])/sum(w[ok])}
age_cell <- function(age,sex,breaks=c(15,30,45,60,Inf)) interaction(cut(age,breaks,right=FALSE),factor(sex,levels=1:2),drop=TRUE)
reference_cells <- function(d,reference_year) {
 r<-d[year==reference_year&eligible%in%TRUE&!is.na(cell),.(mass=sum(w)),by=cell];r[,share:=mass/sum(mass)];r[,.(cell=as.character(cell),share)]
}
# The reference composition is conditioned upon as a fixed standard population.
direct_table <- function(d,outcome,reference=NULL) {
 des<-survey_design(d);out<-list()
 for(y in sort(unique(d$year)))for(s in c("national",sort(unique(d$state[d$year==y])))) {
  ix<-d$year==y&d$eligible%in%TRUE&(s=="national"|d$state==s)&!is.na(d[[outcome]])
  z<-subset(des,ix);n<-sum(ix);psus<-data.table::uniqueN(d$psu[ix]);est<-se<-NA_real_;status<-"insufficient"
  if(n>1&&psus>=2) {
   z$variables$.outcome<-d[[outcome]][ix]
   if(is.null(reference)){
    q<-survey::svymean(~.outcome,z,na.rm=TRUE);est<-as.numeric(coef(q));se<-as.numeric(survey::SE(q));status<-"estimated"
   }else{
    z$variables$.cell<-as.character(d$cell[ix])
    if(all(reference$cell%in%unique(z$variables$.cell))){
     q<-survey::svyby(~.outcome,~.cell,z,survey::svymean,na.rm=TRUE,covmat=TRUE,keep.var=TRUE);j<-match(reference$cell,q$.cell);v<-vcov(q)[j,j,drop=FALSE]
     est<-sum(reference$share*coef(q)[j]);se<-sqrt(as.numeric(t(reference$share)%*%v%*%reference$share));status<-"standardised"
    }else status<-"empty_standardisation_cell"
   }
  }
  if(is.finite(est)&&is.finite(se)&&se==0){se<-NA_real_;status<-"zero_design_variance_interval_withheld"}
  out[[length(out)+1]]<-data.table::data.table(year=y,state=s,outcome=outcome,n=n,events=sum(d[[outcome]][ix]==1,na.rm=TRUE),psus=psus,estimate=est,se=se,lower=pmax(0,est-1.96*se),upper=pmin(1,est+1.96*se),status=status)
 };data.table::rbindlist(out)
}
period_change <- function(t,from,to) {
 m<-merge(t[year==from],t[year==to],by=c("state","outcome"),suffixes=c("_from","_to"))
 m[,.(state,outcome,from=from,to=to,change=estimate_to-estimate_from,se=sqrt(se_to^2+se_from^2),lower=estimate_to-estimate_from-1.96*sqrt(se_to^2+se_from^2),upper=estimate_to-estimate_from+1.96*sqrt(se_to^2+se_from^2))]
}
# Rao-Wu rescaled PSU bootstrap. Singleton strata held fixed and must be reported.
bootstrap_weights <- function(d) {
 f<-unique(d[,.(psu,stratum)])
 f[,mult:={n<-.N;if(n==1)1 else tabulate(sample.int(n,n-1,replace=TRUE),nbins=n)*n/(n-1)},by=stratum]
 d$w*f$mult[match(d$psu,f$psu)]
}
boot_estimator <- function(d,fun,cfg,name,probability_estimands=FALSE) {
 old<-getOption("ndhs.fit.phase",NULL);on.exit(options(ndhs.fit.phase=old),add=TRUE)
 options(ndhs.fit.phase=paste0(name,":point"))
 point<-fun(d,d$w)
 if(!length(point)||any(!is.finite(point)))stop(name,": invalid point estimate; bootstrap not started")
 ans<-matrix(NA_real_,cfg$bootstrap,length(point),dimnames=list(NULL,names(point)));errors<-character(cfg$bootstrap)
 for(b in seq_len(cfg$bootstrap)){
  options(ndhs.fit.phase=paste0(name,":bootstrap:",b))
  value<-tryCatch(fun(d,bootstrap_weights(d)),error=function(e){errors[b]<<-conditionMessage(e);rep(NA_real_,length(point))})
  if(length(value)!=length(point))stop("Estimator output changed length")
  if(!is.null(names(value))&&!identical(names(value),names(point)))stop("Estimator term order changed")
  ans[b,]<-value
  if(b%%50L==0L||b==cfg$bootstrap){
   message(name,": completed ",b,"/",cfg$bootstrap," bootstrap draws; errors=",sum(nzchar(errors)))
   saveRDS(ans[seq_len(b),,drop=FALSE],file.path(cfg$out,paste0(name,"_bootstrap_checkpoint.rds")))
   data.table::fwrite(data.frame(replicate=seq_len(b),error=errors[seq_len(b)]),file.path(cfg$out,paste0(name,"_bootstrap_diagnostics.csv")))
  }
 }
 good<-colMeans(is.finite(ans))
 safe_sd<-function(x){x<-x[is.finite(x)];if(length(x)<2)NA_real_ else sd(x)}
 safe_q<-function(x,p){x<-x[is.finite(x)];if(length(x)<2)NA_real_ else as.numeric(quantile(x,p))}
 result<-data.table::data.table(term=names(point),estimate=as.numeric(point),se=apply(ans,2,safe_sd),
   lower=apply(ans,2,safe_q,p=.025),upper=apply(ans,2,safe_q,p=.975),success_fraction=good)
 result[,inference_released:=cfg$bootstrap>=500 & success_fraction>=.95 & is.finite(estimate) & is.finite(se)]
 if(probability_estimands){
  result[,outside_probability_range:=estimate < -1e-10 | estimate > 1+1e-10]
  result[,interval_outside_probability_range:=lower < 0 | upper > 1]
  result[,inference_released:=inference_released & !outside_probability_range]
 }
 result[inference_released==FALSE,c("se","lower","upper"):=list(NA_real_,NA_real_,NA_real_)]
 if(any(!result$inference_released)){
  cat(name,": inference withheld for ",sum(!result$inference_released)," terms; inspect diagnostics.\n",
      file=file.path(cfg$out,"INFERENCE_HOLD.txt"),append=TRUE)
  warning(name,": failed inference release gate; intervals withheld")
 }
 write_tab(result,cfg,name);write_tab(data.frame(replicate=seq_along(errors),error=errors),cfg,paste0(name,"_bootstrap_diagnostics"))
 saveRDS(ans,file.path(cfg$out,paste0(name,"_bootstrap.rds")));result
}

boundaries <- function(cfg,year) {
 need(c("sf","spdep"));paths<-list.files(file.path(cfg$root,"shape files"),paste0("Nigeria ",year," DHS.*[.]zip$"),full.names=TRUE);stopifnot(length(paths)==1)
 layers<-unzip(paths,list=TRUE)$Name;layers<-layers[grepl("[.]shp$",layers)]
 s<-do.call(rbind,lapply(layers,function(l)sf::st_read(paste0("/vsizip/",paths,"/",l),quiet=TRUE)))
 s<-s[s$REGVAR=="shstate",];stopifnot(nrow(s)==37);s$state<-canon(s$REGNAME);s<-s[order(s$state),];s<-sf::st_transform(sf::st_make_valid(s),6933)
 stopifnot(!anyDuplicated(s$state));s
}
labelled_map <- function(t,cfg,name,map_year,title,population="Synthetic illustration; no population inference") {
 need(c("sf","ggplot2","ggrepel"));s<-boundaries(cfg,map_year);a<-t[state!="national"&year==map_year]
 stopifnot(length(unique(a$year))==1,unique(a$year)==map_year,!anyDuplicated(a$state))
 if(length(setdiff(a$state,s$state)))stop("Unmatched analysis state: ",paste(setdiff(a$state,s$state),collapse=", "))
 write_tab(data.frame(state=s$state,present=s$state%in%a$state),cfg,paste0(name,"_boundary_join"))
 j<-match(s$state,a$state);s$value<-a$estimate[j];bad<-is.na(j)|is.na(a$n[j])|is.na(a$psus[j])|a$n[j]<25|a$psus[j]<2|!is.finite(a$se[j])|a$se[j]<=0;if("inference_released"%in%names(a))bad<-bad|!(a$inference_released[j]%in%TRUE);s$value[bad%in%TRUE]<-NA_real_
 reason<-ifelse(is.na(j),"No state estimate",ifelse(!is.finite(a$estimate[j]),"Missing estimate / empty standard cell / invalid AIPW",ifelse(a$n[j]<25,"Fewer than 25 records",ifelse(a$psus[j]<2,"Fewer than two PSUs",ifelse(!is.finite(a$se[j])|a$se[j]<=0,"Unsupported or zero-variance inference","Displayed")))))
 if("inference_released"%in%names(a))reason[!(a$inference_released[j]%in%TRUE)]<-"Failed bootstrap release gate"
 write_tab(data.frame(state=s$state,displayed_value=s$value,reason=reason),cfg,paste0(name,"_map_support"))
 xy<-sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(s)))
 lab<-data.frame(x=xy[,1],y=xy[,2],label=paste0(ifelse(s$state=="fct","FCT",tools::toTitleCase(tolower(s$REGNAME))),"\n",ifelse(is.na(s$value),"NA",sprintf("%.1f%%",100*s$value))))
 p<-ggplot2::ggplot(s)+ggplot2::geom_sf(ggplot2::aes(fill=value),colour="grey50",linewidth=.25)+
  ggrepel::geom_text_repel(data=lab,ggplot2::aes(x=x,y=y,label=label),inherit.aes=FALSE,size=2.7,max.overlaps=Inf,seed=cfg$seed,min.segment.length=0,box.padding=.2)+
  ggplot2::scale_fill_gradient(low="#edf8e9",high="#31a354",limits=c(0,1),labels=function(x)paste0(round(x*100),"%"),na.value="grey90",name="Prevalence")+
  ggplot2::coord_sf(clip="off")+ggplot2::theme_void()+ggplot2::labs(title=paste(strwrap(title,70),collapse="\n"),subtitle=paste(map_year,"NDHS |",paste(strwrap(population,80),collapse="\n")),caption="Source: NDHS microdata; DHS state boundaries. Names include FCT.\nNA: missing/suppressed (<25 records, <2 PSUs or unsupported inference). See uncertainty tables.")
 save_figure(p,cfg,name,width=9,height=9)
}
# INLA Gaussian scale multiplies precision: variance = 1/(scale * tau).
inla_precision_scale <- function(variance) 1/variance
# Descriptive spatial smoothing, not out-of-sample validation.
spatial_fit <- function(t,cfg,name,map_year) {
 if(!cfg$spatial)return(invisible(NULL));need("INLA")
 # Explicit global setting also covers INLA internal graph-scaling calls on hosts where detectCores returns NA.
 INLA::inla.setOption(num.threads="2:1",blas.num.threads=1);options(mc.cores=2L)
 s<-boundaries(cfg,map_year);nb<-spdep::poly2nb(s,queen=TRUE,snap=10);graph<-file.path(cfg$out,paste0(name,"_graph.adj"));spdep::nb2INLA(graph,nb)
 a<-t[state!="national"];stopifnot(length(unique(a$year))==1,unique(a$year)==map_year,!anyDuplicated(a$state))
 if(length(setdiff(a$state,s$state)))stop("Unmatched spatial state")
 j<-match(s$state,a$state);p<-a$estimate[j];v<-a$se[j]^2;ok<-is.finite(p)&p>0&p<1&is.finite(v)&v>0&a$n[j]>=25&a$psus[j]>=2;ok[is.na(ok)]<-FALSE
 if(sum(ok)<10){writeLines("Insufficient supported areas; spatial model not fitted.",file.path(cfg$out,paste0(name,"_not_fitted.txt")));return(invisible(NULL))}
 z<-data.frame(y=ifelse(ok,qlogis(p),NA_real_),idx=seq_len(nrow(s)),known_var=ifelse(ok,v/(p*(1-p))^2,1))
 forms<-list(iid=y~1+f(idx,model="iid",hyper=list(prec=list(prior="pc.prec",param=c(1,.01)))),
  bym2=y~1+f(idx,model="bym2",graph=graph,scale.model=TRUE,hyper=list(prec=list(prior="pc.prec",param=c(1,.01)),phi=list(prior="pc",param=c(.5,2/3)))))
 for(kind in names(forms)){
  fit<-INLA::inla(forms[[kind]],family="gaussian",data=z,scale=inla_precision_scale(z$known_var),control.family=list(hyper=list(prec=list(initial=0,fixed=TRUE))),control.predictor=list(compute=TRUE),control.compute=list(waic=TRUE,cpo=TRUE,return.marginals.predictor=TRUE),num.threads="2:1")
  marg<-fit$marginals.linear.predictor[seq_len(nrow(z))]
  res<-data.table::data.table(state=s$state,estimate=vapply(marg,function(m)INLA::inla.emarginal(plogis,m),numeric(1)),lower=vapply(marg,function(m)plogis(INLA::inla.qmarginal(.025,m)),numeric(1)),upper=vapply(marg,function(m)plogis(INLA::inla.qmarginal(.975,m)),numeric(1)),direct_supported=ok)
  write_tab(res,cfg,paste0(name,"_",kind));saveRDS(fit,file.path(cfg$out,paste0(name,"_",kind,".rds")))
 }
}
finish <- function(cfg){if(exists("finish_publication"))finish_publication(cfg);writeLines(capture.output(sessionInfo()),file.path(cfg$out,"sessionInfo.txt"));writeLines(c("Completed requested mode.",if(cfg$mode=="audit")"Audit only: no inferential model fitted."else"Outputs require prespecified checks before interpretation.",if(cfg$bootstrap<500)"Fewer than 500 bootstrap replicates: validation run, not final inference."else""),file.path(cfg$out,"STATUS.txt"))}

source(file.path(.sap_r_dir,"covariates.R"))
source(file.path(.sap_r_dir,"publication.R"))

source(file.path(.sap_r_dir,"checked_ridge.R"))
