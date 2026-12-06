# All exported estimates come from the analysis objects, never hand-entered results.
pub_dir<-function(cfg){p<-file.path(cfg$out,"publication");dir.create(p,showWarnings=FALSE,recursive=TRUE);p}
pub_caption<-function(cfg)paste(if(isTRUE(cfg$synthetic))"SYNTHETIC SOFTWARE TEST; NOT NDHS RESULTS."else if(identical(cfg$mode,"audit"))"Data audit; not final inferential results."else"NDHS secondary analysis.", "Survey weights, strata and PSU clustering used where applicable. Intervals are 95%; estimator and denominator are specified in the SAP. NA denotes missing, unsupported or suppressed inference.")
save_figure<-function(p,cfg,name,width=7.2,height=5.5){
 need(c("ggplot2","svglite","ragg"));out<-pub_dir(cfg)
 p<-p+ggplot2::theme(plot.margin=ggplot2::margin(10,14,10,14),plot.caption=ggplot2::element_text(size=8))
 if(isTRUE(cfg$synthetic))p<-p+ggplot2::labs(subtitle="SYNTHETIC SOFTWARE TEST - NOT NDHS RESULTS")
 ggplot2::ggsave(file.path(out,paste0(name,".pdf")),p,width=width,height=height,device=grDevices::cairo_pdf)
 ggplot2::ggsave(file.path(out,paste0(name,".svg")),p,width=width,height=height,device=svglite::svglite)
 ggplot2::ggsave(file.path(out,paste0(name,".png")),p,width=width,height=height,dpi=300,device=ragg::agg_png,bg="white")
 ggplot2::ggsave(file.path(out,paste0(name,".tiff")),p,width=width,height=height,dpi=600,device=ragg::agg_tiff,compression="lzw",bg="white")
}
html_escape<-function(x){x<-gsub("&","&amp;",as.character(x),fixed=TRUE);x<-gsub("<","&lt;",x,fixed=TRUE);gsub(">","&gt;",x,fixed=TRUE)}
render_publication_table<-function(x,cfg,name,title=NULL,caption=NULL){
 if(!nrow(x))return(invisible(NULL));out<-pub_dir(cfg);z<-as.data.frame(x)
 # Preserve machine-readable numbers separately; these are display-only formats.
 for(v in names(z))z[[v]]<-if(is.numeric(z[[v]]))ifelse(is.na(z[[v]]),"NA",formatC(z[[v]],format="fg",digits=4))else ifelse(is.na(z[[v]]),"NA",as.character(z[[v]]))
 title<-title%||%tools::toTitleCase(gsub("_"," ",name));caption<-caption%||%pub_caption(cfg)
 if(nrow(z)>40)title<-paste("Supplementary table:",title)
 cols<-gsub("_"," ",names(z));rows<-lapply(seq_len(nrow(z)),function(i)unname(as.list(z[i,,drop=FALSE])))
 body<-paste(vapply(rows,function(v)paste0("<tr>",paste0("<td>",html_escape(unlist(v)),"</td>",collapse=""),"</tr>"),character(1)),collapse="\n")
 html<-paste0('<!doctype html><meta charset="utf-8"><style>body{font:12pt Arial;margin:28px}table{border-collapse:collapse;font-size:10pt}th,td{padding:5px 10px;text-align:left;border-bottom:1px solid #bbb}thead{display:table-header-group}h1{font-size:16pt}@media print{body{margin:0}}</style><h1>',html_escape(title),'</h1><p>',html_escape(caption),'</p><table><thead><tr>',paste0("<th>",html_escape(cols),"</th>",collapse=""),"</tr></thead><tbody>",body,"</tbody></table>")
 writeLines(html,file.path(out,paste0(name,".html")))
 payload<-list(title=title,caption=caption,columns=unname(as.list(cols)),rows=rows)
 f<-file.path(out,paste0(name,"_table.json"));jsonlite::write_json(payload,f,auto_unbox=TRUE,na="null")
 status<-system2("python3",c(shQuote(file.path(.sap_r_dir,"publication_docx.py")),shQuote(f),shQuote(file.path(out,paste0(name,".docx")))),stdout=TRUE,stderr=TRUE)
 if(!is.null(attr(status,"status")))stop("Editable table export failed: ",paste(status,collapse="\n"))
}
manuscript_result<-function(x,cfg,name){
 z<-data.table::copy(data.table::as.data.table(x));if(!nrow(z))return(invisible(NULL))
 if("change"%in%names(z))z$estimate<-z$change
 if("odds_ratio"%in%names(z))z$estimate<-z$odds_ratio
 if(all(c("estimate","lower","upper")%in%names(z))){
  if("state"%in%names(z)&&any(z$state=="national"))z<-z[state=="national"]
  if("term"%in%names(z)&&any(grepl("^national:",z$term)))z<-z[grepl("^national:",term)]
  if("inference_released"%in%names(z))z<-z[inference_released%in%TRUE]
  z<-z[is.finite(estimate)];if(!nrow(z))return(invisible(NULL))
  labels<-intersect(c("year","outcome","term","state"),names(z));if(!length(labels))return(invisible(NULL))
  z$label<-apply(as.data.frame(z[,..labels]),1,paste,collapse=" | ")
  p<-ggplot2::ggplot(z,ggplot2::aes(x=estimate,y=reorder(label,estimate)))+ggplot2::geom_segment(ggplot2::aes(x=lower,xend=upper,yend=reorder(label,estimate)),na.rm=TRUE)+ggplot2::geom_point(colour="#166b55",size=2)+ggplot2::theme_bw(base_size=10)+ggplot2::labs(x="Estimate (native scale); 95% interval",y=NULL,title=tools::toTitleCase(gsub("_"," ",name)))
  save_figure(p,cfg,paste0("Figure_",name),height=max(4,min(14,.22*nrow(z)+2)))
 }
}
publication_cohort<-function(d,cfg,outcome){
 need("ggplot2")
 source_ok<-if("analysis_record"%in%names(d))d$analysis_record%in%TRUE else rep(TRUE,nrow(d))
 flow<-d[,.(source_records=sum(source_ok[.I]),eligible=sum(eligible%in%TRUE),classified=sum(eligible%in%TRUE&!is.na(get(outcome)))),by=year]
 flow[,excluded:=source_records-eligible];flow[,unclassified:=eligible-classified]
 data.table::fwrite(flow,file.path(pub_dir(cfg),"Figure1_flow_counts.csv"));render_publication_table(flow,cfg,"Table_cohort_flow",caption=paste(pub_caption(cfg),"Source units are PR members, IR women, KR births or BR-linked living daughters as appropriate; FGM variance placeholders are excluded."))
 nodes<-data.table::rbindlist(lapply(seq_len(nrow(flow)),function(i){a<-flow[i];data.table::data.table(year=a$year,x=c(0,0,0,1.3,1.3),y=c(3,2,1,2.7,1.5),label=c(paste("Source records",a$source_records,sep="\n"),paste("Study eligible",a$eligible,sep="\n"),paste("Classified:",outcome,a$classified,sep="\n"),paste("Outside eligibility",a$excluded,sep="\n"),paste("Unclassified",a$unclassified,sep="\n")))}))
 p<-ggplot2::ggplot(nodes)+ggplot2::geom_segment(data=unique(nodes[,.(year)]),x=0,xend=0,y=2.8,yend=2.2,arrow=grid::arrow(length=grid::unit(.12,"inches")))+ggplot2::geom_segment(data=unique(nodes[,.(year)]),x=0,xend=0,y=1.8,yend=1.2,arrow=grid::arrow(length=grid::unit(.12,"inches")))+ggplot2::geom_segment(data=unique(nodes[,.(year)]),x=0,xend=1,y=2.7,yend=2.7,arrow=grid::arrow(length=grid::unit(.1,"inches")))+ggplot2::geom_segment(data=unique(nodes[,.(year)]),x=0,xend=1,y=1.5,yend=1.5,arrow=grid::arrow(length=grid::unit(.1,"inches")))+ggplot2::geom_label(ggplot2::aes(x=x,y=y,label=label),size=3,lineheight=1.1,fill="white")+ggplot2::facet_wrap(~year,ncol=2)+ggplot2::coord_cartesian(xlim=c(-.6,2),ylim=c(.5,3.5),clip="off")+ggplot2::theme_void()+ggplot2::labs(title="Figure 1. Study cohort construction")
 save_figure(p,cfg,"Figure1_cohort_flow",width=9,height=if(nrow(flow)>2)8 else 4.5)
 variables<-intersect(c("age","sex","urban","wealth","education","marital","employed","media","insured","hhsize","under5_count","rooms","head_age","head_sex","maternal_age","maternal_fgm","religion","ethnicity","water","sanitation","fuel","state","zone","birth_order","birth_interval","facility","caesarean","perceived_size","anc_visits","diarrhoea","fever","cough","dewormed","breastfeeding","hc70","hc71","hc72","maternal_linked"),names(d))
 covariate_audit(d,cfg,variables)
 des<-survey_design(d);tab<-list()
 continuous<-c("age","hhsize","under5_count","rooms","head_age","maternal_age","birth_order","birth_interval","anc_visits","hc70","hc71","hc72")
 for(y in unique(d$year))for(v in setdiff(variables,"state")){
  ix<-d$year==y&d$eligible%in%TRUE;zz<-subset(des,ix);zz$variables$.x<-d[[v]][ix]
  if(v%in%continuous){q<-tryCatch(survey::svymean(~.x,zz,na.rm=TRUE),error=function(e)NULL);if(!is.null(q))tab[[length(tab)+1]]<-data.table::data.table(year=y,variable=v,level="Mean",n=sum(!is.na(d[[v]][ix])),estimate=as.numeric(coef(q)),se=as.numeric(survey::SE(q)),unit="Original units")}
  else for(k in sort(unique(as.character(d[[v]][ix][!is.na(d[[v]][ix])])))){zz$variables$.z<-ifelse(is.na(zz$variables$.x),NA_real_,as.numeric(as.character(zz$variables$.x)==k));q<-survey::svymean(~.z,zz,na.rm=TRUE);tab[[length(tab)+1]]<-data.table::data.table(year=y,variable=v,level=k,n=sum(as.character(d[[v]][ix])==k,na.rm=TRUE),estimate=100*as.numeric(coef(q)),se=100*as.numeric(survey::SE(q)),unit="Percent among nonmissing")}
 }
 if(length(tab)){t<-data.table::rbindlist(tab);t$level<-display_level(t$variable,t$level);t[,c("lower","upper"):=list(estimate-1.96*se,estimate+1.96*se)];data.table::fwrite(t,file.path(pub_dir(cfg),"Table1_characteristics.csv"));render_publication_table(t,cfg,"Table1_characteristics")}
}
secondary_associations<-function(d,cfg,outcome,variables){
 variables<-intersect(variables,names(d));d<-data.table::copy(d)
 cats<-intersect(variables,c("sex","urban","wealth","education","marital","employed","media","insured","head_sex","maternal_fgm","religion","ethnicity","water","sanitation","fuel","zone"))
 for(v in cats)d[[v]]<-factor(d[[v]])
 usable<-variables[vapply(variables,function(v)data.table::uniqueN(d[[v]][d$eligible%in%TRUE],na.rm=TRUE)>1,logical(1))]
 complete<-d$eligible%in%TRUE&complete.cases(d[,c(outcome,usable),with=FALSE])
 write_tab(d[,.(eligible=sum(eligible%in%TRUE),complete=sum(complete[.I])),by=year],cfg,"secondary_model_denominator")
 if(sum(complete)<200||sum(d[[outcome]][complete]==1)<30){writeLines("Insufficient complete cases/events; secondary model not fitted.",file.path(pub_dir(cfg),"secondary_model_not_fitted.txt"));return(invisible(NULL))}
 des<-survey_design(d);z<-subset(des,complete);formula<-reformulate(c(usable,if(length(unique(d$year))>1)"factor(year)"),outcome)
 fit<-survey::svyglm(formula,z,family=quasibinomial());if(!fit$converged)stop("Secondary association model failed")
 cc<-summary(fit)$coefficients
 t<-data.table::data.table(term=rownames(cc),log_odds=cc[,1],se=cc[,2],odds_ratio=exp(cc[,1]),lower=exp(cc[,1]-1.96*cc[,2]),upper=exp(cc[,1]+1.96*cc[,2]))
 write_tab(t,cfg,"secondary_associations");saveRDS(fit,file.path(cfg$out,"secondary_associations.rds"))
}
write_concept_dag<-function(cfg,study){
 specs<-switch(study,
 disability=list(labels=c("Age / sex","Life-course context","Functional difficulty","Current socioeconomic status","Proxy reporting","Observed disability"),edges=rbind(c(1,3),c(2,3),c(2,4),c(3,4),c(3,6),c(5,6))),
 anaemia=list(labels=c("Background covariates","Health / nutrition history","True haemoglobin","Biomarker response","Measured haemoglobin","Threshold-defined anaemia"),edges=rbind(c(1,2),c(1,3),c(2,3),c(1,4),c(3,5),c(4,5),c(5,6))),
 birthweight=list(labels=c("Measured covariates X","Unmeasured fetal health U","True low birthweight Y","Recording R","Reported birthweight","Measured care context"),edges=rbind(c(1,3),c(1,4),c(2,3),c(2,4),c(3,4),c(3,5),c(4,5),c(1,6),c(6,4))),
 menstrual=list(labels=c("Socioeconomic context","Preferences / constraints","Materials reported","Privacy reported","Composite definition","Module participation"),edges=rbind(c(1,3),c(1,4),c(2,3),c(3,5),c(4,5),c(1,6))),
 fgm=list(labels=c("Maternal / social context","Maternal cutting status","Daughter event time","Current daughter age","Awareness / reporting","Observed cutting status"),edges=rbind(c(1,2),c(1,3),c(2,3),c(1,5),c(3,6),c(4,6),c(5,6))))
 # These are explicit assumptions/measurement diagrams, not identified causal adjustment sets.
 nodes<-data.frame(id=1:6,label=specs$labels,x=c(0,0,1.8,1.8,3.6,3.6),y=c(2,0,2,0,2,0))
 e<-data.frame(from=specs$edges[,1],to=specs$edges[,2])
 adj<-split(e$to,e$from);visit<-function(k,path=integer()){if(k%in%path)stop("Cycle in conceptual DAG");for(j in adj[[as.character(k)]])visit(j,c(path,k))};for(i in 1:6)visit(i)
 e$x<-nodes$x[e$from];e$y<-nodes$y[e$from];e$xend<-nodes$x[e$to];e$yend<-nodes$y[e$to]
 dx<-e$xend-e$x;dy<-e$yend-e$y;len<-sqrt(dx^2+dy^2);e$x<-e$x+.40*dx/len;e$y<-e$y+.20*dy/len;e$xend<-e$xend-.65*dx/len;e$yend<-e$yend-.35*dy/len
 nodes$label<-vapply(nodes$label,function(s)paste(strwrap(s,20),collapse="\n"),character(1))
 p<-ggplot2::ggplot()+ggplot2::geom_segment(data=e,ggplot2::aes(x=x,y=y,xend=xend,yend=yend),arrow=grid::arrow(length=grid::unit(.15,"inches")),linewidth=.5)+ggplot2::geom_label(data=nodes,ggplot2::aes(x=x,y=y,label=label),size=3.1,fill="white")+ggplot2::coord_cartesian(xlim=c(-.6,4.2),ylim=c(-.5,2.5),clip="off")+ggplot2::theme_void()+ggplot2::labs(title="Conceptual DAG / measurement assumptions",caption="Arrows are hypotheses or measurement relations, not estimated causal effects.\nPrimary estimands remain descriptive/predictive; arrows require substantive review.")
 save_figure(p,cfg,"FigureS1_conceptual_DAG",width=9,height=5)
 writeLines(c("digraph assumptions {",paste0(" n",nodes$id,' [label="',gsub("\n"," ",nodes$label),'"];'),paste0(" n",e$from," -> n",e$to,";"),"}"),file.path(pub_dir(cfg),"FigureS1_conceptual_DAG.dot"))
 data.table::fwrite(e[,c("from","to")],file.path(pub_dir(cfg),"FigureS1_DAG_edges.csv"))
}
finish_publication<-function(cfg){
 paths<-list.files(pub_dir(cfg),full.names=TRUE);manifest<-data.frame(file=basename(paths),bytes=file.info(paths)$size)
 data.table::fwrite(manifest,file.path(pub_dir(cfg),"publication_manifest.csv"))
 writeLines(c("# Publication output notes",pub_caption(cfg),"Editable DOCX/HTML tables; vector PDF/SVG figures; 600 dpi LZW TIFF and 300 dpi PNG previews.","Large tables are supplementary candidates. Select at most 8 main display items for Scientific Reports; do not submit every generated diagnostic.","Final captions, institutional approval, disclosure and scientific interpretation remain author responsibilities."),file.path(pub_dir(cfg),"PUBLICATION_README.md"))
}

# Human-readable display labels; raw analysis codes remain in source dictionaries.
display_level<-function(variable,level){
 maps<-list(sex=c("1"="Male","2"="Female"),head_sex=c("1"="Male","2"="Female"),urban=c("0"="Rural","1"="Urban"),education=c("0"="No education","1"="Primary","2"="Secondary","3"="Higher"),wealth=c("1"="Poorest","2"="Poorer","3"="Middle","4"="Richer","5"="Richest"),marital=c("0"="Never in union","1"="Married","2"="Living with partner","3"="Widowed","4"="Divorced","5"="Separated"))
 for(v in c("employed","media","insured","electricity","maternal_fgm","facility","caesarean","diarrhoea","fever","cough","dewormed","breastfeeding","maternal_linked"))maps[[v]]<-c("0"="No","1"="Yes")
 vapply(seq_along(level),function(i){a<-maps[[variable[i]]];if(!is.null(a)&&level[i]%in%names(a))unname(a[level[i]])else level[i]},character(1))
}
prediction_figures<-function(frame,z,p,cfg,name){
 # Fixed probability bins; design-based intervals for observed proportions, conditional on predictions.
 des<-survey_design(frame);cal<-list();curves<-list()
 for(k in colnames(p)){
  bin<-cut(p[,k],seq(0,1,.1),include.lowest=TRUE)
  for(b in levels(bin)){
   jj<-which(bin==b);if(length(jj)<25||data.table::uniqueN(z$psu[jj])<2)next
   ix<-seq_len(nrow(frame))%in%z$frame_index[jj];dd<-subset(des,ix)
   dd$variables$.y<-z$anaemia[match(which(ix),z$frame_index)];q<-survey::svymean(~.y,dd)
   cal[[length(cal)+1]]<-data.table::data.table(model=k,bin=b,n=length(jj),predicted=wm(p[jj,k],z$w[jj]),observed=as.numeric(coef(q)),se=as.numeric(survey::SE(q)))
  }
  a<-data.table::data.table(p=p[,k],pos=z$w*z$anaemia,neg=z$w*(1-z$anaemia))[,.(pos=sum(pos),neg=sum(neg)),by=p][order(-p)]
  a[,c("tpr","fpr"):=list(cumsum(pos)/sum(pos),cumsum(neg)/sum(neg))]
  curves[[k]]<-data.table::rbindlist(list(data.table::data.table(tpr=0,fpr=0),a[,.(tpr,fpr)]))[,model:=k]
 }
 if(length(cal)){
  a<-data.table::rbindlist(cal);a[,c("lower","upper"):=list(pmax(0,observed-1.96*se),pmin(1,observed+1.96*se))]
  write_tab(a,cfg,paste0(name,"_calibration"))
  g<-ggplot2::ggplot(a,ggplot2::aes(predicted,observed,colour=model))+ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),width=.01)+ggplot2::geom_line()+ggplot2::geom_point()+ggplot2::coord_equal(xlim=c(0,1),ylim=c(0,1))+ggplot2::theme_bw()+ggplot2::labs(x="Weighted predicted probability",y="Observed anaemia proportion (95% CI)",title=paste("Calibration:",name))
  save_figure(g,cfg,paste0("Figure_",name,"_calibration"))
 }
 a<-data.table::rbindlist(curves);write_tab(a,cfg,paste0(name,"_roc_points"))
 g<-ggplot2::ggplot(a,ggplot2::aes(fpr,tpr,colour=model))+ggplot2::geom_path()+ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+ggplot2::coord_equal()+ggplot2::theme_bw()+ggplot2::labs(x="Weighted false-positive rate",y="Weighted true-positive rate",title=paste("ROC:",name))
 save_figure(g,cfg,paste0("Figure_",name,"_roc"))
}
