# Harmonisation is based on labelled categories, never on pooled country-specific codes.
valid_num<-function(r,v,lo=-Inf,hi=Inf){if(!v%in%names(r))return(rep(NA_real_,nrow(r)));z<-num(r[[v]]);z[!is.finite(z)|z<lo|z>hi]<-NA_real_;z}
label_value<-function(r,v){if(!v%in%names(r))return(rep(NA_character_,nrow(r)));z<-tolower(as.character(haven::as_factor(r[[v]])));z[is.na(r[[v]])|grepl("don't know|dont know|missing|not a de|special|^na ",z)]<-NA_character_;z}
group_labels<-function(x,rules){out<-rep("other",length(x));for(k in rev(names(rules)))out[!is.na(x)&grepl(rules[[k]],x)]<-k;out[is.na(x)]<-NA_character_;out}
household_fields<-function(prefix="hv")if(prefix=="hv")c("hv270","hv009","hv014","hv216","hv219","hv220","hv201","hv205","hv206","hv226")else c("v190","v136","v113","v116","v119","v161")
add_household<-function(d,r,prefix="hv"){
 hp<-prefix=="hv"
 d$wealth<-valid_num(r,if(hp)"hv270"else"v190",1,5);d$hhsize<-valid_num(r,if(hp)"hv009"else"v136",1,1000)
 d$electricity<-valid_num(r,if(hp)"hv206"else"v119",0,1)
 d$water<-group_labels(label_value(r,if(hp)"hv201"else"v113"),list(piped="piped|tap",borehole="tube|bore",well_spring="well|spring",surface="river|dam|lake|pond|stream|canal",packaged_delivered="bottled|sachet|tanker|cart",rain="rain"))
 d$sanitation<-group_labels(label_value(r,if(hp)"hv205"else"v116"),list(flush="flush",pit="pit|latrine",none="no facility|bush|field|open defec",compost="compost"))
 d$fuel<-group_labels(label_value(r,if(hp)"hv226"else"v161"),list(clean="electric|solar|liquefied|liquified|lpg|natural gas|piped gas|biogas|ethanol",kerosene="kerosene|paraffin",solid="coal|charcoal|wood|straw|shrub|grass|crop|dung|biomass|pellet|sawdust|garbage|plastic",none="no food"))
 if(hp){d$under5_count<-valid_num(r,"hv014",0,100);d$rooms<-valid_num(r,"hv216",0,100);d$head_sex<-valid_num(r,"hv219",1,2);d$head_age<-valid_num(r,"hv220",10,95)}
 d
}
woman_fields<-c("v012","v106","v130","v131","v501","v714","v157","v158","v159","v481")
add_woman<-function(d,r){
 d$maternal_age<-valid_num(r,"v012",15,49);d$education<-valid_num(r,"v106",0,3);d$marital<-valid_num(r,"v501",0,5)
 d$employed<-valid_num(r,"v714",0,1);d$insured<-valid_num(r,"v481",0,1)
 media<-sapply(c("v157","v158","v159"),function(v)valid_num(r,v,0,3))
 d$media<-ifelse(rowSums(media>0,na.rm=TRUE)>0,1,ifelse(rowSums(!is.na(media))==3,0,NA_real_))
 d$religion<-group_labels(label_value(r,"v130"),list(christian="christian|catholic",muslim="islam|muslim",traditional="traditional"))
 d$ethnicity<-group_labels(label_value(r,"v131"),list(hausa_fulani="hausa|fulani",igbo="igbo|ibo",yoruba="yoruba"))
 d
}
# A reusable training-only encoding contract: unseen nominal values map to an explicit level.
fit_encoding<-function(d,numeric_vars,categorical_vars){
 missing<-setdiff(c(numeric_vars,categorical_vars),names(d));if(length(missing))stop("Missing planned predictors: ",paste(missing,collapse=", "))
 med<-vapply(numeric_vars,function(v){z<-median(d[[v]],na.rm=TRUE);if(!is.finite(z))0 else z},numeric(1))
 lev<-setNames(lapply(categorical_vars,function(v)sort(unique(c(as.character(d[[v]][!is.na(d[[v]])]),"Missing","Unseen")))),categorical_vars)
 list(numeric=numeric_vars,categorical=categorical_vars,medians=med,levels=lev,all_missing=numeric_vars[vapply(numeric_vars,function(v)all(is.na(d[[v]])),logical(1))])
}
apply_encoding<-function(d,contract){
 out<-data.frame(row.names=seq_len(nrow(d)))
 for(v in contract$numeric){x<-d[[v]];out[[paste0(v,"_missing")]]<-as.numeric(is.na(x));x[is.na(x)]<-contract$medians[v];out[[v]]<-x}
 for(v in contract$categorical){
  x<-as.character(d[[v]]);x[is.na(x)]<-"Missing";x[!x%in%contract$levels[[v]]]<-"Unseen"
  for(k in contract$levels[[v]])out[[paste0(v,"__",make.names(k))]]<-as.numeric(x==k)
 }
 names(out)<-make.names(names(out),unique=TRUE);out
}
covariate_audit<-function(d,cfg,variables){
 variables<-intersect(variables,names(d))
 tab<-data.table::rbindlist(lapply(variables,function(v)d[eligible%in%TRUE,.(n=.N,missing=sum(is.na(get(v))),missing_percent=100*mean(is.na(get(v))),distinct=data.table::uniqueN(get(v),na.rm=TRUE)),by=year][,variable:=v]))
 write_tab(tab,cfg,"covariate_availability");invisible(tab)
}
