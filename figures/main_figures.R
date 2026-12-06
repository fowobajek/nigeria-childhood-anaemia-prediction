# Render Figures 1–3 from saved aggregate CSVs without accessing records or models.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript figures/main_figures.R ORIGINAL_RESULTS SENSITIVITY_RESULTS OUTPUT_DIRECTORY", call. = FALSE)
}
old <- normalizePath(args[1], mustWork = TRUE)
new <- normalizePath(args[2], mustWork = TRUE)
dest <- args[3]
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(dest)) stop("Unable to create the figure output directory.")
locations <- c(old, new)
pal <- c("#126169","#A74723")
for (ext in c("png","pdf")) {
  target <- file.path(dest,paste0("Figure_1.",ext))
  if (ext=="png") png(target, width=8, height=4.4, units="in",res=320) else pdf(target,width=8,height=4.4)
  par(mar=rep(.4,4), xaxs="i",yaxs="i",family="sans");plot.new();plot.window(xlim=c(0,10),ylim=c(0,6))
  for(i in 1:2){
    xx<-c(2.5,7.5)[i]; yr<-c(2018,2024)[i]
    a<-read.csv(file.path(old,paste0("cohort_stages_",yr,".csv")));n<-setNames(a$N,a$stage); fmt<-function(z)format(z,big.mark=",",trim=TRUE)
    nodes<-c(paste0("Household roster: ",fmt(sum(n))),paste0("Biomarker-eligible children: ",fmt(n["Eligible classified Hb"]+n["Eligible without classified Hb"])),paste0("Valid haemoglobin: ",fmt(n["Eligible classified Hb"])))
    text(xx,5.62,c("2018  |  Development","2024  |  Temporal validation")[i],font=2,col=pal[i],cex=1.05)
    yy<-c(4.91,2.55,.65)
    for(j in 1:3){rect(xx-2.25,yy[j]-.32,xx+2.25,yy[j]+.32,col=c("#EAF3F2","#FBF0E9")[i],border=pal[i]);text(xx,yy[j],nodes[j],cex=.91,font=2)}
    for(j in 1:2)arrows(xx-2.0,yy[j]-.35,xx-2.0,yy[j+1]+.36,length=.08,col=pal[i],lwd=1.4)
    text(xx-1.82,3.75,paste0("Outside selected households: ",fmt(n["Outside biomarker household selection"]),"\nDid not stay the previous night: ",fmt(n["Not de facto"]),"\nOutside age or sex criteria: ",fmt(n["Outside age/sex eligibility"])),adj=c(0,.5),cex=.75)
    text(xx-1.8,1.58,paste0("Without valid haemoglobin: ",fmt(n["Eligible without classified Hb"])),adj=0,cex=.78)
  };dev.off()
}
settings<-c("development_cluster_cv","development_leave_zone_out","external_2024","external_2024_threshold_shift")
labs<-c("2018  |  Cluster folds","2018  |  Held-out zones","2024  |  Legacy definition","2024  |  Threshold change")
points<-do.call(rbind,lapply(1:2,function(i) do.call(rbind,lapply(seq_along(settings),function(j){
 q<-subset(read.csv(file.path(locations[i],paste0(settings[j],".csv"))),term=="forest_minus_logistic_brier");transform(q,y=(5-j)+c(.12,-.12)[i],spec=c("Original","Post hoc")[i])}))))
theme_p<-theme_classic(base_size=12)+theme(legend.position="bottom",text=element_text(colour="#193136"),strip.background=element_blank(),strip.text=element_text(face="bold"))
p<-ggplot(points,aes(estimate,y,color=spec,shape=spec))+geom_vline(xintercept=0,linetype=2,color="grey50")+geom_segment(aes(x=lower,xend=upper,yend=y),linewidth=.7)+geom_point(size=3)+scale_y_continuous(breaks=4:1,labels=labs,limits=c(.5,4.55))+scale_color_manual(values=c(Original=pal[1],"Post hoc"=pal[2]))+labs(x="Difference in Brier score (random forest minus ridge)",y=NULL,color=NULL,shape=NULL)+theme_p
cal<-read.csv(file.path(old,"external_2024_calibration.csv"))
cal$model<-factor(cal$model,levels=c("logistic","forest"),labels=c("Ridge logistic regression","Random forest"))
g<-ggplot(cal,aes(predicted,observed))+geom_abline(slope=1,intercept=0,colour="grey55",linetype=2)+geom_line(colour=pal[1]) + geom_errorbar(aes(ymin=lower,ymax=upper),width=.015,colour=pal[1])+geom_point(size=2.2,colour=pal[1])+facet_wrap(~model)+coord_fixed(xlim=c(0,1),ylim=c(0,1))+scale_x_continuous(breaks=seq(0,1,.25))+scale_y_continuous(breaks=seq(0,1,.25))+labs(x="Mean predicted probability",y="Observed proportion with anaemia")+theme_p
for (j in 2:3) for (ext in c("png","pdf")) ggsave(file.path(dest,paste0("Figure_",j,".",ext)),list(p,g)[[j-1]],width=8,height=if(j==2)3.8 else 4.1,dpi=320,bg="white")
