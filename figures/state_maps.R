# Render the two supplementary pages from aggregate state estimates and boundaries.
suppressPackageStartupMessages({library(ggplot2);library(sf);library(ggrepel);library(cowplot)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript figures/state_maps.R ORIGINAL_RESULTS BOUNDARY_2018_ZIP BOUNDARY_2024_ZIP OUTPUT_PDF", call. = FALSE)
}
saved <- normalizePath(args[1], mustWork = TRUE)
archives <- setNames(normalizePath(args[2:3], mustWork = TRUE), c("2018", "2024"))
out <- args[4]
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(dirname(out))) stop("Unable to create the map output directory.")
canon<-function(x){x<-tolower(gsub('[^a-zA-Z0-9]','',x));x[grepl('abuja|^fct',x)]<-'fct';x}
names_pretty<-c(akwaibom='Akwa Ibom',crossriver='Cross River',fct='FCT')
load_shape<-function(y){
 zipfile<-archives[[as.character(y)]]
 layers<-unzip(zipfile,list=TRUE)$Name; layers<-layers[grepl('[.]shp$',layers)]
 shp<-do.call(rbind,lapply(layers,function(l)sf::st_read(paste0('/vsizip/',zipfile,'/',l),quiet=TRUE)))
 shp<-shp[shp$REGVAR=='shstate',];shp$id<-canon(shp$REGNAME);shp<-st_transform(st_make_valid(shp),6933)
 stopifnot(nrow(shp)==37L,anyDuplicated(shp$id)==0L);shp[order(shp$id),]
}
shapes<-list(load_shape(2018),load_shape(2024))
bb<-sf::st_bbox(do.call(rbind,shapes))
px<-(bb['xmax']-bb['xmin'])*.10;py<-(bb['ymax']-bb['ymin'])*.05
pal<-c('#eef7ef','#c6e4da','#8dcdbf','#52abac','#28858e','#125e71','#0a384c')
make_page<-function(y,s){
 tab<-read.csv(file.path(saved,paste0('standardised_anaemia_',y,'.csv')))
 nat<-tab[tab$state=='national',]; r<-tab[match(s$id,tab$state),];stopifnot(all(r$state==s$id),all(r$status=='standardised'),all(is.finite(r$lower)),all(is.finite(r$upper)))
 s$p<-100*r$estimate;d<-data.frame(x=st_coordinates(st_point_on_surface(st_geometry(s)))[,1],y=st_coordinates(st_point_on_surface(st_geometry(s)))[,2],id=tools::toTitleCase(s$id),value=s$p)
 pretty<-names_pretty[s$id];d$id[!is.na(pretty)]<-pretty[!is.na(pretty)]
 d$label<-sprintf('%s\n%.1f%%',d$id,d$value)
 p<-ggplot(s)+geom_sf(aes(fill=p),colour='#42696a',linewidth=.28)+
  geom_label_repel(data=d,aes(x=x,y=y,label=label),fontface='bold',size=2.75,lineheight=.94,fill='#fffffff2',colour='#143538',label.size=0,label.padding=grid::unit(.12,'lines'),box.padding=.25,point.padding=.1,force=2,max.overlaps=Inf,max.iter=70000,max.time=3,seed=71,min.segment.length=0,segment.colour='#23484a',segment.size=.32)+
  scale_fill_gradientn(colours=pal,limits=c(30,90),breaks=seq(30,90,10),name='Prevalence (%)',guide=guide_colourbar(direction='horizontal',title.position='top',barwidth=grid::unit(7.5,'cm'),barheight=grid::unit(.30,'cm')))+
  coord_sf(xlim=c(bb['xmin']-px,bb['xmax']+px),ylim=c(bb['ymin']-py,bb['ymax']+py),expand=FALSE,clip='off')+
  theme_void(base_size=12)+theme(legend.position='bottom',plot.margin=margin(7,5,0,9),legend.title=element_text(face='bold'))
 z<-data.frame(state=d$id,lo=100*r$lower,p=100*r$estimate,hi=100*r$upper)
 z<-z[order(z$state),];z$j<-rev(seq_len(nrow(z)));z$txt<-sprintf('%.1f  [%.1f, %.1f]',z$p,z$lo,z$hi)
 right<-ggplot(z,aes(y=j))+
  geom_hline(yintercept=z$j,colour='#e9edec',linewidth=.22)+geom_vline(xintercept=100*nat$estimate,colour='#8f735a',linetype=2,linewidth=.55)+
  geom_segment(aes(x=lo,xend=hi,yend=j),linewidth=.65,colour='#497b7a')+geom_point(aes(x=p),size=1.6,colour='#144e5a')+
  geom_text(aes(x=100,label=txt),hjust=0,size=3.1,colour='#173b43')+
  scale_x_continuous(breaks=c(20,40,60,80,100),limits=c(19,139),expand=c(0,0))+
  scale_y_continuous(breaks=z$j,labels=z$state,expand=expansion(add=.65))+
  labs(x='Prevalence (%)',y=NULL)+theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text.y=element_text(size=9.4,color='#253d43'),axis.text.x=element_text(size=8.5),plot.margin=margin(10,6,9,0))
 title<-sprintf('Childhood anaemia by state and the Federal Capital Territory, %d',y)
 sub<-sprintf('De facto children aged 6–59 months with valid legacy-adjusted haemoglobin. National standardised prevalence %.1f%% (95%% CI %.1f–%.1f%%).',100*nat$estimate,100*nat$lower,100*nat$upper)
 plot<-ggdraw()+draw_label(title,.035,.966,hjust=0,fontface='bold',size=20,color='#123945')+
  draw_label(sub,.035,.93,hjust=0,size=12,color='#34525b')+
  draw_label('Direct survey estimates',.039,.88,hjust=0,fontface='bold',size=13,color='#20434d')+
  draw_label('State estimates and pointwise 95% confidence intervals',.578,.88,hjust=0,fontface='bold',size=12,color='#20434d')+
  draw_plot(p,x=.01,y=.065,width=.55,height=.804)+draw_plot(right,x=.573,y=.06,width=.421,height=.800)+
  draw_label('Anaemia: legacy-adjusted haemoglobin <11.0 g/dL. Estimates use the 2018 age–sex distribution; the dashed line marks the national estimate. FCT: Federal Capital Territory.',.035,.037,hjust=0,size=9,color='#34525b')+
  draw_label(sprintf('Source: Nigeria Demographic and Health Survey %d, household-member recode and survey-specific administrative boundaries. Survey design accounted for in confidence intervals.',y),.035,.016,hjust=0,size=9,color='#34525b')
 print(plot)
}
grDevices::cairo_pdf(out,width=15.0,height=10.6,onefile=TRUE)
make_page(2018,shapes[[1]]);make_page(2024,shapes[[2]]);dev.off()
