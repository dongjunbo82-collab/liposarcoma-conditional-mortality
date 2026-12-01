# Figure 1. Conditional mortality across histology-site groups.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
p <- Sys.getenv("LPS_OUTPUT_DIR", unset = "outputs/population_study")
dest <- file.path(p, "figures")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
# Figure contract: the five-year survivor mortality burden varies across joint
# populations, with uncertainty and follow-up support visible for every group.
# Quantitative comparison grid; same original AJ estimates, no model predictions.
# Both endpoint panels use the same 0–75% linear percentage scale.
d<-fread(file.path(p,'primary_conditional_risks.csv'))
d<-d[kind=='Subtype x site' & landmark==5 & horizon==3 & outcome%chin%c('Cancer','Other')]
groups<-as.vector(t(outer(c('Well-differentiated','Dedifferentiated','Myxoid/round cell','Pleomorphic'),c('Retroperitoneum','Extremity','Trunk/pelvis soft tissue'),paste,sep=' | ')))
d[,y:=13-match(group,groups)]
meta<-unique(d[,.(group,y,n,cancer_events,other_events,observed_beyond_horizon,sparse)])
meta[,label:=vapply(strsplit(group,' | ',fixed=TRUE),function(v)paste(v[1],sub(' soft tissue','',v[2]),sep='\n'),character(1))]
meta[,support:=sprintf('N=%s; deaths %s/%s; beyond=%s%s',format(n,big.mark=',',trim=TRUE),cancer_events,other_events,observed_beyond_horizon,ifelse(sparse,' *',''))]
meta[,label:=paste(label,support,sep='\n')]
focus_groups <- c('Well-differentiated | Retroperitoneum', 'Well-differentiated | Extremity')
meta[,focus:=group %chin% focus_groups]
d[,focus:=group %chin% focus_groups]
meta[focus == TRUE, label:=paste(sub('\n', ' - ', sub('\n[^\n]+$', '', label)), sprintf('Cancer deaths: %s/%s; other: %s\nBeyond: %s%s', cancer_events, format(n,big.mark=',',trim=TRUE),other_events,observed_beyond_horizon,ifelse(sparse,' *','')),sep='\n')]
base<-theme_classic(base_size=8,base_family='Arial')+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text.y=element_blank(),axis.title.y=element_blank(),plot.title=element_text(size=9,face='bold'),plot.margin=margin(4,5,4,2))
left<-ggplot(meta,aes(0,y,label=label))+annotate('rect',xmin=-Inf,xmax=Inf,ymin=10.5,ymax=12.5,fill='#EEF2F5')+geom_text(aes(fontface=ifelse(focus,'bold','plain')),hjust=0,size=2.5,lineheight=.94)+scale_x_continuous(limits=c(0,1))+scale_y_continuous(limits=c(.45,12.8),expand=c(0,0))+labs(title='Joint population and support')+theme_void(base_family='Arial')+theme(plot.title=element_text(size=8.5,face='bold'),plot.margin=margin(4,0,4,0))
panel<-function(endpoint,col,lim,title){
 zz<-d[outcome==endpoint]
 ggplot(zz,aes(estimate*100,y))+annotate('rect',xmin=-Inf,xmax=Inf,ymin=10.5,ymax=12.5,fill='#EEF2F5')+geom_vline(xintercept=0,colour='grey80',linewidth=.3)+
  geom_segment(aes(x=lower*100,xend=upper*100,yend=y),linewidth=.5,colour=col)+
  geom_point(aes(shape=sparse),size=2,colour=col)+
  geom_text(aes(x=lim*.5,y=y-.34,fontface=ifelse(focus,'bold','plain'),label=sprintf('%.2f (%.2f-%.2f)',100*estimate,100*lower,100*upper)),size=2.45,colour='black')+
  scale_shape_manual(values=c('FALSE'=16,'TRUE'=1),guide='none')+
  scale_x_continuous(limits=c(0,lim),breaks=c(0,25,50,75),expand=expansion(mult=c(.02,.02)))+
  scale_y_continuous(limits=c(.45,12.8),expand=c(0,0))+labs(x='Three-year mortality (%)',title=title)+base
}
fig<-left+panel('Cancer','#A33A35',75,'Cancer death')+panel('Other','#276789',75,'Other-cause death')+plot_layout(widths=c(1.55,1,1))+
 plot_annotation(caption='Point estimates and pointwise 95% bootstrap intervals; labels give risk (95% interval).\nShaded rows identify the focal comparison. Deaths are within 3 years;\nother = other-cause deaths; beyond = observed beyond 3 years. * / hollow points: limited support, not absence of information.',theme=theme(plot.caption=element_text(size=6.5,hjust=0,family='Arial')))


ggsave(file.path(dest,'figure_1.tiff'),fig,width=174,height=190,units='mm',dpi=600,compression='lzw')
ggsave(file.path(dest,'figure_1.png'),fig,width=174,height=190,units='mm',dpi=170)
ggsave(file.path(dest,'figure_1.svg'),fig,width=174,height=190,units='mm',device=svglite::svglite)
fwrite(d,file.path(dest,'forest_source.csv'))
cat('Figure 1 exported.\n')
