# Five-year landmark joint-group analyses.
suppressPackageStartupMessages({library(data.table);library(survival)})
setDTthreads(1)
primary_dir <- Sys.getenv("LPS_OUTPUT_DIR", unset = "outputs/population_study")
out <- file.path(primary_dir, "joint_groups")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
x<-fread(file.path(primary_dir,'primary_analysis_cohort.csv'),colClasses=c(patient_id='character'))
x[,id:=.I];N<-nrow(x);stopifnot(N==12219,sum(x$time>60)==5980)
x[,attained:=age+5]
x[,era:=factor(fcase(year<=2009,'2004-2009',year<=2015,'2010-2015',default='2016-2018'),levels=c('2004-2009','2010-2015','2016-2018'))]
hist<-c('Well-differentiated','Dedifferentiated','Myxoid/round cell','Pleomorphic')
sites<-c('Retroperitoneum','Extremity','Trunk/pelvis soft tissue')
groups<-as.vector(t(outer(hist,sites,paste,sep=' | ')))
x[,joint:=paste(subtype,site,sep=' | ')]

# Composition is assessed in the actual five-year survivor populations.
z<-x[time>60 & joint%chin%groups]
composition<-z[,.(n=.N,attained_median=median(attained),attained_q1=quantile(attained,.25),attained_q3=quantile(attained,.75),
 female=sum(sex=='Female'),female_pct=100*mean(sex=='Female'),localized=sum(stage=='Localized'),regional=sum(stage=='Regional'),
 distant=sum(stage=='Distant'),unknown_stage=sum(stage=='Unknown'),era2004_2009=sum(year<=2009),era2010_2015=sum(year>=2010 & year<=2015),era2016_2018=sum(year>=2016),
 cancer_events=sum(event==1 & time<=96),other_events=sum(event==2 & time<=96),unknown_events=sum(event==3 & time<=96),
 censor_before=sum(event==0 & time<96),censor_at=sum(event==0 & time==96),beyond=sum(time>96)),by=.(joint,subtype,site)]
composition[,order:=match(joint,groups)];setorder(composition,order);composition[,order:=NULL]
fwrite(composition,file.path(out,'five_year_joint_composition.csv'))

# Reuse the existing, explicitly defined recorded-resection categories.
r<-fread(Sys.getenv('SEER_EXPORT','inputs/seer_export.tsv'),colClasses='character')
setnames(r,paste0('v',1:23));r[,rank:=fifelse(v10=='One primary only',1L,suppressWarnings(as.integer(sub('^(\\d+).*','\\1',v10))))]
r[,`:=`(yr=as.integer(v2),ord=.I)];setorder(r,v1,rank,yr,ord)
r<-r[!duplicated(v1),.(patient_id=v1,raw_year=yr,surg_old=v15,surg_new=v16)]
x<-merge(x,r,by='patient_id',sort=FALSE);setorder(x,id);stopifnot(identical(x$id,1:N),all(x$year==x$raw_year))
x[,sc:=suppressWarnings(as.integer(fifelse(year<=2022,surg_old,sub('^[AB]([0-9]{2})0$','\\1',surg_new))))]
x[,resection:=(site=='Retroperitoneum' & sc%in%c(30L,40L,60L)) | (site=='Extremity' & sc%in%c(25L,26L,30L,40L,41L,42L,50L,51L,52L,53L,54L))]
x[,nonmet:=stage%chin%c('Localized','Regional')]

# Every new descriptive estimate has the same future 36-month window and all competing causes.
cache<-list();add<-function(z,kind,group){
 z<-z[time>60]
 if(nrow(z))cache[[length(cache)+1]]<<-list(id=z$id,t=z$time-60,bin=as.integer(pmin(2*(z$time-60),73)),event=z$event,n=nrow(z),kind=kind,group=group)
}
for(s in sites[1:2]){
 add(x[site==s & nonmet & resection],'Recorded resection',s)
 for(h in hist)add(x[site==s & nonmet & resection & subtype==h],'Recorded resection histology',paste(h,s,sep=' | '))
}
alt_period<-function(y)fcase(y<=2006,'2004-2006',y<=2013,'2007-2013',y<=2018,'2014-2018',default='2019-2023')
alt<-x[subtype=='Well-differentiated' & site=='Extremity'];alt[,registration_period:=alt_period(year)]
fwrite(alt[,.(registered_n=.N,five_year_survivors=sum(time>60),median_age_at_diagnosis=as.numeric(median(age))),by=registration_period],file.path(out,'wd_extremity_registration_counts.csv'))
fwrite(alt[,.(registered_n=.N,five_year_survivors=sum(time>60)),by=year],file.path(out,'wd_extremity_yearly_counts.csv'))
for(period in c('2004-2006','2007-2013','2014-2018'))add(alt[registration_period==period],'WD extremity reportability period',period)

# AJ implementation uses the original event-before-censor tie convention.
calc<-function(cc,w){
 ww<-w[cc$id];cnt<-function(sel){a<-numeric(73);if(any(sel)){v<-rowsum(ww[sel],cc$bin[sel],reorder=FALSE);a[as.integer(rownames(v))]<-v[,1]};a}
 risk<-rev(cumsum(rev(cnt(rep(TRUE,cc$n)))))
 deaths<-sapply(1:3,function(k)cnt(cc$event==k))
 prior<-c(1,cumprod(1-rowSums(deaths)/pmax(risk,1))[1:72])
 v<-colSums((deaths/pmax(risk,1)*prior)[1:72,,drop=FALSE])
 c(v,v[2]-v[1])
}
point<-t(vapply(cache,calc,numeric(4),w=rep(1,N)))
err<-0
for(i in seq_along(cache)){
 cc<-cache[[i]];fit<-survfit(Surv(cc$t,factor(cc$event,levels=0:3))~1)
 ss<-summary(fit,times=36,extend=TRUE)$pstate[1,2:4]
 err<-max(err,max(abs(ss-point[i,1:3])))
}
stopifnot(err<1e-10)
set.seed(20261021);B<-1000L;boot<-array(NA_real_,c(length(cache),4,B))
for(b in 1:B){w<-tabulate(sample.int(N,N,replace=TRUE),nbins=N);boot[,,b]<-t(vapply(cache,function(cc)if(sum(w[cc$id])>0)calc(cc,w)else rep(NA_real_,4),numeric(4)))}
res<-rbindlist(lapply(seq_along(cache),function(i){cc<-cache[[i]]
 rbindlist(lapply(1:4,function(j)data.table(kind=cc$kind,group=cc$group,n=cc$n,cancer_events=sum(cc$event==1 & cc$t<=36),other_events=sum(cc$event==2 & cc$t<=36),unknown_events=sum(cc$event==3 & cc$t<=36),
 censor_before=sum(cc$event==0 & cc$t<36),censor_at=sum(cc$event==0 & cc$t==36),beyond=sum(cc$t>36),outcome=c('Cancer','Other','Unknown','Difference')[j],
 estimate=point[i,j],lower=quantile(boot[i,j,],.025,na.rm=TRUE),upper=quantile(boot[i,j,],.975,na.rm=TRUE),valid_bootstrap=sum(is.finite(boot[i,j,])))))
}))
fwrite(res,file.path(out,'resection_and_registration_risks.csv'))

# Same-site/same-histology descriptive contrasts reuse the original paired bootstrap.
primary_risks<-fread(file.path(primary_dir,'primary_conditional_risks.csv'))
primary_draws<-readRDS(file.path(primary_dir,'primary_bootstrap_array.rds'))
pairs<-list(c('Dedifferentiated | Retroperitoneum','Well-differentiated | Retroperitoneum'),c('Well-differentiated | Retroperitoneum','Well-differentiated | Extremity'),c('Dedifferentiated | Retroperitoneum','Dedifferentiated | Trunk/pelvis soft tissue'),c('Dedifferentiated | Trunk/pelvis soft tissue','Dedifferentiated | Extremity'))
crude<-rbindlist(lapply(pairs,function(pr){
 a<-primary_risks[kind=='Subtype x site' & landmark==5 & horizon==3 & group==pr[1]]
 b<-primary_risks[kind=='Subtype x site' & landmark==5 & horizon==3 & group==pr[2]]
 rbindlist(lapply(1:2,function(j){v<-primary_draws[unique(a$index),j,]-primary_draws[unique(b$index),j,]
  data.table(group_a=pr[1],group_b=pr[2],outcome=c('Cancer','Other')[j],estimate=a[outcome==c('Cancer','Other')[j],estimate]-b[outcome==c('Cancer','Other')[j],estimate],lower=quantile(v,.025),upper=quantile(v,.975))}))
}))
fwrite(crude,file.path(out,'crude_within_factor_contrasts.csv'))
focal <- crude[
  group_a == "Well-differentiated | Retroperitoneum" &
  group_b == "Well-differentiated | Extremity" & outcome == "Cancer"
]
stopifnot(nrow(focal) == 1L, dim(primary_draws)[3] == 1000L)
fwrite(
  focal[, .(
    contrast = "Well-differentiated retroperitoneum minus extremity",
    estimate_pp = 100 * estimate,
    lower_pp = 100 * lower,
    upper_pp = 100 * upper
  )],
  file.path(out, "paired_crude_site_contrast.csv")
)


# Supporting models deliberately use six named WD/DD groups with common stage/age support.
# All models are post hoc; they describe conditional mortality, not follow-up efficacy.
model_groups<-groups[grepl('^(Well-differentiated|Dedifferentiated) \\|',groups)]
support<-x[time>60 & joint%chin%model_groups & nonmet,.(n=.N,min_age=min(attained),max_age=max(attained)),by=joint]
low<-max(support$min_age);high<-min(support$max_age)
z<-x[time>60 & nonmet & joint%chin%model_groups & attained>=low & attained<=high]
z[,mid:=.I];z[,`:=`(grp=factor(joint,levels=model_groups),age10=(attained-65)/10,sex=factor(sex),stage=factor(stage,levels=c('Localized','Regional')))]
stopifnot(low==32,high==91,!anyNA(z$grp));nz<-nrow(z)
ref<-copy(z)
formula<-~grp+age10+sex+stage+era+interval
make_cache<-function(cut=12,spline=FALSE){
 # Fix spline knots from the analysis population so prediction and fitting
 # always use the same basis, regardless of repeated person-time rows.
 knots<-as.numeric(quantile(ref$age10,c(1/3,2/3)))
 spline_form<-as.formula(paste0('~grp+splines::ns(age10,knots=c(',paste(knots,collapse=','),'),Boundary.knots=c(',min(ref$age10),',',max(ref$age10),'))+sex+stage+era+interval'))
 form<-if(spline)spline_form else formula
 parts<-rbindlist(lapply(1:2,function(j){a<-copy(z);a[,tm:=pmin(time-60,36)];lo<-c(0,cut)[j];hi<-c(cut,36)[j];a<-a[tm>lo];a[,exposure:=pmin(tm,hi)-lo];a[,interval:=factor(j,levels=1:2)];a[,ev:=fifelse(time-60<=hi,event,0L)];a}))
 pred<-lapply(model_groups,function(g)lapply(1:2,function(j){a<-copy(ref);a[,`:=`(grp=factor(g,levels=model_groups),interval=factor(j,levels=1:2))];model.matrix(form,a)}))
 list(X=model.matrix(form,parts),parts=parts,pred=pred,cut=cut)
}
mc<-make_cache()
fitfun<-function(cc,w){
 fits<-lapply(1:2,function(k){
  f<-suppressWarnings(glm.fit(cc$X,as.numeric(cc$parts$ev==k),family=poisson(),weights=w[cc$parts$mid],offset=log(cc$parts$exposure),control=glm.control(maxit=80)))
  if(!f$converged||any(!is.finite(f$coefficients))||f$rank<ncol(cc$X)||max(abs(f$coefficients))>25)stop('Nonconvergence, rank deficiency or extreme coefficient')
  f
 })
 unknown<-vapply(1:2,function(j){v<-cc$parts[interval==j];sum(w[v$mid]*(v$ev==3))/sum(w[v$mid]*v$exposure)},numeric(1))
 list(fits=fits,unknown=unknown)
}
predictfun<-function(cc,fit,w){
 t(vapply(seq_along(model_groups),function(g){
  S<-rep(1,nz);F<-matrix(0,nz,3)
  for(j in 1:2){
   H<-cbind(exp(cc$pred[[g]][[j]]%*%fit$fits[[1]]$coefficients),exp(cc$pred[[g]][[j]]%*%fit$fits[[2]]$coefficients),rep(fit$unknown[j],nz))
   h<-rowSums(H);F<-F+H/h*(S*(-expm1(-h*c(cc$cut,36-cc$cut)[j])));S<-S*exp(-h*c(cc$cut,36-cc$cut)[j])
  }
  stopifnot(max(abs(rowSums(F)+S-1))<1e-10)
  v<-colSums(F*w)/sum(w);c(v,v[2]-v[1])
 },numeric(4)))
}
fit<-fitfun(mc,rep(1,nz));modelpoint<-predictfun(mc,fit,rep(1,nz))
diag<-rbindlist(lapply(1:2,function(k)data.table(outcome=c('Cancer','Other')[k],model_n=nz,events=sum(z$event==k & z$time<=96),parameters=ncol(mc$X),rank=fit$fits[[k]]$rank,converged=fit$fits[[k]]$converged,max_abs_coefficient=max(abs(fit$fits[[k]]$coefficients)))))
fwrite(diag,file.path(out,'joint_standardization_diagnostics.csv'))
fwrite(z[,.(n=.N,cancer_events=sum(event==1 & time<=96),other_events=sum(event==2 & time<=96)),by=.(joint,stage,sex,era)],file.path(out,'joint_covariate_overlap_counts.csv'))
fwrite(support,file.path(out,'joint_age_overlap.csv'))

set.seed(20261022);mb<-array(NA_real_,c(length(model_groups),4,B));failed<-list()
for(b in 1:B){
 w<-tabulate(sample.int(nz,nz,replace=TRUE),nbins=nz)
 v<-tryCatch(predictfun(mc,fitfun(mc,w),w),error=function(e)e)
 if(inherits(v,'error'))failed[[length(failed)+1]]<-data.table(replicate=b,error=conditionMessage(v))else mb[,,b]<-v
 if(b%%100==0)cat('Joint standardization bootstrap',b,'/',B,'; failures',length(failed),'\n')
}
fwrite(if(length(failed))rbindlist(failed)else data.table(replicate=integer(),error=character()),file.path(out,'joint_standardization_failures.csv'))
modelres<-rbindlist(lapply(seq_along(model_groups),function(g)rbindlist(lapply(1:4,function(j)data.table(group=model_groups[g],outcome=c('Cancer','Other','Unknown','Difference')[j],estimate=modelpoint[g,j],lower=quantile(mb[g,j,],.025,na.rm=TRUE),upper=quantile(mb[g,j,],.975,na.rm=TRUE),successful=sum(is.finite(mb[g,j,])),attempted=B,reference_n=nz,min_age=low,max_age=high)))))
fwrite(modelres,file.path(out,'joint_standardized_risks.csv'))
modeldelta<-rbindlist(lapply(pairs,function(pr){a<-match(pr[1],model_groups);b<-match(pr[2],model_groups)
 rbindlist(lapply(1:2,function(j){v<-mb[a,j,]-mb[b,j,];data.table(group_a=pr[1],group_b=pr[2],outcome=c('Cancer','Other')[j],estimate=modelpoint[a,j]-modelpoint[b,j],lower=quantile(v,.025,na.rm=TRUE),upper=quantile(v,.975,na.rm=TRUE),successful=sum(is.finite(v)))}))
}))
fwrite(modeldelta,file.path(out,'joint_standardized_differences.csv'))

# Present crude estimates in the IDENTICAL restricted support population beside adjusted estimates.
crude_model<-rbindlist(lapply(model_groups,function(g){a<-z[joint==g];f<-survfit(Surv(time-60,factor(event,levels=0:3))~1,data=a);v<-summary(f,times=36,extend=TRUE)$pstate[1,2:4]
 data.table(group=g,n=nrow(a),cancer_events=sum(a$event==1 & a$time<=96),other_events=sum(a$event==2 & a$time<=96),crude_cancer=v[1],crude_other=v[2],beyond=sum(a$time>96))}))
fwrite(crude_model,file.path(out,'joint_restricted_crude_risks.csv'))
zc<-lapply(model_groups,function(g){a<-z[joint==g];list(id=a$mid,t=a$time-60,bin=as.integer(pmin(2*(a$time-60),73)),event=a$event,n=nrow(a))})
set.seed(20261022);cb<-array(NA_real_,c(length(zc),4,B))
for(b in 1:B){w<-tabulate(sample.int(nz,nz,replace=TRUE),nbins=nz);cb[,,b]<-t(vapply(zc,calc,numeric(4),w=w))}
crude_ci<-rbindlist(lapply(seq_along(zc),function(g){v<-calc(zc[[g]],rep(1,nz));rbindlist(lapply(1:2,function(j)data.table(group=model_groups[g],outcome=c('Cancer','Other')[j],estimate=v[j],lower=quantile(cb[g,j,],.025),upper=quantile(cb[g,j,],.975))))}))
fwrite(crude_ci,file.path(out,'joint_restricted_crude_with_CI.csv'))
crude_delta<-rbindlist(lapply(pairs,function(pr){a<-match(pr[1],model_groups);b<-match(pr[2],model_groups);rbindlist(lapply(1:2,function(j){v<-cb[a,j,]-cb[b,j,];data.table(group_a=pr[1],group_b=pr[2],outcome=c('Cancer','Other')[j],estimate=crude_ci[group==pr[1] & outcome==c('Cancer','Other')[j],estimate]-crude_ci[group==pr[2] & outcome==c('Cancer','Other')[j],estimate],lower=quantile(v,.025),upper=quantile(v,.975))}))}))
fwrite(crude_delta,file.path(out,'joint_restricted_crude_differences.csv'))
calibration<-rbindlist(lapply(seq_along(model_groups),function(g){v<-predictfun(mc,fit,as.numeric(ref$joint==model_groups[g]))[g,];data.table(group=model_groups[g],AJ_cancer=crude_model[group==model_groups[g],crude_cancer],model_cancer=v[1],AJ_other=crude_model[group==model_groups[g],crude_other],model_other=v[2])}))
fwrite(calibration,file.path(out,'joint_apparent_calibration.csv'))
sens<-rbindlist(lapply(c('18-month split','Age spline'),function(sc){cc<-if(sc=='Age spline')make_cache(spline=TRUE)else make_cache(cut=18);v<-predictfun(cc,fitfun(cc,rep(1,nz)),rep(1,nz));rbindlist(lapply(seq_along(model_groups),function(g)data.table(scenario=sc,group=model_groups[g],cancer=v[g,1],other=v[g,2],cancer_delta=v[g,1]-modelpoint[g,1],other_delta=v[g,2]-modelpoint[g,2])))}))
fwrite(sens,file.path(out,'joint_model_specification_checks.csv'))
saveRDS(list(fit=fit,formula=formula,point=modelpoint,bootstrap=mb,groups=model_groups,reference_n=nz),file.path(out,'joint_standardization.rds'))
writeLines(c('Exploratory joint-group analyses at the five-year landmark.',
 'Descriptive estimates include all eligible stages and treatments. Risks cover 36 months from the diagnosis-based five-year landmark.',
 'Supporting models limited to six WD/DD joint groups, localized/regional stage, common observed attained-age range 32-91.',
 paste('Pooled reference survivors',nz),paste('AJ validation discrepancy',format(err,scientific=TRUE)),
 'Cause-specific piecewise Poisson models: group + continuous attained age (per 10 years) + sex + stage + diagnosis period + interval.',
 'Unknown-cause competing hazard estimated by interval, not merged into other death.',
 '1000 patient resamples of the restricted population, reference distribution re-estimated in each resample, shared across all standardized risks and paired differences.',
 paste('Successful model replicates',B-length(failed)),'Intervals are pointwise, unadjusted for multiple comparisons; supporting comparisons are not independent effects or external validation.',
 'No registry data or person identifiers are included in publication tables.',capture.output(sessionInfo())),file.path(out,'verification.txt'))
cat('\nCOMPLETE\n');print(diag);print(modelres[outcome=='Cancer']);print(res[kind=='WD extremity reportability period' & outcome=='Cancer']);print(res[kind=='Recorded resection histology' & outcome=='Cancer'])
