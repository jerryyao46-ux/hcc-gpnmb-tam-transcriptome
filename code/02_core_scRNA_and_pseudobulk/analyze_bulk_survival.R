# Run from this directory. No original inputs are modified.
options(stringsAsFactors = FALSE)
library(survival)
set.seed(42)
root <- '../../../01_bulk_TME_prognosis'
dir.create('results', showWarnings = FALSE)
dir.create('figures', showWarnings = FALSE)
dir.create('qa', showWarnings = FALSE)
write_out <- function(x,n) write.csv(x,file.path('results',paste0(n,'.csv')),row.names=FALSE,na='')
num <- function(x) suppressWarnings(as.numeric(x))
zscore <- function(x) as.numeric((x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE))
genes <- c('GPNMB','CD68','LST1','TYROBP','FCER1G')
collapse_unique <- function(x) {
  u <- unique(x[!is.na(x)])
  if(length(u)>1) stop('Conflicting within-patient clinical values')
  if(length(u)==0) NA else u[1]
}

# TCGA: audit the existing processed matrix against source files and clinical project.
x <- readRDS(file.path(root,'TME_prognosis/output/TCGA_full_log2TPM.rds'))
map <- read.csv(file.path(root,'TME_prognosis/output/ensg_to_symbol_map.csv'))
ids <- map$ensembl_gene_id[match(genes,map$hgnc_symbol)]
stopifnot(!anyNA(ids),all(ids %in% rownames(x)),!anyDuplicated(colnames(x)))
ex <- data.frame(sample_id=colnames(x),patient_id=substr(colnames(x),1,12),t(x[ids,,drop=FALSE]),check.names=FALSE)
names(ex)[3:7] <- genes
c <- read.delim(file.path(root,'TCGA_analysis/input/clinical/clinical.tsv'),check.names=FALSE,quote='',na.strings=c("'--",'NA',''))
fields <- c('case_submitter_id','project_id','age_at_index','gender','ajcc_pathologic_stage','primary_diagnosis','vital_status','days_to_death','days_to_last_follow_up')
cp <- c[c$project_id=='TCGA-LIHC',fields]
cc <- do.call(rbind,lapply(split(cp,cp$case_submitter_id),function(d) as.data.frame(lapply(d,collapse_unique))))
names(cc)[1] <- 'patient_id'
ex$primary_tcga_barcode <- grepl('^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]-',ex$sample_id)
ex$in_tcga_lihc_clinical <- ex$patient_id %in% cc$patient_id
ex$exclusion <- ifelse(!ex$primary_tcga_barcode,'Not a TCGA primary-tumor barcode',ifelse(!ex$in_tcga_lihc_clinical,'Not mapped to TCGA-LIHC clinical project',''))
td <- merge(ex[ex$exclusion=='',],cc,by='patient_id',sort=FALSE)
# Outcome-independent deduplication: lexicographically first full primary-tumor barcode.
td <- td[order(td$patient_id,td$sample_id),]
td$duplicate_patient <- duplicated(td$patient_id)
write_out(td[td$duplicate_patient,],'tcga_duplicate_primary_samples_excluded')
td <- td[!td$duplicate_patient,]
td$eligible_histology <- td$primary_diagnosis %in% c('Hepatocellular carcinoma, NOS','Hepatocellular carcinoma, clear cell type','Hepatocellular carcinoma, spindle cell variant')
td$age <- num(td$age_at_index)
td$sex <- factor(ifelse(td$gender %in% c('female','male'),td$gender,NA),levels=c('female','male'))
td$stage_original <- sub('^Stage ','',td$ajcc_pathologic_stage)
td$stage_group <- ifelse(grepl('^IV',td$stage_original),'III/IV',ifelse(grepl('^III',td$stage_original),'III/IV',ifelse(td$stage_original=='II','II',ifelse(td$stage_original=='I','I',NA))))
td$stage_group <- factor(td$stage_group,levels=c('I','II','III/IV'))
td$os_event <- ifelse(td$vital_status=='Dead',1,ifelse(td$vital_status=='Alive',0,NA))
td$os_time <- ifelse(td$os_event==1,num(td$days_to_death),ifelse(td$os_event==0,num(td$days_to_last_follow_up),NA))
td$time_unit <- 'days'
td$exclusion <- ifelse(!td$eligible_histology,'Excluded histology',ifelse(is.na(td$os_event),'Unknown vital status',ifelse(!is.finite(td$os_time),'Missing OS time',ifelse(td$os_time<=0,'Non-positive OS time',''))))
write_out(ex,'tcga_expression_sample_audit')
write_out(td,'tcga_patient_eligibility_audit')
tcga <- td[td$exclusion=='',]
stopifnot(!anyDuplicated(tcga$patient_id),all(tcga$os_event %in% 0:1),all(tcga$os_time>0))

# Verify the first three included primary specimens against their STAR TPM files.
fmap <- read.csv(file.path(root,'TCGA_analysis/input/filename_TCGAID.csv'))
raws <- list.files(file.path(root,'TCGA_analysis/input/gdc_download_20240828_150104.596966'),pattern='\\.tsv$',recursive=TRUE,full.names=TRUE)
checks <- lapply(head(tcga$sample_id,3),function(s) {
  fn <- fmap$file_name[match(s,fmap$ID)]
  rf <- raws[basename(raws)==fn]
  stopifnot(length(rf)==1)
  rr <- read.delim(rf,skip=1,check.names=FALSE,quote='')
  a <- log2(num(rr$tpm_unstranded[match('GPNMB',rr$gene_name)])+.001)
  b <- tcga$GPNMB[match(s,tcga$sample_id)]
  data.frame(sample_id=s,raw_tpm_log2=a,processed_rds=b,absolute_difference=abs(a-b),raw_path=rf)
})
checks <- do.call(rbind,checks); stopifnot(max(checks$absolute_difference)<1e-10)
write_out(checks,'tcga_raw_expression_spotchecks')
old <- read.csv(file.path(root,'TCGA_analysis/output/TCGA_LIHC_survival_data.csv'))
old_cmp <- merge(tcga[,c('patient_id','os_time','os_event')],old[,c('patient_id','OS.time','OS.event')],by='patient_id',all=TRUE)
old_cmp$time_difference <- old_cmp$os_time-old_cmp$OS.time
old_cmp$event_difference <- old_cmp$os_event-old_cmp$OS.event
write_out(old_cmp,'tcga_old_survival_comparison')

# GSE14520: use the larger single-platform GEO processed assay directly.
# Avoid additional log transform or an undocumented reconstruction of old ComBat.
e <- new.env(); load(file.path(root,'GSE14520_analysis/input/GSE14520_DualPlatform_eSet.Rdata'),envir=e)
gset <- e$gset[['GSE14520-GPL3921_series_matrix.txt.gz']]
gx <- get('exprs',attr(gset,'assayData'))
gp <- attr(attr(gset,'phenoData'),'data')
stopifnot(all(gp$platform_id=='GPL3921'),!anyDuplicated(colnames(gx)))
ann <- read.delim(file.path(root,'GSE14520_analysis/input/GPL3921.txt'),check.names=FALSE,quote='')
probe_map <- ann[ann[['Gene Symbol']] %in% genes,c('ID','Gene Symbol')]
probe_map <- probe_map[probe_map$ID %in% rownames(gx),]
write_out(probe_map,'gse14520_exact_symbol_probe_mapping')
gem <- t(vapply(genes,function(g) colMeans(gx[probe_map$ID[probe_map[['Gene Symbol']]==g],,drop=FALSE]),numeric(ncol(gx))))
dimnames(gem) <- list(genes,colnames(gx))
supp <- read.delim('data/GSE14520_Extra_Supplement_public.txt',check.names=FALSE,quote='',na.strings=c('','NA','.'))
local_supp <- read.delim(file.path(root,'GSE14520_analysis/input/GSE14520_Extra_Supplement.txt'),check.names=FALSE,quote='',na.strings=c('','NA','.'))
stopifnot(isTRUE(all.equal(supp,local_supp,check.attributes=FALSE)))
names(supp)[match(c('Tissue Type','Survival status','Survival months','Recurr status','Recurr months'),names(supp))] <- c('Tissue_Type','Survival_status','Survival_months','Recurr_status','Recurr_months')
gs <- supp[supp$Tissue_Type=='Tumor',]
stopifnot(!anyDuplicated(gs$ID),!anyDuplicated(gs$Affy_GSM))
gs$on_gpl3921 <- gs$Affy_GSM %in% colnames(gx)
gs$os_event <- num(gs$Survival_status)
gs$os_time <- num(gs$Survival_months)
gs$exclusion <- ifelse(!gs$on_gpl3921,'Other platform (GPL571)',ifelse(!gs$os_event %in% 0:1,'Missing/invalid OS event',ifelse(!is.finite(gs$os_time),'Missing OS time',ifelse(gs$os_time<=0,'Non-positive OS time',''))))
write_out(gs,'gse14520_patient_eligibility_audit')
gse <- gs[gs$exclusion=='',]
gse$sample_id <- gse$Affy_GSM; gse$patient_id <- gse$ID
gse <- cbind(gse,as.data.frame(t(gem[,gse$sample_id,drop=FALSE])))
gse$age <- num(gse$Age)
gse$sex <- factor(ifelse(gse$Gender=='M','male',ifelse(gse$Gender=='F','female',NA)),levels=c('female','male'))
gse$stage_original <- gse[['TNM staging']]
gse$stage_group <- factor(ifelse(grepl('^III|^IV',gse$stage_original),'III/IV',ifelse(gse$stage_original %in% c('I','II'),gse$stage_original,NA)),levels=c('I','II','III/IV'))
gse$time_unit <- 'months'
proc <- unique(gp[,c('data_processing','data_processing.1')]); write_out(proc,'gse14520_geo_processing_metadata')

cohorts <- list(TCGA_LIHC=tcga,GSE14520_GPL3921=gse)
results <- list(); phresults <- list(); coefficients <- list(); fits <- list(); summaries <- list(); i <- 0
for(cohort in names(cohorts)) {
  d <- cohorts[[cohort]]
  d$gpnmb_sd <- zscore(d$GPNMB)
  # Gene-wise cohort z-scores then equal-weight average; excludes GPNMB.
  d$myeloid_score <- rowMeans(sapply(c('CD68','LST1','TYROBP','FCER1G'),function(g) zscore(d[[g]])))
  d$myeloid_sd <- zscore(d$myeloid_score)
  d$clinical_complete <- complete.cases(d[,c('age','sex','stage_group')])
  write_out(d[,c('sample_id','patient_id',genes,'age','sex','stage_original','stage_group','os_time','os_event','time_unit','gpnmb_sd','myeloid_score','myeloid_sd','clinical_complete')],paste0(cohort,'_analysis_patients'))
  summaries[[cohort]] <- data.frame(cohort=cohort,n=nrow(d),events=sum(d$os_event),time_unit=unique(d$time_unit),time_min=min(d$os_time),time_max=max(d$os_time),gpnmb_mean=mean(d$GPNMB),gpnmb_sd=sd(d$GPNMB),clinical_complete=sum(d$clinical_complete),complete_events=sum(d$os_event[d$clinical_complete]),missing_age=sum(is.na(d$age)),missing_sex=sum(is.na(d$sex)),missing_stage=sum(is.na(d$stage_group)),gpnmb_myeloid_spearman=cor(d$GPNMB,d$myeloid_score,method='spearman'))
  models <- list(Unadjusted='gpnmb_sd',Unadjusted_complete_cases='gpnmb_sd',Clinical_adjusted='gpnmb_sd + age + sex + stage_group',Clinical_plus_myeloid='gpnmb_sd + age + sex + stage_group + myeloid_sd',Stage_stratified='gpnmb_sd + age + sex + strata(stage_group)')
  for(model in names(models)) {
    dd <- if(model=='Unadjusted') d else d[d$clinical_complete,]
    fm <- as.formula(paste('Surv(os_time, os_event) ~',models[[model]]))
    fit <- coxph(fm,data=dd,ties='efron',x=TRUE,y=TRUE,model=TRUE)
    ph <- cox.zph(fit,transform='km')
    s <- summary(fit); i <- i+1
    results[[i]] <- data.frame(cohort=cohort,model=model,n=fit$n,events=fit$nevent,HR=s$conf.int['gpnmb_sd','exp(coef)'],lower95=s$conf.int['gpnmb_sd','lower .95'],upper95=s$conf.int['gpnmb_sd','upper .95'],pvalue=s$coefficients['gpnmb_sd','Pr(>|z|)'],ph_gpnmb_p=ph$table['gpnmb_sd','p'],ph_global_p=ph$table['GLOBAL','p'])
    phresults[[i]] <- data.frame(cohort=cohort,model=model,term=rownames(ph$table),ph$table,row.names=NULL,check.names=FALSE)
    coefficients[[i]] <- data.frame(cohort=cohort,model=model,term=rownames(s$coefficients),s$coefficients,s$conf.int,row.names=NULL,check.names=FALSE)
    fits[[paste(cohort,model,sep='__')]] <- fit
  }
  cat(cohort,'n =',nrow(d),'deaths =',sum(d$os_event),'complete clinical =',sum(d$clinical_complete),'\n')
}
res <- do.call(rbind,results)
write_out(res,'cox_GPNMB_per_SD')
write_out(do.call(rbind,phresults),'proportional_hazards_tests')
write_out(do.call(rbind,coefficients),'cox_all_coefficients')
write_out(do.call(rbind,summaries),'cohort_summary')
saveRDS(fits,'results/cox_models.rds')
capture.output(sessionInfo(),file='results/sessionInfo.txt')
print(res,row.names=FALSE)

# A single forest figure: all main and sensitivity estimates remain in CSV.
show <- res[res$model %in% c('Unadjusted','Clinical_adjusted','Clinical_plus_myeloid'),]
draw_forest <- function() {
  par(oma=c(2.5,0,2.5,0))
  layout(matrix(c(1,2,3),nrow=1),widths=c(4.9,3.0,4.0))
  yy <- rev(seq_len(nrow(show)))
  labels <- c(Unadjusted='Unadjusted',Clinical_adjusted='Age + sex + stage',Clinical_plus_myeloid='Clinical + myeloid score')
  cols <- ifelse(show$cohort=='TCGA_LIHC','#637F82','#A47E70')
  par(mar=c(4.8,.2,3.8,.1))
  plot.new();plot.window(xlim=c(0,1),ylim=c(.4,7.2))
  text(0,7,'Cohort / model',adj=0,font=2,cex=.95)
  for(j in seq_len(nrow(show))) {
    nm <- if(show$cohort[j]=='TCGA_LIHC') 'TCGA-LIHC' else 'GSE14520 (GPL3921)'
    text(0,yy[j],paste0(nm,'\n',labels[show$model[j]]),adj=c(0,.5),cex=.83)
  }
  par(mar=c(4.8,.4,3.8,.4))
  plot(1,1,type='n',log='x',xlim=c(min(.55,min(show$lower95)*.93),max(1.8,max(show$upper95)*1.08)),ylim=c(.4,7.2),xlab='Hazard ratio per 1 SD GPNMB',ylab='',axes=FALSE)
  axis(1,at=c(.5,.75,1,1.5,2),labels=c('0.5','0.75','1','1.5','2'),cex.axis=.8)
  abline(v=1,lty=2,col='grey60')
  for(j in seq_len(nrow(show))) {segments(show$lower95[j],yy[j],show$upper95[j],yy[j],col=cols[j],lwd=2);points(show$HR[j],yy[j],pch=15,col=cols[j],cex=1.1)}
  par(mar=c(4.8,.1,3.8,.2))
  plot.new();plot.window(xlim=c(0,1),ylim=c(.4,7.2))
  text(0,7,'HR (95% CI)      P        n / deaths',adj=0,font=2,cex=.87)
  for(j in seq_len(nrow(show))) text(0,yy[j],sprintf('%.2f (%.2f-%.2f)   %.3f   %d / %d',show$HR[j],show$lower95[j],show$upper95[j],show$pvalue[j],show$n[j],show$events[j]),adj=0,cex=.82)
  mtext('Continuous bulk-tissue GPNMB and overall survival',outer=TRUE,side=3,line=.5,font=2,cex=1.1)
  mtext('Patient-level Cox models; no expression cutpoint. Stage grouped as I, II, III/IV.',outer=TRUE,side=1,line=.5,cex=.75)
}
pdf('figures/Fig_bulk_GPNMB_OS_forest.pdf',width=12,height=6.8,useDingbats=FALSE)
draw_forest();dev.off()
png('figures/Fig_bulk_GPNMB_OS_forest.png',width=3600,height=2040,res=300)
draw_forest();dev.off()
