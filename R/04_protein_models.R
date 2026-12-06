# Shared regression engine: one model per protein and imputation, four contrasts.
pool_scalar <- function(q,u,dfcom,method='historical') {
  m <- length(q); stopifnot(m>1,all(is.finite(q)),all(is.finite(u)),all(u>0),dfcom>0)
  if(method=='historical') {
    ub <- mean(u); b <- var(q); t <- ub+(1+1/m)*b; r <- (1+1/m)*b/ub
    # Preserve the original formula, including its undefined zero-variance case.
    a <- (m-1)/r^2; z <- (m-1)*(1+1/r)^2
    df <- a*z/(a+z)
    fmi <- NA_real_
  } else if(method=='barnard_rubin') {
    p <- mice::pool.scalar(Q=q,U=u,n=dfcom+1,k=1); t<-p$t; df<-p$df; fmi<-p$fmi
  } else stop('Unknown pooling mode.')
  est<-mean(q); se<-sqrt(t); crit<-qt(.975,df)
  data.frame(estimate=est,std.error=se,conf.low=est-crit*se,conf.high=est+crit*se,p.value=2*pt(-abs(est/se),df),df=df,fmi=fmi)
}
# Compute a contrast using model-matrix rows, avoiding dependence on coefficient labels.
contrast_vector <- function(fit, groups, sex=NULL) {
  mf <- model.frame(fit); nd <- mf[rep(1,2),,drop=FALSE]
  nd$phenotype <- factor(levels_group[groups],levels=levels(mf$phenotype))
  if(!is.null(sex)) nd$sex <- factor(rep(sex,2),levels=levels(mf$sex))
  mm <- model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts,xlev=fit$xlevels)
  setNames(mm[1,]-mm[2,],colnames(mm))
}
contrast_stats <- function(fit,C,V=vcov(fit)) {
  b<-coef(fit); C<-C[names(b)]; if(anyNA(C))stop('Contrast terms do not match the fitted model.'); active<-which(C!=0)
  if(!length(active)||anyNA(b[active])||anyNA(V[active,active,drop=FALSE])) stop('Non-estimable contrast.')
  cc<-C[active]; c(q=sum(cc*b[active]),u=as.numeric(t(cc)%*%V[active,active,drop=FALSE]%*%cc))
}
get_contrasts <- function(fit, interaction=FALSE) {
  if(!interaction) return(lapply(contrast_groups,function(g)contrast_vector(fit,g)))
  f<-contrast_vector(fit,c(2,3),'Female'); m<-contrast_vector(fit,c(2,3),'Male')
  list(sex_interaction=m-f,central_vs_general_female=f,central_vs_general_male=m)
}
# Cache covariates only; protein data are extracted one column at a time.
prepare_covariates <- function(imp,b) {
  a <- rename_fields(imp$data); unique_key(a,'participant_id'); unique_key(b,'participant_id')
  if(!setequal(a$participant_id,b$participant_id)) stop('MICE and baseline cohorts differ.')
  clinical_names <- setdiff(names(imp$data),protein_ids(imp))
  lapply(seq_len(imp$m),function(i) {
    # Avoid constructing all completed protein columns in memory.
    d <- as.data.frame(imp$data[clinical_names],check.names=FALSE)
    for(v in clinical_names) { w<-imp$where[,v]; y<-imp$imp[[v]]; if(any(w)&&!is.null(y)&&nrow(y)>0) {stopifnot(sum(w)==nrow(y)); d[[v]][w]<-y[[i]]} }
    d <- model_data(d); j<-match(d$participant_id,b$participant_id)
    # Supplementary variables added after the historical MICE analysis.
    for(v in c('bmi','whtr','batch','plate','fasting','egfr_cr','egfr_cysc','hba1c','insulin','t1dm','t1dm_date','other_dm','other_dm_date','assessment_date')) {
      if(!v %in% names(d) && v %in% names(b)) d[[v]]<-b[[v]][j]
    }
    d
  })
}
# Missing auxiliary analysis.
get_choice <- function(key, allowed) {
  v<-Sys.getenv(paste0('UKB_',key)); if(!v %in% allowed) stop('Set UKB_',key,' to one of: ',paste(allowed,collapse=', ')); v
}
prevalent_diabetes_exclusion <- function(b) {
  require_cols(b,c('hba1c','insulin','t1dm','t1dm_date','other_dm','other_dm_date','assessment_date'))
  baseline<-parse_study_date(b$assessment_date)
  t1date<-parse_study_date(b$t1dm_date); otherdate<-parse_study_date(b$other_dm_date)
  t1<-!is.na(b$t1dm) & b$t1dm==1 & !is.na(t1date) & !is.na(baseline) & t1date<baseline
  other<-!is.na(b$other_dm) & b$other_dm==1 & !is.na(otherdate) & !is.na(baseline) & otherdate<baseline
  hba1c<-!is.na(b$hba1c) & num(b$hba1c)>=48
  insulin<-!is.na(b$insulin) & num(b$insulin)==1
  data.frame(participant_id=b$participant_id,exclude=(hba1c|insulin|t1|other)%in%TRUE,
             hba1c_positive=hba1c,insulin_positive=insulin,t1dm_positive=t1,other_dm_positive=other)
}
analysis_specs <- list(primary=list(),body_fat=list(bf=TRUE),female=list(sex='Female'),male=list(sex='Male'),female_body_fat=list(sex='Female',bf=TRUE),male_body_fat=list(sex='Male',bf=TRUE),interaction=list(interaction=TRUE),whtr_060=list(threshold=.60),additional_adjustment=list(extra=TRUE),diabetes_exclusions=list(diabetes=TRUE))
run_protein_models <- function(analysis='primary') {
  pooling <- 'historical'
  stopifnot(analysis %in% names(analysis_specs)); spec<-analysis_specs[[analysis]]
  imp<-load_imputation(); b<-readRDS(out('baseline_cleaned.rds')); ids<-protein_ids(imp); a<-read_annotation()
  covs<-prepare_covariates(imp,b)
  exclusions<-if(isTRUE(spec$diabetes)) prevalent_diabetes_exclusion(b) else NULL
  if(!is.null(exclusions)) save_csv(left_join(select(b,participant_id,phenotype),exclusions,by='participant_id') %>% group_by(phenotype) %>% summarise(n=n(),excluded=sum(exclude),hba1c_positive=sum(hba1c_positive,na.rm=TRUE),insulin_positive=sum(insulin_positive),t1dm_positive=sum(t1dm_positive),other_dm_positive=sum(other_dm_positive),retained=sum(!exclude),.groups='drop'),'diabetes_exclusion_counts.csv')
  extra<-if(isTRUE(spec$extra)) c('batch','fasting','egfr_cr') else character()
  covariate_terms<-setdiff(base_covariates,if(!is.null(spec$sex)||isTRUE(spec$interaction))'sex' else character())
  terms<-c(if(isTRUE(spec$interaction))'phenotype * sex' else 'phenotype',covariate_terms,if(isTRUE(spec$bf))'body_fat',extra)
  f<-as.formula(paste('npx ~',paste(terms,collapse=' + ')))
  for(i in seq_len(imp$m)) {
    d<-covs[[i]]; d$.source_row<-seq_len(nrow(d))
    if(!is.null(spec$threshold)) d$phenotype<-classify(num(d$bmi),num(d$whtr),spec$threshold)
    if(!is.null(spec$sex)) d<-d[d$sex==spec$sex,,drop=FALSE]
    if(!is.null(exclusions)) d<-d[!exclusions$exclude[match(d$participant_id,exclusions$participant_id)],,drop=FALSE]
    if(length(extra)) {
      # completed dataset, retaining creatinine-based eGFR already in the mids object.
      j<-match(d$participant_id,b$participant_id)
      d$batch<-factor(b$batch[j]); d$fasting<-num(b$fasting[j])
      require_cols(d,extra)
      # lm omits rows with missing added covariates.
      d<-d[complete.cases(d[extra]),,drop=FALSE]
    }
    require_cols(d, setdiff(all.vars(f),'npx')); covs[[i]]<-d
  }
  results<-lapply(ids,function(id) {
    per<-lapply(seq_len(imp$m),function(i) {
      d<-covs[[i]]; d$npx<-get_protein(imp,id,i)[d$.source_row]; fit<-lm(f,d)
      cs<-get_contrasts(fit,isTRUE(spec$interaction))
      list(stats=t(vapply(cs,function(C)contrast_stats(fit,C),numeric(2))),df=df.residual(fit))
    })
    ct<-rownames(per[[1]]$stats)
    bind_rows(lapply(ct,function(k) {
      q<-vapply(per,function(z)z$stats[k,'q'],numeric(1)); u<-vapply(per,function(z)z$stats[k,'u'],numeric(1))
      pool_scalar(q,u,min(vapply(per,function(z)z$df,numeric(1))),pooling) %>% mutate(protein_id=id,contrast=k)
    }))
  })
  z<-bind_rows(results) %>% group_by(contrast) %>% mutate(FDR=p.adjust(p.value,'BH')) %>% ungroup() %>% left_join(a,by='protein_id') %>% add_percent() %>% arrange(contrast,FDR,p.value)
  z$analysis<-analysis; z$pooling<-pooling
  save_csv(z,paste0('associations_',analysis,'.csv')); invisible(z)
}
