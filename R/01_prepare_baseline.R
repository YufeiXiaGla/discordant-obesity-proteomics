run_baseline <- function() {
  b <- rename_fields(read_data(input('BASELINE_SOURCE'))); unique_key(b,'participant_id')
  # Retain the exact pre-augmentation columns for historical MICE reconstruction.
  mi_columns <- names(b)
  raw <- rename_fields(read_data(input('RAW_BASELINE'))); unique_key(raw,'participant_id')
  extra <- c('weight','glucose','plate','fasting','height','waist','body_fat','hba1c','age','sex','ethnicity_code','townsend','activity','bmi','assessment_date','cholesterol','ldl','hdl','triglycerides','creatinine','cystatin_c','alp','alt','shbg','crp','ast','ggt')
  for(v in intersect(setdiff(extra,names(b)),names(raw))) b[[v]] <- raw[[v]][match(b$participant_id,raw$participant_id)]
  require_cols(b,c('weight','glucose','plate','fasting','height','waist','body_fat','bmi','whtr','phenotype',raw_covariates,'assessment_date','hba1c','insulin','egfr_cr','egfr_cysc'))
  for(v in c('weight','glucose','height','fasting')) b[[v]][!is.na(b[[v]]) & b[[v]]<0] <- NA
  bm <- read_data(input('PLATE_BATCH')); require_cols(bm,c('PlateID','Batch'))
  bm <- distinct(transmute(bm,plate=normalise_key(PlateID),batch=as.character(Batch)))
  unique_key(bm,'plate'); b$plate <- normalise_key(b$plate); b$batch <- bm$batch[match(b$plate,bm$plate)]
  dx <- rename_fields(read_data(input('DIAGNOSES'))); require_cols(dx,c('participant_id','diag','icddate'))
  date_parse <- function(x) {
    if(inherits(x,'Date')) return(x)
    if(inherits(x,'POSIXt')) return(as.Date(x))
    if(is.numeric(x)) stop('Supply diagnosis dates as Date or ISO text.')
    y <- as.Date(as.character(x),format='%Y-%m-%d'); ix <- is.na(y)&!is.na(x)
    y[ix] <- as.Date(as.character(x[ix]),format='%d%b%Y'); y
  }
  dx$diagnosis_date <- date_parse(dx$icddate)
  dx$icd3 <- substr(gsub('[.]','',toupper(dx$diag)),1,3)
  for(spec in list(c('t1dm','E10'),c('other_dm','E12','E13','E14'))) {
    x <- dx %>% filter(icd3 %in% spec[-1])
    x <- x %>% group_by(participant_id) %>% summarise(first_date=if(all(is.na(diagnosis_date))) as.Date(NA_character_) else min(diagnosis_date,na.rm=TRUE),.groups='drop')
    i <- match(b$participant_id,x$participant_id)
    b[[spec[1]]] <- as.integer(!is.na(i)); b[[paste0(spec[1],'_date')]] <- x$first_date[i]
  }
  # Preserve the supplied primary classification; audit the rounded/exact threshold.
  b$phenotype <- phenotype_factor(b$phenotype)
  stopifnot(!anyNA(b$phenotype),!anyNA(b$bmi),!anyNA(b$whtr))
  audit <- data.frame(n=nrow(b),exact_threshold_mismatches=sum(b$phenotype!=classify(b$bmi,b$whtr)),rounded_threshold_mismatches=sum(b$phenotype!=classify(b$bmi,b$whtr,.582)))
  save_csv(audit,'baseline_classification_audit.csv')
  if(nrow(b)!=48851L || !identical(as.integer(table(b$phenotype)),c(34819L,2705L,2705L,8622L))) warning('Cohort differs from the manuscript; verify source.')
  attr(b,'mi_columns') <- mi_columns
  saveRDS(b,out('baseline_cleaned.rds'))
  invisible(b)
}

# Raw extraction.
run_raw_extraction <- function() {
  raw <- rename_fields(read_data(input('RAW_BASELINE')))
  unique_key(raw,'participant_id')
  # Restrict to participants in the proteomics export.
  npx <- read_npx()
  b <- raw[raw$participant_id %in% unique(npx$participant_id),,drop=FALSE]
  rm(npx)
  require_cols(b,c('age','sex','ethnicity_code','townsend','height','waist','bmi',
                   'assessment_date','activity','body_fat','creatinine','cystatin_c'))
  # Weekly alcohol units, using the original beverage-specific multipliers.
  av <- c('average_weekly_beer_plus_cider_intake_n_1588_0_0',
          'average_weekly_champagne_plus_white_wine_intake_n_1578_0_0',
          'average_weekly_red_wine_intake_n_1568_0_0',
          'average_weekly_fortified_wine_intake_n_1608_0_0',
          'average_weekly_spirits_intake_n_1598_0_0',
          'average_weekly_intake_of_other_alcoholic_drinks_n_5364_0_0')
  require_cols(b,av)
  alcohol <- as.matrix(b[av]); b$alcohol <- rowSums(sweep(alcohol,2,c(2,2,2,1,1,1),'*'),na.rm=TRUE)
  b$alcohol[rowSums(!is.na(alcohol))==0L] <- NA_real_
  # Original education indicator and current versus non-current smoking.
  q <- grep('qualifications_n_6138_0_',names(b),value=TRUE)
  if(!length(q))stop('Qualification fields are missing.')
  b$education <- as.integer(rowSums(b[q]==1,na.rm=TRUE)>0)
  b$education[rowSums(!is.na(b[q]))==0] <- NA_integer_
  require_cols(b,'smoking_status_n_20116_0_0')
  s <- b$smoking_status_n_20116_0_0
  b$smoking <- ifelse(is.na(s)|s %in% c(-1,-3),NA_integer_,as.integer(s==2))
  # Original sex-specific medication coding.
  f <- grep('medication_for_cholesterol,_blood_pressure,_diabetes,_or_take_exogenous_hormones_n_6153_0_',names(b),value=TRUE,fixed=TRUE)
  m <- grep('medication_for_cholesterol,_blood_pressure_or_diabetes_n_6177_0_',names(b),value=TRUE,fixed=TRUE)
  if(!length(f)||!length(m))stop('Medication fields are missing.')
  for(i in 1:3) {
    yes_f <- apply(b[f],1,function(x)any(x %in% i)); yes_m <- apply(b[m],1,function(x)any(x %in% i))
    b[[c('lipid_med','bp_med','insulin')[i]]] <- ifelse(b$sex==0,as.integer(yes_f),ifelse(b$sex==1,as.integer(yes_m),NA_integer_))
  }
  bp <- function(auto,manual) {
    require_cols(b,c(auto,manual)); a<-rowMeans(b[auto],na.rm=TRUE); z<-rowMeans(b[manual],na.rm=TRUE)
    ifelse(is.na(a),z,a)
  }
  b$sbp <- bp(paste0('systolic_blood_pressure,_automated_reading_n_4080_0_',0:1),paste0('systolic_blood_pressure,_manual_reading_n_93_0_',0:1))
  b$dbp <- bp(paste0('diastolic_blood_pressure,_automated_reading_n_4079_0_',0:1),paste0('diastolic_blood_pressure,_manual_reading_n_94_0_',0:1))
  b$whtr <- b$waist/b$height
  diet <- read_data(input('DIET')); names(diet)[1]<-'participant_id'; diet<-rename_fields(diet)
  require_cols(diet,c('participant_id','diet')); unique_key(diet,'participant_id')
  b$diet<-diet$diet[match(b$participant_id,diet$participant_id)]
  pancreas<-rename_fields(read_data(input('PANCREAS_PDFF'))); liver<-rename_fields(read_data(input('LIVER_PDFF')))
  require_cols(pancreas,c('participant_id','pancreas_pdff')); require_cols(liver,c('participant_id','liver_pdff','imaging_date'))
  unique_key(pancreas,'participant_id'); unique_key(liver,'participant_id')
  b$pancreas_pdff<-pancreas$pancreas_pdff[match(b$participant_id,pancreas$participant_id)]
  b$liver_pdff<-liver$liver_pdff[match(b$participant_id,liver$participant_id)]
  b$imaging_date<-liver$imaging_date[match(b$participant_id,liver$participant_id)]
  # EKFC eGFR using the units and function calls in the source script.
  b$egfr_cr<-kidney.epi::egfr.ekfc.cr(creatinine=b$creatinine,age=b$age,sex=b$sex,creatinine_units='micromol/l')
  b$egfr_cysc<-kidney.epi::egfr.ekfc.cys(cystatin=b$cystatin_c,age=b$age,cystatin_units='mg/L')
  dx<-rename_fields(read_data(input('DIAGNOSES'))); require_cols(dx,c('participant_id','diag','icddate'))
  dx$diagnosis_date<-parse_study_date(dx$icddate); dx$icd<-toupper(gsub('[.]','',dx$diag)); dx$icd3<-substr(dx$icd,1,3)
  codes <- list(t2dm='E11',mace_i20_25=paste0('I',20:25),mace_i60_64=paste0('I',60:64),mace_i50='I50',mace_i70_74=paste0('I',70:74))
  codes$mace_total<-unique(unlist(codes[grep('^mace_',names(codes))]))
  for(v in names(codes)) {
    z<-dx %>% filter(icd3 %in% codes[[v]]) %>% group_by(participant_id) %>% summarise(first_date=if(all(is.na(diagnosis_date)))as.Date(NA_character_) else min(diagnosis_date,na.rm=TRUE),.groups='drop')
    j<-match(b$participant_id,z$participant_id); b[[v]]<-as.integer(!is.na(j)); b[[paste0('date_',v)]]<-z$first_date[j]
  }
  cols<-unique(c(names(field_map),names(codes),paste0('date_',names(codes))))
  b<-select(b,any_of(cols))
  dates <- if(is.numeric(b$assessment_date)) as.Date(b$assessment_date,origin='1960-01-01') else parse_study_date(b$assessment_date)
  keep <- complete.cases(b[c('age','sex','bmi','waist','height')])
  for(v in c('t2dm','mace_total')) {
    prior <- b[[v]]==1 & !is.na(b[[paste0('date_',v)]]) & b[[paste0('date_',v)]]<dates
    keep <- keep & !prior
  }
  b <- b[which(keep),,drop=FALSE]
  saveRDS(b,out('baseline_extracted.rds'))
  invisible(b)
}
