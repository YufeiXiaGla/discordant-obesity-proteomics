# Shared configuration, input validation and variable names.
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
options(stringsAsFactors = FALSE, contrasts = c('contr.treatment','contr.poly'))
input <- function(key, required = TRUE) {
  p <- Sys.getenv(paste0('UKB_', key), unset = '')
  if (!nzchar(p) && !required) return(NULL)
  if (!nzchar(p) || !file.exists(p)) stop('Set UKB_', key, ' to an authorised local input.')
  p
}
out <- function(name) {
  root <- Sys.getenv('UKB_OUTPUT_DIR')
  if (!nzchar(root)) stop('Set UKB_OUTPUT_DIR outside the public repository.')
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  file.path(root, name)
}
save_csv <- function(x, name) write.csv(x, out(name), row.names = FALSE, na = '')
read_data <- function(p) {
  switch(tolower(tools::file_ext(p)),
    rds = readRDS(p), xlsx = readxl::read_excel(p, na=c('', 'NA','NULL','.')),
    csv = read.csv(p, check.names=FALSE, colClasses = NA, na.strings=c('', 'NA','NULL','.')),
    dta = haven::read_dta(p), tsv = read.delim(p, check.names=FALSE),
    dat = read.delim(p, check.names=FALSE), stop('Unsupported input format.'))
}
require_cols <- function(d, cols) {
  missing <- setdiff(cols, names(d)); if(length(missing)) stop('Required columns absent: ', paste(missing, collapse=', '))
  invisible(d)
}
normalise_key <- function(x) {
  if(is.numeric(x)) x <- format(x, scientific=FALSE, trim=TRUE)
  x <- trimws(as.character(x)); x <- sub('\\.0+$','',x)
  sci <- !is.na(x) & grepl('^[0-9.]+[eE][+-]?[0-9]+$', x)
  x[sci] <- format(as.numeric(x[sci]), scientific=FALSE, trim=TRUE)
  x <- sub('^0+(?=[0-9])','',x,perl=TRUE)
  x[is.na(x) | x %in% c('', 'NA')] <- NA_character_; x
}
unique_key <- function(d, keys) {
  require_cols(d, keys)
  if(anyNA(d[keys]) || anyDuplicated(d[keys])) stop('Missing or duplicated join keys: ',paste(keys,collapse=', '))
  invisible(d)
}
# UKB export field names are schema metadata, not participant identifiers.
field_map <- c(participant_id='encoded_anonymised_participant_id_n_eid',
  age='age_at_recruitment_n_21022_0_0', sex='sex_n_31_0_0', ethnicity_code='ethnic_background_n_21000_0_0',
  townsend='townsend_deprivation_index_at_recruitment_n_22189_0_0', education='university_education',
  smoking='current_smoking', alcohol='alcohol_unit_weekly', diet='diet_qual',
  activity='summed_met_minutes_per_week_for_all_activity_n_22040_0_0', lipid_med='lipid_medication', bp_med='bp_medication',
  insulin='insulin_medication', bmi='body_mass_index_(bmi)_n_21001_0_0', whtr='WHtR',
  waist='waist_circumference_n_48_0_0', height='standing_height_n_50_0_0', weight='weight_n_21002_0_0',
  body_fat='body_fat_percentage_n_23099_0_0', phenotype='ObesityStatus', general_obesity='General obesity', central_obesity='central obesity',
  assessment_date='date_of_attending_assessment_centre_ts_53_0_0', imaging_date='imagedate',
  plate='plate_used_for_sample_run_s_30901_0_0', fasting='fasting_time_n_74_0_0', batch='Batch',
  egfr_cr='eGFR_EKFC_Cr', egfr_cysc='eGFR_EKFC_CysC', hba1c='glycated_haemoglobin_(hba1c)_n_30750_0_0',
  t1dm='T1DM', t1dm_date='T1DM_date', other_dm='other_DM', other_dm_date='other_DM_date',
  liver_pdff='liverpdff', pancreas_pdff='pancreapdff', sbp='systolic_blood_pressure', dbp='diastolic_blood_pressure',
  cholesterol='cholesterol_n_30690_0_0', ldl='ldl_direct_n_30780_0_0', hdl='hdl_cholesterol_n_30760_0_0',
  triglycerides='triglycerides_n_30870_0_0', creatinine='creatinine_n_30700_0_0', cystatin_c='cystatin_c_n_30720_0_0',
  glucose='glucose_n_30740_0_0', alp='alkaline_phosphatase_n_30610_0_0', alt='alanine_aminotransferase_n_30620_0_0',
  shbg='shbg_n_30830_0_0', crp='c-reactive_protein_n_30710_0_0', ast='aspartate_aminotransferase_n_30650_0_0', ggt='gamma_glutamyltransferase_n_30730_0_0')
rename_fields <- function(d, mapping=field_map) {
  for(k in names(mapping)) if(mapping[[k]] %in% names(d) && k != mapping[[k]]) {
    if(k %in% names(d)) stop('Ambiguous duplicate field: ', k)
    names(d)[names(d)==mapping[[k]]] <- k
  }
  if(!'participant_id' %in% names(d)) for(k in c('eid','n_eid')) if(k %in% names(d)) {names(d)[names(d)==k] <- 'participant_id'; break}
  if('participant_id' %in% names(d)) d$participant_id <- normalise_key(d$participant_id)
  d
}
num <- function(x) as.numeric(as.character(x))
levels_group <- c('Concordant non-obese','Central obesity only','General obesity only','Concordant obesity')
# The exact threshold appears in the imaging sensitivity script; the paper rounds it to 0.582.
whtr_primary <- 0.581921
classify <- function(bmi, whtr, threshold=whtr_primary) {
  factor(2L*as.integer(bmi>=30)+as.integer(whtr>=threshold), levels=0:3, labels=levels_group)
}
phenotype_factor <- function(x) {
  if(all(na.omit(as.character(x)) %in% as.character(0:3))) factor(as.character(x),levels=0:3,labels=levels_group)
  else {z<-gsub('_',' ',as.character(x)); z[z=='Concordant nonobese']<-'Concordant non-obese'; factor(z,levels=levels_group)}
}
ethnicity_group <- function(x, descriptive=FALSE) {
  x <- as.character(x)
  z <- case_when(x %in% c('1','1001','1002','1003') ~ 'White',
    x %in% c('4','4001','4002','4003') ~ 'Black', x %in% c('3001','3002','3003','3004') ~ 'South Asian', TRUE ~ 'Other')
  if(descriptive) z[is.na(x)|x %in% c('-1','-3','-7')] <- NA_character_
  factor(z,levels=c('White','Black','South Asian','Other'))
}
base_covariates <- c('age','sex','ethnicity','townsend','education','smoking','alcohol','diet','activity','bp_med','lipid_med')
raw_covariates <- sub('^ethnicity$','ethnicity_code',base_covariates)
model_data <- function(d) {
  d <- rename_fields(d); require_cols(d,c('phenotype',raw_covariates))
  d$phenotype <- phenotype_factor(d$phenotype)
  d$sex <- factor(as.character(d$sex), levels=c('0','1'),labels=c('Female','Male'))
  d$ethnicity <- ethnicity_group(d$ethnicity_code)
  for(v in c('education','smoking','bp_med','lipid_med')) d[[v]] <- factor(d[[v]])
  d
}
read_annotation <- function() {
  a <- read_data(input('ANNOTATION'))
  if(all(c('Protein ID','Protein code','Protein name') %in% names(a))) a <- transmute(a, protein_id=`Protein ID`,symbol=`Protein code`,protein_name=`Protein name`)
  require_cols(a,c('protein_id','symbol','protein_name'))
  a <- a %>% transmute(protein_id=as.character(protein_id),symbol=trimws(as.character(symbol)),protein_name=as.character(protein_name)) %>% distinct()
  unique_key(a,'protein_id'); a
}
read_npx <- function() {
  d <- rename_fields(read_data(input('NPX'))); require_cols(d,c('participant_id','protein_id','result'))
  d <- transmute(d,participant_id,protein_id=as.character(protein_id),npx=num(result))
  unique_key(d,c('participant_id','protein_id')); d
}
primary_contrast <- 'central_vs_general'
contrast_groups <- list(central_vs_nonobese=c(2,1),general_vs_nonobese=c(3,1),concordant_vs_nonobese=c(4,1),central_vs_general=c(2,3))
add_percent <- function(d) mutate(d,percent=100*(2^estimate-1),percent_low=100*(2^conf.low-1),percent_high=100*(2^conf.high-1))
leading_symbols <- c('CPA1','PRSS2','PNLIPRP2','CPA2','CTRB1','AMY2A','CELA3A','CPB1','AMY2B','CELA2A','PNLIPRP1','CTRL','PLCB2','PNLIP')
key_symbols <- c(leading_symbols,'FGF21','GP2','GCG','PPY','PAEP')

# Date parser for the authorised diagnosis and baseline exports.
parse_study_date <- function(x) {
  if(inherits(x,'Date')) return(x)
  if(inherits(x,'POSIXt')) return(as.Date(x))
  if(is.numeric(x)) return(as.Date(x,origin='1899-12-30'))
  y<-trimws(as.character(x)); z<-as.Date(y,format='%Y-%m-%d')
  for(fmt in c('%d/%m/%Y','%d%b%Y')) {i<-is.na(z)&!is.na(y); z[i]<-as.Date(y[i],format=fmt)}
  z
}
