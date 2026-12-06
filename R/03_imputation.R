# MICE(10 datasets, five iterations).
run_imputation <- function() {
  b <- readRDS(out('baseline_cleaned.rds')); original <- attr(b,'mi_columns')
  if(is.null(original)) stop('Missing pre-augmentation column manifest; do not guess MICE predictors.')
  npx <- read_npx(); w <- pivot_wider(npx,names_from=protein_id,values_from=npx)
  proteins <- setdiff(names(w),'participant_id')
  keep <- proteins[colMeans(is.na(w[proteins]))<=.30]
  if(length(keep)!=2920L) warning('Protein count differs from the manuscript.')
  d <- inner_join(select(b,all_of(original)),select(w,participant_id,all_of(keep)),by='participant_id')
  if(nrow(d)!=nrow(b)) stop('Baseline participants missing from NPX export.')
  excluded <- intersect(names(d),c('participant_id','phenotype','assessment_date','imaging_date','t2dm','mace_i20_25','mace_i60_64','mace_i50','mace_i70_74','mace_total','liver_pdff','pancreas_pdff','egfr_cr','egfr_cysc','bmi','whtr','general_obesity','central_obesity','waist','height','K766_portal_hypertension','K767_hepatorenal_syndrome','K763_infarction_liver','K740_hepatic_fibrosis','K746_other_unspecified_cirrhosis','K743_primary_biliary_cirrhosis','K744_secondary_biliary_cirrhosis','K745_biliary_cirrhosis_unspecified','K742_hepatic_fibrosis_with_sclerosis','K741_hepatic_sclerosis','K766_portal_hypertension.y','K767_hepatorenal_syndrome.y','K763_infarction_liver.y',grep('^date_',names(d),value=TRUE)))
  targets <- setdiff(names(d),excluded); targets <- targets[!vapply(d[targets],function(x)all(is.na(x)),logical(1))]
  d <- as.data.frame(d[c(targets,excluded)],check.names=FALSE)
  categorical <- intersect(c('sex','ethnicity_code','education','smoking','lipid_med','bp_med','insulin'),names(d))
  d[categorical] <- lapply(d[categorical],factor)
  method <- mice::make.method(d); method[excluded] <- ''; method[setdiff(targets,categorical)] <- 'pmm'
  pred <- mice::make.predictorMatrix(d); pred[,intersect(c(excluded,keep,grep('\\.y$',names(d),value=TRUE)),colnames(pred))] <- 0
  imp <- mice::mice(d,m=10,maxit=5,method=method,predictorMatrix=pred,seed=12345,printFlag=FALSE)
  saveRDS(imp,out('imputation.rds')); saveRDS(keep,out('protein_ids.rds'))
  invisible(imp)
}
load_imputation <- function() {
  p <- input('EXISTING_MIDS',FALSE)
  imp <- readRDS(if(is.null(p))out('imputation.rds') else p)
  if(!inherits(imp,'mids') || imp$m!=10L) stop('Expected the ten-imputation mids object.')
  imp
}
protein_ids <- function(imp) {
  a <- read_annotation(); ids <- intersect(names(imp$data),a$protein_id)
  if(length(ids)!=2920L) warning('Expected 2,920 protein columns; verify annotation and source.')
  if(!length(ids)) stop('No annotated protein columns.'); ids
}
get_protein <- function(imp,id,i) {
  x <- imp$data[[id]]; w <- imp$where[,id]; y <- imp$imp[[id]]
  if(any(w)&&!is.null(y)&&nrow(y)>0) {stopifnot(sum(w)==nrow(y)); x[w] <- y[[i]]}
  x
}
