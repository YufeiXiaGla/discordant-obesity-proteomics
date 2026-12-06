# Baseline characteristics, missingness and phenotype distribution.
run_descriptives <- function() {
  b <- readRDS(out('baseline_cleaned.rds')); b$ethnicity <- ethnicity_group(b$ethnicity_code,TRUE)
  binary <- c('sex','education','smoking','bp_med','lipid_med','insulin')
  continuous <- c('age','townsend','weight','height','bmi','waist','whtr','body_fat','alcohol','diet','activity','sbp','dbp','cholesterol','ldl','hdl','triglycerides','creatinine','cystatin_c','glucose','fasting','hba1c','alp','alt','shbg','crp','ast','ggt','egfr_cr','egfr_cysc')
  vars <- c(binary,'ethnicity',continuous); require_cols(b,vars)
  normal <- setNames(vapply(continuous,function(v) {x<-num(b[[v]]); x<-x[is.finite(x)]; length(x)>2 && sd(x)>0 && v!='fasting' && abs(e1071::skewness(x))<2 && abs(e1071::kurtosis(x))<9},logical(1)),continuous)
  one <- function(d,v) {
    x <- d[[v]]; n <- length(x); z <- x[!is.na(x)]; m <- n-length(z)
    val <- if(!length(z)) NA_character_ else if(v %in% binary) sprintf('%d (%.1f%%)',sum(as.character(z)=='1'),100*mean(as.character(z)=='1')) else if(v=='ethnicity') paste(vapply(levels(b$ethnicity),function(l) sprintf('%s: %d (%.1f%%)',l,sum(z==l),100*mean(z==l)),character(1)),collapse='; ') else if(normal[[v]]) sprintf('%.2f (%.2f)',mean(z),sd(z)) else {q<-quantile(z,c(.25,.5,.75)); sprintf('%.2f (%.2f, %.2f)',q[2],q[1],q[3])}
    data.frame(variable=v,n=n,missing=m,missing_percent=if(n)100*m/n else NA_real_,summary=val)
  }
  rows <- list()
  for(s in c('All','Female','Male')) {
    code <- if(s=='Female') '0' else '1'
    d <- if(s=='All') b else b[!is.na(b$sex) & as.character(b$sex)==code,,drop=FALSE]
    for(g in c('Overall',levels_group)) {
      z <- if(g=='Overall')d else d[d$phenotype==g,,drop=FALSE]
      rows[[length(rows)+1L]] <- bind_rows(lapply(vars,function(v)one(z,v))) %>% mutate(sex_stratum=s,group=g)
    }
  }
  save_csv(bind_rows(rows),'baseline_summary.csv')
  dist <- bind_rows(lapply(c(.50,whtr_primary,.60),function(t) {
    g <- if(t==whtr_primary)b$phenotype else classify(b$bmi,b$whtr,t)
    data.frame(threshold=t,phenotype=levels_group,n=as.integer(table(g)),percent=100*as.integer(table(g))/nrow(b))
  })); save_csv(dist,'whtr_threshold_distribution.csv')
}
