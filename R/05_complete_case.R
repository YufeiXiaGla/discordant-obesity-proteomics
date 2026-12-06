# Protein-specific observed NPX models with plate- and assay-specific LOD filtering.
read_lod_joined <- function(b,npx=read_npx()) {
  require_cols(b,c('participant_id','plate')); a<-read_annotation()
  l<-read_data(input('LOD')); require_cols(l,c('Instance','PlateID','Assay','LOD'))
  l<-l %>% filter(Instance==0) %>% transmute(plate=normalise_key(PlateID),symbol=trimws(as.character(Assay)),lod=num(LOD)) %>% distinct()
  unique_key(l,c('plate','symbol'))
  npx %>% inner_join(transmute(b,participant_id,plate=normalise_key(plate)),by='participant_id') %>% left_join(select(a,protein_id,symbol),by='protein_id') %>% left_join(l,by=c('plate','symbol'))
}
lod_stats <- function(z,ids,n) {
  s<-z %>% filter(protein_id %in% ids) %>% group_by(protein_id) %>% summarise(n_records=n(),observed=sum(!is.na(npx)),below=sum(!is.na(npx)&!is.na(lod)&npx<lod),unknown_lod=sum(!is.na(npx)&is.na(lod)),.groups='drop')
  data.frame(protein_id=ids) %>% left_join(s,by='protein_id') %>% mutate(across(c(n_records,observed,below,unknown_lod),~replace_na(.x,0L)),n=n,missing_percent=100*(n-observed)/n,below_lod_percent_all=100*below/n,below_lod_percent_observed=ifelse(observed>0,100*below/observed,NA_real_),unknown_lod_percent_observed=ifelse(observed>0,100*unknown_lod/observed,NA_real_))
}
run_lod_summary <- function() {
  b<-readRDS(out('baseline_cleaned.rds')); ids<-protein_ids(load_imputation()); z<-read_lod_joined(b)
  s<-lod_stats(z,ids,nrow(b)); save_csv(s,'protein_missingness_lod.csv')
  d<-bind_rows(transmute(s,measure='Missing NPX',percent=missing_percent),transmute(s,measure='Below LOD among observed NPX',percent=below_lod_percent_observed))
  p<-ggplot2::ggplot(d,ggplot2::aes(percent))+ggplot2::stat_ecdf()+ggplot2::facet_wrap(~measure,ncol=1)+ggplot2::labs(x='Percentage of measurements',y='Cumulative proportion')+ggplot2::theme_bw()
  ggplot2::ggsave(out('missingness_lod_ecdf.pdf'),p,width=6,height=7)
}
run_complete_case <- function() {
  b<-readRDS(out('baseline_cleaned.rds')); a<-read_annotation()
  # Fit all available assays before applying reporting restrictions.
  ids<-NULL
  # Original complete-case eligibility was based on raw (not recoded) covariates.
  require_cols(b,c(raw_covariates,'plate','phenotype'))
  cc<-b[complete.cases(b[raw_covariates]),,drop=FALSE]; cc<-model_data(cc)
  save_csv(as.data.frame(table(cc$phenotype)),'complete_case_group_sizes.csv')
  z<-read_lod_joined(cc); if(is.null(ids)) ids<-unique(z$protein_id); s<-lod_stats(z,ids,nrow(cc)); save_csv(s,'complete_case_lod_stats.csv')
  s$eligible<-round(s$below_lod_percent_all,2)<20
  z<-z %>% filter(protein_id %in% ids,!is.na(npx),!is.na(lod),npx>=lod)
  cc$ethnicity_code<-num(cc$ethnicity_code)
  covs<-c(base_covariates,'ethnicity_code')
  f<-reformulate(c('phenotype',covs),'npx')
  z<-split(z[c('participant_id','protein_id','npx')],z$protein_id)
  res<-bind_rows(lapply(intersect(ids,names(z)),function(id) {
    d<-inner_join(cc,z[[id]],by='participant_id'); if(nrow(d)<10)return(NULL)
    fit<-lm(f,d); counts<-table(factor(model.frame(fit)$phenotype,levels=levels_group)); df<-df.residual(fit)
    if(df<=0)return(NULL)
    bind_rows(lapply(names(contrast_groups),function(k) {
      g<-contrast_groups[[k]]; if(any(counts[g]==0))return(NULL)
      v<-contrast_stats(fit,contrast_vector(fit,g)); se<-sqrt(v['u']); crit<-qt(.975,df)
      data.frame(protein_id=id,contrast=k,n_group1=as.integer(counts[g[1]]),n_group2=as.integer(counts[g[2]]),n_comparison=as.integer(sum(counts[g])),n_available=nobs(fit),estimate=unname(v['q']),std.error=unname(se),conf.low=unname(v['q']-crit*se),conf.high=unname(v['q']+crit*se),p.value=unname(2*pt(-abs(v['q']/se),df)))
    }))
  })) %>% left_join(select(s,protein_id,eligible,below_lod_percent_all),by='protein_id')
  res<-res %>% group_by(contrast) %>% mutate(FDR=p.adjust(p.value,'BH')) %>% ungroup()
  save_csv(res,'associations_complete_case_all_fitted.csv')
  res<-res %>% filter(eligible,n_group1>=500,n_group2>=500)
  res<-res %>% left_join(a,by='protein_id') %>% add_percent()
  save_csv(res,'associations_complete_case.csv'); invisible(res)
}
run_agreement <- function() {
  mi<-read.csv(out('associations_primary.csv'),colClasses=c(protein_id='character')) %>% filter(contrast==primary_contrast)
  cc<-read.csv(out('associations_complete_case.csv'),colClasses=c(protein_id='character')) %>% filter(contrast==primary_contrast)
  d<-inner_join(mi,cc,by='protein_id',suffix=c('_mi','_cc')) %>% filter(if_all(c(estimate_mi,estimate_cc,conf.low_mi,conf.low_cc,conf.high_mi,conf.high_cc),~is.finite(.x))); stopifnot(nrow(d)>0)
  d<-mutate(d,agree=sign(estimate_mi)==sign(estimate_cc),overlap=conf.low_mi<=conf.high_cc & conf.low_cc<=conf.high_mi,mi_in_cc=estimate_mi>=conf.low_cc & estimate_mi<=conf.high_cc)
  sig<-d$FDR_mi<.05; cs<-d$FDR_cc<.05
  # Select the 20 largest positive and 20 most negative MI coefficients among
  # common estimable proteins, without significance filtering.
  pos<-d %>% filter(estimate_mi>0) %>% arrange(desc(estimate_mi)) %>% slice_head(n=20)
  neg<-d %>% filter(estimate_mi<0) %>% arrange(estimate_mi) %>% slice_head(n=20)
  key<-c(pos$protein_id,neg$protein_id); kk<-d$protein_id %in% key
  save_csv(d[match(key,d$protein_id),,drop=FALSE],'mi_cc_key_proteins.csv')
  save_csv(data.frame(n=nrow(d),pearson=cor(d$estimate_mi,d$estimate_cc),spearman=cor(d$estimate_mi,d$estimate_cc,method='spearman'),direction_all=mean(d$agree),direction_mi_significant=mean(d$agree[sig]),ci_overlap=mean(d$overlap),mi_in_cc=mean(d$mi_in_cc),ci_overlap_mi_significant=mean(d$overlap[sig]),mi_significant=sum(sig),cc_significant=sum(cs),both_significant=sum(sig&cs),retention_mi=mean(cs[sig]),retention_cc=mean(sig[cs]),key_n=sum(kk),key_both_significant=sum(kk&sig&cs),key_direction=mean(d$agree[kk]),jaccard=sum(sig&cs)/sum(sig|cs),key_positive_both=sum(d$protein_id %in% pos$protein_id & sig & cs),key_negative_both=sum(d$protein_id %in% neg$protein_id & sig & cs)),'mi_cc_agreement_summary.csv')
  save_csv(d,'mi_cc_agreement.csv')
  p<-ggplot2::ggplot(d,ggplot2::aes(estimate_mi,estimate_cc))+ggplot2::geom_point(alpha=.45)+ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+ggplot2::labs(x='MI coefficient',y='Complete-case coefficient')+ggplot2::theme_bw()
  ggplot2::ggsave(out('mi_cc_agreement.pdf'),p,width=6,height=6)
}
