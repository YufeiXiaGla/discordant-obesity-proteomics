# PDFF analyse: parimary and sensitivity.
# The larger imaging cohort uses imaging-visit anthropometry.
prepare_imaging_full <- function() {
  d<-rename_fields(read_data(input('IMAGING_FULL')),
    c(participant_id='n_eid',whtr='WHtR',ethnicity='ethnicity_group',education='university_edu',smoking='current_smoker',lipid_med='lipid_lowering',bp_med='antihypertensive',alcohol='alcohol_units_weekly',activity='met_min_week',diet='diet_qual',body_fat='body_fat_percentage',liver_pdff='liverpdff',pancreas_pdff='pancreapdff'))
  unique_key(d,'participant_id')
  p<-input('IMAGING_AUXILIARY',FALSE)
  if(!is.null(p)) {
    a<-rename_fields(read_data(p)); unique_key(a,'participant_id')
    if('pancreas_pdff' %in% names(a) && !'pancreas_pdff' %in% names(d)) d$pancreas_pdff<-a$pancreas_pdff[match(d$participant_id,a$participant_id)]
    if('diet_quality' %in% names(a) && !'diet' %in% names(a))a$diet<-a$diet_quality
    require_cols(a,c('body_fat','diet','liver_pdff'))
    for(v in c('body_fat','diet','liver_pdff')) d[[v]]<-a[[v]][match(d$participant_id,a$participant_id)]
  }
  require_cols(d,c('bmi','whtr',base_covariates,'body_fat','liver_pdff','pancreas_pdff'))
  d$phenotype<-classify(num(d$bmi),num(d$whtr)); d
}
prepare_imaging_primary <- function(b) {
  d<-b; require_cols(d,c('central_obesity','general_obesity','ethnicity_code'))
  d$phenotype<-factor(2*num(d$general_obesity)+num(d$central_obesity),levels=0:3,labels=levels_group)
  d$ethnicity<-as.character(d$ethnicity_code)
  d$sex<-as.character(factor(num(d$sex),levels=c(0,1),labels=c('Female','Male')))
  d %>% filter(!is.na(liver_pdff),!is.na(pancreas_pdff),!is.na(phenotype))
}
run_pdff_selection <- function(b) {
  require_cols(b,c('liver_pdff','pancreas_pdff',raw_covariates,'bmi','whtr','body_fat','waist','height'))
  b$ethnicity<-ethnicity_group(b$ethnicity_code); b$available<-!is.na(b$liver_pdff)|!is.na(b$pancreas_pdff)
  cont<-c('age','townsend','alcohol','diet','activity','bmi','whtr','body_fat','waist','height'); catvars<-c('sex','ethnicity','education','smoking','lipid_med','bp_med')
  r<-list()
  for(g in levels_group[2:3]) {
    d<-b[b$phenotype==g,,drop=FALSE]; a<-d[d$available,,drop=FALSE]; z<-d[!d$available,,drop=FALSE]
    for(v in cont) {
      x<-a[[v]]; y<-z[[v]]; den<-sqrt((var(x,na.rm=TRUE)+var(y,na.rm=TRUE))/2)
      r[[length(r)+1L]]<-data.frame(phenotype=g,variable=v,level=NA_character_,n_available=sum(!is.na(x)),n_unavailable=sum(!is.na(y)),available=mean(x,na.rm=TRUE),unavailable=mean(y,na.rm=TRUE),sd_available=sd(x,na.rm=TRUE),sd_unavailable=sd(y,na.rm=TRUE),SMD=abs((mean(x,na.rm=TRUE)-mean(y,na.rm=TRUE))/den))
    }
    for(v in catvars)for(l in sort(unique(na.omit(as.character(d[[v]]))))) {
      p<-sum(a[[v]]==l,na.rm=TRUE)/nrow(a); q<-sum(z[[v]]==l,na.rm=TRUE)/nrow(z)
      r[[length(r)+1L]]<-data.frame(phenotype=g,variable=v,level=l,n_available=nrow(a),n_unavailable=nrow(z),available=p,unavailable=q,sd_available=NA_real_,sd_unavailable=NA_real_,SMD=abs((p-q)/sqrt((p*(1-p)+q*(1-q))/2)))
    }
  }
  save_csv(bind_rows(r),'pdff_selection_characteristics.csv')
}
run_imaging <- function() {
  b<-readRDS(out('baseline_cleaned.rds')); run_pdff_selection(b)
  small<-prepare_imaging_primary(b); large<-prepare_imaging_full()
  if(all(c('assessment_date','imaging_date') %in% names(small))) {
    z<-small[small$phenotype %in% levels_group[2:3],,drop=FALSE]
    years<-as.numeric(parse_study_date(z$imaging_date)-parse_study_date(z$assessment_date))/365.25
    save_csv(data.frame(n=sum(is.finite(years)),median=median(years,na.rm=TRUE),q25=quantile(years,.25,na.rm=TRUE),q75=quantile(years,.75,na.rm=TRUE)),'baseline_to_imaging_interval.csv')
  }
  catvars<-c('phenotype','sex','ethnicity','education','smoking','lipid_med','bp_med'); cont<-c('age','townsend','alcohol','activity','diet','body_fat')
  all_desc<-all_emm<-all_diff<-all_n<-list()
  for(sample in c('proteomic_subset','larger_imaging'))for(organ in c('liver_pdff','pancreas_pdff')) {
    d<-if(sample=='proteomic_subset')small else large
    require_cols(d,c(catvars,cont,organ)); d<-d[!is.na(d[[organ]])&!is.na(d$phenotype),,drop=FALSE]
    before<-table(factor(d$phenotype,levels=levels_group))
    if(sample=='larger_imaging') d<-d[complete.cases(d[c(catvars,cont)]),,drop=FALSE]
    all_n[[length(all_n)+1L]]<-data.frame(sample=sample,organ=organ,phenotype=names(before),before=as.integer(before),after=as.integer(table(factor(d$phenotype,levels=levels_group))))
    for(s in c('All','Female','Male')) {
      z<-if(s=='All')d else d[d$sex==s & !is.na(d$sex),,drop=FALSE]
      z$phenotype<-factor(z$phenotype,levels=levels_group)
      desc<-z %>% group_by(phenotype) %>% summarise(n=n(),mean=mean(.data[[organ]]),sd=sd(.data[[organ]]),median=median(.data[[organ]]),q25=quantile(.data[[organ]],.25),q75=quantile(.data[[organ]],.75),.groups='drop')
      all_desc[[length(all_desc)+1L]]<-mutate(desc,sample=sample,organ=organ,sex_stratum=s)
      if(sample=='proteomic_subset') {
        for(v in cont) z[[v]][is.na(z[[v]])]<-median(z[[v]],na.rm=TRUE)
        for(v in setdiff(catvars,'phenotype')) {x<-as.character(z[[v]]); x[is.na(x)]<-'Missing'; z[[v]]<-x}
      }
      for(v in catvars) z[[v]]<-factor(z[[v]])
      cat_use<-catvars[vapply(z[catvars],function(x)nlevels(droplevels(x))>=2,logical(1))]
      for(bf in c(FALSE,TRUE)) {
        f<-reformulate(c(cat_use,setdiff(cont,if(bf)character() else 'body_fat')),organ)
        fit<-lm(f,z); emm<-emmeans::emmeans(fit,~phenotype)
        e<-as.data.frame(confint(emm)); p<-as.data.frame(summary(pairs(emm,adjust='tukey'),infer=c(TRUE,TRUE)))
        all_emm[[length(all_emm)+1L]]<-mutate(e,sample=sample,organ=organ,sex_stratum=s,body_fat_adjusted=bf)
        all_diff[[length(all_diff)+1L]]<-mutate(p,sample=sample,organ=organ,sex_stratum=s,body_fat_adjusted=bf)
      }
    }
    plot_data<-d %>% filter(phenotype %in% levels_group[2:3])
    # Only aggregate summaries are intended for export review. Violin plot remains private.
    p<-ggplot2::ggplot(plot_data,ggplot2::aes(phenotype,.data[[organ]],fill=phenotype))+ggplot2::geom_violin(trim=TRUE)+ggplot2::geom_boxplot(width=.15,outlier.shape=NA)+ggplot2::theme_bw()+ggplot2::labs(x=NULL,y='PDFF (%)')+ggplot2::theme(legend.position='none')
    ggplot2::ggsave(out(paste0('pdff_',sample,'_',organ,'_violin.pdf')),p,width=7,height=5)
  }
  save_csv(bind_rows(all_n),'pdff_sample_counts.csv'); save_csv(bind_rows(all_desc),'pdff_descriptive.csv'); save_csv(bind_rows(all_emm),'pdff_adjusted_means.csv'); save_csv(bind_rows(all_diff),'pdff_pairwise_tukey.csv')
  save_csv(filter(bind_rows(all_diff),contrast=='Central obesity only - General obesity only'),'pdff_discordant_differences.csv')
  e<-bind_rows(all_emm) %>% filter(phenotype %in% levels_group[2:3])
  p<-ggplot2::ggplot(e,ggplot2::aes(emmean,phenotype,color=body_fat_adjusted))+ggplot2::geom_point(position=ggplot2::position_dodge(width=.5))+ggplot2::geom_errorbar(ggplot2::aes(xmin=lower.CL,xmax=upper.CL),orientation='y',position=ggplot2::position_dodge(width=.5),width=.15)+ggplot2::facet_grid(sample+organ~sex_stratum,scales='free_x')+ggplot2::theme_bw()+ggplot2::labs(x='Adjusted PDFF (%)',y=NULL)
  ggplot2::ggsave(out('pdff_adjusted_means.pdf'),p,width=12,height=10)
}
