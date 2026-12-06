# Reusable plots and result tables.
plot_volcano <- function(d,tag,labels_per_tail=20L,labels_by_p=10L) {
  sig<-d %>% filter(FDR<.05)
  lab<-bind_rows(head(arrange(sig,p.value),labels_by_p),head(arrange(filter(sig,estimate>0),desc(estimate)),labels_per_tail),head(arrange(filter(sig,estimate<0),estimate),labels_per_tail)) %>% distinct(protein_id,.keep_all=TRUE)
  d$logp<- -log10(pmax(d$p.value,.Machine$double.xmin)); lab$logp<- -log10(pmax(lab$p.value,.Machine$double.xmin))
  p<-ggplot2::ggplot(d,ggplot2::aes(estimate,logp,color=FDR<.05))+ggplot2::geom_point(alpha=.65,size=1.3)+ggplot2::geom_hline(yintercept=-log10(.05),linetype=2)+ggplot2::geom_vline(xintercept=0,linetype=3)+ggrepel::geom_text_repel(data=lab,ggplot2::aes(label=symbol),size=2.8,seed=123,max.overlaps=Inf,show.legend=FALSE)+ggplot2::scale_color_manual(values=c('FALSE'='grey70','TRUE'='#246B99'),name='FDR < 0.05')+ggplot2::labs(x='Difference in log2 NPX (first group minus reference)',y='−log10(unadjusted P)',title=gsub('_',' ',tag))+ggplot2::theme_bw()
  ggplot2::ggsave(out(paste0('volcano_',tag,'.pdf')),p,width=9,height=6)
}
plot_enrichment <- function(tag) {
  rows<-list()
  for(direction in c('up','down')) {
    f<-out(paste0(tag,'_',direction,'_ora.csv')); if(!file.exists(f))next
    d<-read.csv(f); if(!nrow(d))next
    rows[[length(rows)+1L]]<-d %>% arrange(p.adjust) %>% slice_head(n=10) %>% mutate(direction=direction)
  }
  d<-bind_rows(rows)
  if(nrow(d)) {
    p<-ggplot2::ggplot(d,ggplot2::aes(-log10(pmax(p.adjust,.Machine$double.xmin)),reorder(Description,-log10(pmax(p.adjust,.Machine$double.xmin))),size=Count,color=p.adjust<.05))+ggplot2::geom_point()+ggplot2::facet_wrap(~direction,scales='free_y')+ggplot2::labs(x='−log10(FDR-adjusted P)',y=NULL,color='FDR < 0.05')+ggplot2::theme_bw()
    ggplot2::ggsave(out(paste0(tag,'_ora_plot.pdf')),p,width=10,height=7)
  }
  f<-out(paste0(tag,'_gsea_full.csv'))
  if(!file.exists(f)) f<-out(paste0(tag,'_gsea.csv'))
  if(file.exists(f)) {
    d<-read.csv(f); if(!nrow(d))return(invisible(NULL))
    d<-bind_rows(d %>% filter(NES>0) %>% arrange(p.adjust) %>% slice_head(n=10),d %>% filter(NES<0) %>% arrange(p.adjust) %>% slice_head(n=10))
    p<-ggplot2::ggplot(d,ggplot2::aes(NES,reorder(Description,NES),fill=p.adjust<.05))+ggplot2::geom_col()+ggplot2::labs(y=NULL,x='Normalised enrichment score',fill='FDR < 0.05')+ggplot2::theme_bw()
    ggplot2::ggsave(out(paste0(tag,'_gsea_plot.pdf')),p,width=9,height=7)
  }
}
run_figures_tables <- function() {
  for(a in c(setdiff(names(analysis_specs),'interaction'),'complete_case')) {
    if(!file.exists(out(paste0('associations_',a,'.csv'))))next
    all<-read_associations(a,NULL)
    for(ct in unique(all$contrast)) {
      d<-filter(all,contrast==ct); tag<-paste(a,ct,sep='_'); plot_volcano(d,tag,if(a=='primary')20L else 10L)
      if(ct==primary_contrast) {
        sig<-filter(d,FDR<.05)
        top<-bind_rows(sig %>% filter(estimate>0) %>% arrange(desc(estimate)) %>% slice_head(n=20) %>% mutate(direction='central obesity only'),sig %>% filter(estimate<0) %>% arrange(estimate) %>% slice_head(n=20) %>% mutate(direction='general obesity only'))
        save_csv(top,paste0('top20_',a,'.csv')); save_csv(sig,paste0('significant_',a,'.csv'))
      }
    }
    plot_enrichment(a)
    if(a %in% c('primary','body_fat'))plot_enrichment(paste0(a,'_uncapped'))
  }
  if(file.exists(out('associations_interaction.csv'))) {
    d<-read_associations('interaction','sex_interaction'); p<-sort(d$p.value)
    qq<-data.frame(expected=-log10(ppoints(length(p))),observed=-log10(pmax(p,.Machine$double.xmin)))
    g<-ggplot2::ggplot(qq,ggplot2::aes(expected,observed))+ggplot2::geom_point(size=1)+ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+ggplot2::labs(x='Expected −log10(P)',y='Observed −log10(P)')+ggplot2::theme_bw()
    ggplot2::ggsave(out('sex_interaction_qq.pdf'),g,width=6,height=6)
    save_csv(d,'sex_interaction_all.csv')
    if(file.exists(out('associations_primary.csv'))) {
      s<-read_associations('primary') %>% filter(FDR<.05)
      save_csv(data.frame(n=nrow(d),significant=sum(d$FDR<.05),primary_significant=nrow(s),interaction_among_primary=sum(d$FDR<.05 & d$protein_id %in% s$protein_id)), 'interaction_summary.csv')
    }
  }
  if(all(file.exists(vapply(c('primary','female','male'),function(a)out(paste0('associations_',a,'.csv')),character(1))))) {
    d<-bind_rows(lapply(c('primary','female','male'),function(a)read_associations(a) %>% mutate(stratum=a))) %>% filter(symbol %in% leading_symbols)
    d$symbol<-factor(d$symbol,levels=rev(leading_symbols)); save_csv(d,'leading_edge_overall_and_sex.csv')
    if(file.exists(out('associations_interaction.csv'))) {
      it<-read_associations('interaction','sex_interaction') %>% filter(symbol %in% leading_symbols) %>% select(protein_id,interaction_estimate=estimate,interaction_p=p.value,interaction_fdr=FDR)
      save_csv(left_join(d,it,by='protein_id'),'leading_edge_sex_and_interaction.csv')
    }
    p<-ggplot2::ggplot(d,ggplot2::aes(estimate,symbol,color=stratum))+ggplot2::geom_vline(xintercept=0,linetype=2)+ggplot2::geom_point(position=ggplot2::position_dodge(width=.6))+ggplot2::geom_errorbar(ggplot2::aes(xmin=conf.low,xmax=conf.high),orientation='y',position=ggplot2::position_dodge(width=.6),width=.15)+ggplot2::labs(x='Adjusted difference in log2 NPX',y=NULL)+ggplot2::theme_bw()
    ggplot2::ggsave(out('leading_edge_sex_forest.pdf'),p,width=8,height=7)
  }
  if(all(file.exists(vapply(c('primary','body_fat'),function(a)out(paste0('associations_',a,'.csv')),character(1))))) {
    d<-bind_rows(lapply(c('primary','body_fat'),function(a)read_associations(a) %>% mutate(model=a))) %>% filter(symbol %in% key_symbols)
    save_csv(d,'key_proteins_body_fat_comparison.csv'); d$symbol<-factor(d$symbol,levels=rev(key_symbols))
    p<-ggplot2::ggplot(d,ggplot2::aes(estimate,symbol,color=model))+ggplot2::geom_vline(xintercept=0,linetype=2)+ggplot2::geom_point(position=ggplot2::position_dodge(width=.6))+ggplot2::geom_errorbar(ggplot2::aes(xmin=conf.low,xmax=conf.high),orientation='y',position=ggplot2::position_dodge(width=.6),width=.15)+ggplot2::labs(x='Adjusted difference in log2 NPX',y=NULL)+ggplot2::theme_bw()
    ggplot2::ggsave(out('key_proteins_body_fat_forest.pdf'),p,width=8,height=8)
  }
}
