# KEGG ORA and GSEA using the protein-to-gene mapping.
read_gene_mapping <- function() {
  a<-read_data(input('GENE_MAPPING'))
  if(all(c('coding','meaning') %in% names(a))) a<-transmute(a,protein_id=as.character(coding),gene_symbol=trimws(sub(';.*$','',meaning)))
  require_cols(a,c('protein_id','gene_symbol')); a<-distinct(transmute(a,protein_id=as.character(protein_id),gene_symbol=trimws(as.character(gene_symbol))))
  unique_key(a,'protein_id'); a
}
map_entrez <- function(d) {
  d<-left_join(d,read_gene_mapping(),by='protein_id'); keys<-unique(na.omit(d$gene_symbol)); keys<-keys[nzchar(keys)]
  if(!length(keys))stop('No valid gene symbols.')
  db<-org.Hs.eg.db::org.Hs.eg.db
  ids<-AnnotationDbi::mapIds(db,keys=keys,column='ENTREZID',keytype='SYMBOL',multiVals='first')
  d$entrez_id<-unname(as.character(ids[match(d$gene_symbol,names(ids))])); d
}
check_kegg <- function() {
  info<-KEGGREST::keggInfo('kegg'); writeLines(info,out('kegg_release.txt'))
  if(!grepl('Release 120\\.0',paste(info,collapse=' ')) && Sys.getenv('UKB_ALLOW_OTHER_KEGG')!='yes') stop('KEGG release is not 120.0. Supply archived results/annotation or explicitly permit a newer release for a sensitivity run.')
}
read_associations <- function(analysis,contrast=primary_contrast) {
  d<-read.csv(out(paste0('associations_',analysis,'.csv')),colClasses=c(protein_id='character'),check.names=FALSE)
  if(!is.null(contrast)) d<-filter(d,.data$contrast==.env$contrast)
  d
}
enrich_one <- function(d,tag,cap=200L,gsea=TRUE) {
  d<-map_entrez(d); universe<-unique(na.omit(d$entrez_id))
  save_csv(data.frame(input_proteins=nrow(d),mapped_proteins=sum(!is.na(d$entrez_id)),unique_entrez=length(universe)),paste0(tag,'_gsea_mapping.csv'))
  for(direction in c('up','down')) {
    q<-d %>% filter(FDR<.05,if(direction=='up')estimate>.05 else estimate< -.05) %>% arrange(p.value)
    if(is.finite(cap)) q<-head(q,cap)
    g<-unique(na.omit(q$entrez_id)); stem<-paste(tag,direction,sep='_')
    save_csv(q,paste0(stem,'_ora_input.csv'))
    save_csv(data.frame(input_proteins=nrow(q),mapped_proteins=sum(!is.na(q$entrez_id)),unique_entrez=length(g)),paste0(stem,'_ora_mapping.csv'))
    if(length(g)<10)next
    res<-clusterProfiler::enrichKEGG(gene=g,universe=universe,organism='hsa',keyType='ncbi-geneid',pvalueCutoff=1,pAdjustMethod='BH',qvalueCutoff=.2,minGSSize=10,maxGSSize=500)
    if(!is.null(res)) {saveRDS(res,out(paste0(stem,'_ora.rds'))); save_csv(as.data.frame(res),paste0(stem,'_ora.csv'))}
  }
  if(gsea) {
    r<-d %>% filter(!is.na(entrez_id)) %>% group_by(entrez_id) %>% summarise(estimate=mean(estimate),.groups='drop')
    gene_list<-sort(setNames(r$estimate,r$entrez_id),decreasing=TRUE)
    set.seed(123)
    # One run per contrast, rather than repeating identical GSEA in the ORA loop.
    # clusterProfiler 4.19.8 uses the enrichit multilevel implementation.
    res<-clusterProfiler::gseKEGG(geneList=gene_list,organism='hsa',keyType='kegg',pvalueCutoff=.1,pAdjustMethod='BH',minGSSize=10,maxGSSize=500,exponent=1,verbose=FALSE)
    if(!is.null(res)) {
      saveRDS(res,out(paste0(tag,'_gsea.rds'))); tab<-as.data.frame(res); save_csv(tab,paste0(tag,'_gsea.csv'))
      if('hsa04972' %in% tab$ID) {
        x<-tab[tab$ID=='hsa04972',,drop=FALSE]; le<-strsplit(x$core_enrichment,'/',fixed=TRUE)[[1]]
        save_csv(data.frame(entrez_id=le),paste0(tag,'_pancreatic_leading_edge.csv'))
      }
    }
    # Run.
    set.seed(123)
    full<-clusterProfiler::gseKEGG(geneList=gene_list,organism='hsa',keyType='kegg',pvalueCutoff=1,pAdjustMethod='BH',minGSSize=10,maxGSSize=500,exponent=1,verbose=FALSE)
    if(!is.null(full)) {saveRDS(full,out(paste0(tag,'_gsea_full.rds'))); save_csv(as.data.frame(full),paste0(tag,'_gsea_full.csv'))}
  }
}
run_enrichment <- function(analysis='primary') {
  check_kegg(); d<-read_associations(analysis)
  enrich_one(d,analysis,cap=200L)
  if(analysis %in% c('primary','body_fat')) enrich_one(d,paste0(analysis,'_uncapped'),cap=Inf,gsea=FALSE)
}
run_pathway_comparison <- function() {
  r<-list()
  for(a in c('primary','body_fat')) for(method in c('ora','gsea')) {
    f<-if(method=='ora')paste0(a,'_uncapped_up_ora.rds') else paste0(a,'_gsea.rds')
    if(!file.exists(out(f)) && method=='gsea') f<-paste0(a,'_gsea_full.rds')
    if(!file.exists(out(f)))next
    obj<-readRDS(out(f)); tab<-as.data.frame(obj)
    # ORA display filters can hide non-significant pathways; inspect the result slot as well.
    if(!is.null(obj@result))tab<-obj@result
    q<-tab[tab$ID=='hsa04972',,drop=FALSE]
    if(!nrow(q) && method=='gsea' && file.exists(out(paste0(a,'_gsea_full.rds')))) {
      obj<-readRDS(out(paste0(a,'_gsea_full.rds'))); tab<-obj@result
      q<-tab[tab$ID=='hsa04972',,drop=FALSE]
      if(nrow(q)) q$output_filter<-'full_output_rerun'
    }
    if(nrow(q))r[[length(r)+1L]]<-mutate(q,analysis=a,method=method)
  }
  save_csv(bind_rows(r),'pancreatic_pathway_comparison.csv')
}
