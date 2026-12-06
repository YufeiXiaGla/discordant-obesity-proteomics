# Run from the repository root using Rscript run.R <stage> [analysis].
# Set UKB_* input variables and UKB_OUTPUT_DIR in the authorised environment.
# Stages: extract, baseline, descriptives, imputation, models, lod, complete_case, agreement,
# enrichment, pathway_comparison, diagnostics, imaging, figures_tables.
# Models: primary, body_fat, female, male, female_body_fat, male_body_fat, interaction,
# whtr_060, additional_adjustment, diabetes_exclusions.
# Original study inference and reporting restrictions are retained.
for(f in sort(list.files('R',pattern='\\.R$',full.names=TRUE))) source(f)
args<-commandArgs(trailingOnly=TRUE)
if(!length(args)) stop('Provide a stage. See stage list in run.R.')
arg<-function(i,default) if(length(args)>=i)args[i] else default
stage<-args[1]
switch(stage,
  extract=run_raw_extraction(),
  baseline=run_baseline(),
  descriptives=run_descriptives(),
  imputation=run_imputation(),
  models=run_protein_models(arg(2,'primary')),
  lod=run_lod_summary(),
  complete_case=run_complete_case(),
  agreement=run_agreement(),
  enrichment=run_enrichment(arg(2,'primary')),
  pathway_comparison=run_pathway_comparison(),
  diagnostics=run_diagnostics(),
  imaging=run_imaging(),
  figures_tables=run_figures_tables(),
  stop('Unknown stage. See stage list in run.R.'))
# Record the actual session rather than inventing package versions.
writeLines(capture.output(sessionInfo()),out(paste0('session_',stage,'_',arg(2,'default'),'.txt')))
