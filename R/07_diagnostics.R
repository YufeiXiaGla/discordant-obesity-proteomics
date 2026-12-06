# Imputation diagnostics and selected-protein robustness checks.
run_diagnostics <- function() {
  imp<-load_imputation(); b<-readRDS(out('baseline_cleaned.rds')); a<-read_annotation()
  selected<-a[match(key_symbols,a$symbol),,drop=FALSE]
  stopifnot(!anyNA(selected$protein_id),!anyDuplicated(selected$protein_id),all(selected$protein_id %in% protein_ids(imp)))
  if(file.exists(out('associations_primary.csv'))) {
    top<-read_associations('primary') %>% arrange(desc(estimate)) %>% slice_head(n=5)
    if(!setequal(top$symbol,key_symbols[15:19])) warning('Current top five proteins differ from the manuscript list.')
  }
  if(file.exists(out('primary_pancreatic_leading_edge.csv'))) {
    le<-read.csv(out('primary_pancreatic_leading_edge.csv'),colClasses='character')$entrez_id
    m<-map_entrez(select(selected,protein_id))
    if(!setequal(le,m$entrez_id[seq_along(leading_symbols)])) warning('Current leading edge differs from the manuscript list.')
  }
  v<-c('age','ethnicity_code','townsend','education','smoking','alcohol','diet','activity','body_fat')
  vars<-unique(c(intersect(v,names(imp$data)),intersect(unname(field_map[v]),names(imp$data)),selected$protein_id))
  vars<-vars[vars %in% names(imp$data) & imp$method[vars]!='']
  pdf(out('imputation_trace_plots.pdf'),width=10,height=8)
  for(x in intersect(vars,dimnames(imp$chainMean)[[1]])) {
    if(!any(is.finite(imp$chainMean[x,,]))) next
    par(mfrow=c(1,2))
    for(kind in c('chainMean','chainVar')) {
      z<-imp[[kind]][x,,,drop=TRUE]; if(kind=='chainVar') z<-sqrt(pmax(z,0))
      if(!any(is.finite(z))) {plot.new(); title(main=paste(x,'unavailable')); next}
      matplot(z,type='l',lty=1,xlab='Iteration',ylab=if(kind=='chainMean')'Chain mean' else 'Chain SD',main=x)
    }
  }
  dev.off()
  pdf(out('imputation_observed_imputed.pdf'),width=8,height=5)
  for(x in vars) {
    if(is.numeric(imp$data[[x]]) && !is.null(imp$imp[[x]]) && nrow(imp$imp[[x]])>0) {
      observed<-imp$data[[x]][!is.na(imp$data[[x]])]; imputed<-unlist(imp$imp[[x]],use.names=FALSE)
      if(length(unique(observed))>1 && length(unique(imputed))>1) {
        a1<-density(observed); a2<-density(imputed); plot(a1,xlim=range(a1$x,a2$x),ylim=c(0,max(a1$y,a2$y)),main=x,xlab='Value'); lines(a2,col=2); legend('topright',c('Observed','Imputed'),lty=1,col=1:2,bty='n')
      }
    } else if(is.factor(imp$data[[x]]) && !is.null(imp$imp[[x]]) && nrow(imp$imp[[x]])>0) {
      l<-levels(imp$data[[x]]); obs<-table(factor(imp$data[[x]],levels=l)); im<-table(factor(unlist(lapply(imp$imp[[x]],as.character)),levels=l))
      if(sum(obs)>0&&sum(im)>0)barplot(rbind(prop.table(obs),prop.table(im)),beside=TRUE,legend.text=c('Observed','Imputed'),main=x,las=2)
    }
  }
  dev.off()
  # Participant-level diagnostics will not be exported here.
  save_csv(data.frame(variable=names(imp$method),method=unname(imp$method)),'imputation_methods.csv')
  writeLines(capture.output(print(imp$loggedEvents)),out('imputation_logged_events.txt'))
  write.csv(imp$predictorMatrix,out('imputation_predictor_matrix.csv'))
  covs<-prepare_covariates(imp,b); f<-reformulate(c('phenotype',base_covariates),'npx')
  rows<-list(); diag<-list(); set.seed(12345)
  pdf(out('regression_diagnostics.pdf'),width=10,height=8)
  for(j in seq_len(nrow(selected))) {
    id<-selected$protein_id[j]; sym<-selected$symbol[j]; q<-u<-df<-matrix(NA_real_,imp$m,3)
    for(i in seq_len(imp$m)) {
      d<-covs[[i]]; d$npx<-get_protein(imp,id,i); fit<-lm(f,d)
      C<-contrast_vector(fit,c(2,3)); ols<-contrast_stats(fit,C); hc<-contrast_stats(fit,C,sandwich::vcovHC(fit,type='HC3'))
      cd<-cooks.distance(fit); keep<-is.finite(cd)&cd<=4/nobs(fit)
      ft<-lm(f,model.frame(fit)[keep,,drop=FALSE]); tr<-contrast_stats(ft,contrast_vector(ft,c(2,3)),sandwich::vcovHC(ft,type='HC3'))
      q[i,]<-c(ols['q'],hc['q'],tr['q']); u[i,]<-c(ols['u'],hc['u'],tr['u']); df[i,]<-c(df.residual(fit),df.residual(fit),df.residual(ft))
      diag[[length(diag)+1L]]<-data.frame(symbol=sym,protein_id=id,imputation=i,n=nobs(fit),bp_p=lmtest::bptest(fit)$p.value,cook_gt_4n=sum(!keep),cook_gt_1=sum(cd>1,na.rm=TRUE),max_cook=max(cd,na.rm=TRUE))
      if(i==1) {
        par(mfrow=c(2,2)); ix<-sample(seq_len(nobs(fit)),min(6000,nobs(fit))); sr<-rstandard(fit)
        plot(fitted(fit)[ix],residuals(fit)[ix],pch=16,cex=.3,xlab='Fitted',ylab='Residual',main=sym); abline(h=0,col=2)
        qqnorm(sr,pch=16,cex=.2,main=paste(sym,'Q-Q')); qqline(sr,col=2)
        plot(fitted(fit)[ix],sqrt(abs(sr[ix])),pch=16,cex=.3,xlab='Fitted',ylab='sqrt(|standardised residual|)',main='Scale-location')
        # Sorted values avoid retaining participant order in the plot.
        plot(sort(cd),type='h',main='Cook distance (sorted)',ylab='Cook D',xlab='Rank'); abline(h=4/nobs(fit),col=2)
      }
    }
    for(k in 1:3) rows[[length(rows)+1L]]<-pool_scalar(q[,k],u[,k],min(df[,k]),method='barnard_rubin') %>% mutate(symbol=sym,protein_id=id,method=c('OLS','HC3','HC3_Cook_excluded')[k],relative_efficiency=1/(1+fmi/imp$m))
  }
  dev.off()
  save_csv(bind_rows(rows) %>% add_percent(),'selected_protein_robustness.csv'); save_csv(bind_rows(diag),'regression_diagnostics_summary.csv')
}
