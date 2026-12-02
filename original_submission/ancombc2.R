# ANCOM-BC2: six continuous phenotypes and the PBF >=P90 versus <P50 contrast.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
src <- normalizePath(args[1]); out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(foreach);library(doRNG)})
stopifnot(requireNamespace('nloptr',quietly=TRUE))
script <- sub('^--file=','',commandArgs()[grepl('^--file=',commandArgs())])
official <- file.path(dirname(normalizePath(script)),'vendor','ANCOMBC','R')
files <- c('utils.R','data_sanity_check.R','ancombc_bias_correct.R','ancombc_prep.R','ancombc_mult.R','ancombc2.R')
for(name in files) source(file.path(official,name))
write.csv(data.frame(file=files,MD5=unname(tools::md5sum(file.path(official,files)))),
          file.path(out,'ANCOMBC_source_checksums.csv'),row.names=FALSE)
read_counts <- function(name) as.matrix(read.csv(file.path(src,name),row.names=1,check.names=FALSE))
reference <- read_counts('Eligible_genus_counts.csv')
family <- read_counts('Eligible_family_counts.csv')
stopifnot(nrow(reference)==70,nrow(family)==34)
meta <- read.csv(file.path(src,'Child_analysis_data.csv'))
ys <- c('z_wfa','z_hfa','z_bfa','PBF','FMI','append_FFMI')
covars <- c('age_f','sex_fol','age_mom_b','bmi_preprg','edu_grad','bw_zscore','delivery_cs')
for(level in c('genus','family')) {
  catalog <- read.csv(file.path(src,paste0(toupper(substr(level,1,1)),substring(level,2),'_filtering.csv')))
  tables <- list(); sensitivities <- list()
  for(endpoint in c(ys,'binary')) {
    if(endpoint=='binary') {
      file <- file.path(src,'Grouped_PBF_metadata.csv')
      if(!file.exists()) stop('Grouped_PBF_metadata.csv is required for the reported PBF contrast')
      dat <- read.csv(file); dat$target <- dat$high; seed <- 20261103
      stopifnot(nrow(dat)==52,sum(dat$target)==15)
    } else {
      dat <- meta; dat$target <- dat[[paste0('z_',endpoint)]]
      seed <- 20261102+6+match(endpoint,ys)
      stopifnot(nrow(dat)==72)
    }
    rownames(dat) <- dat$sample_id
    O <- if(level=='genus') reference else family
    O <- O[,rownames(dat),drop=FALSE]; ref <- reference[,rownames(dat),drop=FALSE]
    for(v in c('age_f','age_mom_b','bmi_preprg','bw_zscore')) dat[[v]] <- dat[[v]]-mean(dat[[v]])
    X <- model.matrix(reformulate(c('target',covars)),dat)
    stopifnot(qr(X)$rank==ncol(X))
    fit_model <- function(pc,sensitivity,alpha) ancombc2(
      data=ref,aggregate_data=if(level=='genus' && endpoint!='binary' && sensitivity) NULL else O,
      meta_data=dat,taxa_are_rows=TRUE,fix_formula=paste(c('target',covars),collapse=' + '),
      rand_formula=NULL,p_adj_method='BH',pseudo=pc,pseudo_sens=sensitivity,
      prv_cut=0,lib_cut=0,s0_perc=.05,group=NULL,struc_zero=FALSE,alpha=alpha,n_cl=1,
      verbose=FALSE,global=FALSE,pairwise=FALSE,dunnet=FALSE,trend=FALSE,
      iter_control=list(tol=1e-4,max_iter=50,verbose=FALSE),
      em_control=list(tol=1e-5,max_iter=100),lme_control=NULL)
    set.seed(seed);fit <- fit_model(0,TRUE,.05);r <- fit$res
    counts <- O[r$taxon,,drop=FALSE]
    rank <- apply(counts,1,function(v) qr(X[v>0,,drop=FALSE])$rank)
    df <- rowSums(counts>0)-rank
    ok <- rank==ncol(X)&df>0&is.finite(r$se_target)&r$se_target>0&is.finite(r$p_target)
    crit <- qt(.975,pmax(df,1))
    tab <- data.frame(id=r$taxon,endpoint=endpoint,n=nrow(dat),n_detected=rowSums(counts>0),
      beta=r$lfc_target,se=r$se_target,ci_low=r$lfc_target-crit*r$se_target,
      ci_high=r$lfc_target+crit*r$se_target,p=r$p_target,q_native=r$q_target,
      df=df,estimable=ok,ss_score=fit$ss_tab$ss_prim_target[match(r$taxon,fit$ss_tab$taxon)],
      diff_robust=r$diff_robust_target)
    idx <- match(tab$id,catalog[[paste0(level,'_id')]])
    stopifnot(!anyNA(idx));tab$taxon <- catalog[[level]][idx];tab$lineage <- catalog$lineage[idx]
    tables[[endpoint]] <- tab
    # The internal sensitivity threshold is 0.10; main family correction remains 0.05.
    set.seed(seed)
    grid <- lapply(c(0,.1,.5,1),function(pc) {
      f <- fit_model(pc,FALSE,.10);r <- f$res
      df <- if(pc==0) rowSums(O[r$taxon,,drop=FALSE]>0)-ncol(X) else nrow(X)-ncol(X)
      crit <- qt(.975,df)
      data.frame(id=r$taxon,endpoint=endpoint,pseudo=pc,beta=r$lfc_target,
        ci_low=r$lfc_target-crit*r$se_target,ci_high=r$lfc_target+crit*r$se_target,
        p=r$p_target,q_fit=r$q_target)
    })
    sensitivities[[endpoint]] <- do.call(rbind,grid)
    saveRDS(fit,file.path(out,paste(level,endpoint,'fit.rds',sep='_')))
  }
  cont <- do.call(rbind,tables[ys]); binary <- tables[['binary']]
  adjust <- function(z) {z$q <- p.adjust(ifelse(z$estimable,z$p,NA),'BH',n=nrow(z));z}
  cont <- adjust(cont); binary <- adjust(binary)
  primary <- rbind(cont,binary)
  ss <- do.call(rbind,sensitivities)
  consistency <- aggregate(q_fit~id+endpoint,ss,function(x) length(x)==4 && all(is.finite(x)&x<=.10),na.action=na.pass)
  names(consistency)[3] <- 'consistent_q10'
  ss <- merge(ss,consistency,by=c('id','endpoint'),all.x=TRUE)
  ss <- merge(ss,primary[c('id','endpoint','taxon','q')],by=c('id','endpoint'),all.x=TRUE)
  ss$joint_pass_q10 <- ss$consistent_q10 & ss$q<.05
  write.csv(cont,file.path(out,paste0('ANCOM_',level,'_continuous.csv')),row.names=FALSE)
  write.csv(binary,file.path(out,paste0('ANCOM_',level,'_grouped.csv')),row.names=FALSE)
  write.csv(ss,file.path(out,paste0('ANCOM_',level,'_pseudocounts.csv')),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
