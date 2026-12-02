# Extract the three reported indices from saved rarefactions.
# If the saved object is absent, generate 100 rarefactions using a supplied seed.
args <- commandArgs(TRUE)
stopifnot(length(args)>=2)
inputs <- normalizePath(args[1]); out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
meta <- read.csv(file.path(out,'Child_analysis_data.csv'))
file <- file.path(inputs,'Community_analysis_objects.rds')
if(file.exists(file)) {
  obj <- readRDS(file)
  H <- obj$rarefied_Shannon; S <- obj$rarefied_Observed; D <- obj$rarefied_Simpson
  if(is.null(rownames(H))) {
    ids <- obj$sample_id
    if(is.null(ids)) ids <- read.csv(file.path(inputs,'Metadata_72.csv'))$sample_id
    stopifnot(length(ids)==72,!anyDuplicated(ids))
    rownames(H) <- rownames(S) <- rownames(D) <- ids
  }
  stopifnot(setequal(rownames(H),meta$sample_id))
  H <- H[meta$sample_id,,drop=FALSE]; S <- S[meta$sample_id,,drop=FALSE]; D <- D[meta$sample_id,,drop=FALSE]
} else {
  stopifnot(length(args)==3,requireNamespace('vegan',quietly=TRUE))
  seed <- as.integer(args[3]); stopifnot(!is.na(seed)); set.seed(seed)
  X <- t(as.matrix(read.csv(file.path(out,'Bacterial_ASV_counts.csv'),row.names=1,check.names=FALSE)))
  X <- X[meta$sample_id,,drop=FALSE]; stopifnot(all(rowSums(X)>=60000))
  H <- S <- D <- matrix(NA_real_,nrow(X),100,dimnames=list(rownames(X),NULL))
  for(i in seq_len(100)) {
    rare <- vegan::rrarefy(X,60000)
    H[,i] <- vegan::diversity(rare,'shannon')
    S[,i] <- rowSums(rare>0)
    D[,i] <- vegan::diversity(rare,'simpson')
  }
  saveRDS(list(rarefied_Shannon=H,rarefied_Observed=S,rarefied_Simpson=D,seed=seed),
          file.path(out,'Community_analysis_objects.rds'))
}
stopifnot(nrow(H)==72,ncol(H)==100,identical(dim(S),dim(H)),identical(dim(D),dim(H)))
alpha <- data.frame(sample_id=meta$sample_id,sub_ID=meta$sub_ID,
    Observed_ASVs=rowMeans(S),Shannon=rowMeans(H),Simpson_1_minus_D=rowMeans(D))
write.csv(alpha,file.path(out,'Alpha_indices_72.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'Alpha_R_sessionInfo.txt'))
