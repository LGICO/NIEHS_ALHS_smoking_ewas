## Weighted EUR and TA EWAS sensitivity analysis with year 5 in the early group.
## The existing <5-year analyses are written by 09_former_smoker_stratified_analysis.R.
allocated_cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2"))
stopifnot(!is.na(allocated_cpus), allocated_cpus >= 2L)
options(cl.cores=allocated_cpus-1L)

library(dplyr)
## Run from the repository root.
project_dir <- "."
output_dir <- file.path(project_dir, "output")
load("751_clean_pc.rdata")
align_betas <- function(x, dat) {
  ids <- as.character(dat$Sample_ID)
  idx <- match(ids, rownames(x))
  stopifnot(!anyDuplicated(ids), !anyDuplicated(rownames(x)), !anyNA(idx))
  x <- x[idx, , drop=FALSE]
  stopifnot(identical(rownames(x), ids))
  x
}

for (d in c("former_stratified", "five_year", "ten_year", "continuous")) {
  dir.create(file.path(output_dir, d), recursive=TRUE, showWarnings=FALSE)
}
#beta2 = t(clean_betas) # methylation data

### EWAS
library(survey)
library(MASS)
library(lmtest)
library(sandwich)

library(parallel)
#cl <- makeCluster(1, type="FORK")
cl <- makeCluster(getOption("cl.cores", 60))
clusterEvalQ(cl,library(MASS))
clusterEvalQ(cl,library(sandwich))
clusterEvalQ(cl,library(lmtest))
clusterEvalQ(cl,library(survey))



################################
##pc only
#pheno=pheno%>%mutate(asthma_weights=ifelse(LHSSCREEN_12142015=="Case",w_asthma,w_nonasthma))
#pheno = pheno %>% filter(Gender == inrdsx)
new_pheno <- data.table::fread(file.path(project_dir, "samplesheets", "lhs28901_Methylation_Phenotype_2025APR29.txt"),sep=',')
np<-new_pheno%>% filter(LHID %in% pheno$LHID,COMMENT!='Replicate')
x<-colnames(np)[!colnames(np) %in% colnames(pheno)]
np <- np %>% dplyr::select(LHID,partid, x)
pheno <- left_join(pheno,np,by=c('LHID','partid'))
pheno=pheno%>%mutate(LEL19=ifelse(LEL19=="Yes",1,ifelse(LEL19=="No",0,99)))
pheno$LEL19=as.factor(pheno$LEL19)

pheno=pheno%>%mutate(LH_smoke_status=case_when(LH_smoke_status=="Never"~0,
                                               LH_smoke_status=="Former"~1,
                                               LH_smoke_status=="Current"~2,
                                               LH_smoke_status=="M"~99))
pheno$LH_smoke_status=as.factor(pheno$LH_smoke_status)

pheno=pheno%>%mutate(European=case_when(European=="European"~1,
                                        European=="Non_European"~0,
                                        European=="GWAS sample failure"~99))
pheno$European=as.factor(pheno$European)
#inrdsx<- tibble::rownames_to_column(data.frame(inrdsx),var="Sample_ID")
#pheno <- left_join(pheno,inrdsx,by="Sample_ID")
#pheno <- pheno %>% mutate(inrdsx = tolower(inrdsx))
pheno$Gender <- as.factor(pheno$Gender)
pheno$inrdsx <-as.factor(pheno$inrdsx)
pheno <- pheno %>% mutate( ANYETS = case_when(ANYETS =="No"~0,ANYETS=="Yes"~1,.default=99))
pheno <- pheno %>% mutate(LHSSCREEN_12142015 = case_when(LHSSCREEN_12142015 == "Control"~0,LHSSCREEN_12142015 == "Case"~1))
pheno <- pheno %>% mutate(Gender = case_when(Gender == 'male'~0,Gender=='female'~1))
pheno <- pheno %>% mutate(STATE = case_when(STATE == 'IA'~0,STATE=='NC'~1))
pheno$LHSSCREEN_12142015 = as.factor(pheno$LHSSCREEN_12142015)
pheno$ANYETS = as.factor(pheno$ANYETS)
pheno$STATE = as.factor(pheno$STATE)
pheno <- pheno %>% mutate(smokeXasthma = paste0(LH_smoke_status,'_',LHSSCREEN_12142015))
pheno$smokeXasthma <- as.factor(pheno$smokeXasthma)
pheno$LH_LastSmkedLE5YrAgo_v1 <-factor(pheno$LH_LastSmkedLE5YrAgo_v1, levels = c("0) LE 5 yrs ago","1) GT 5 yrs ago"))

pheno = pheno %>% mutate(smoke_statusF = case_when(LH_smoke_status == 1 & LH_LastSmkedLE5YrAgo_v1=="0) LE 5 yrs ago" ~ factor(3),
                                                   LH_smoke_status == 1 & LH_LastSmkedLE5YrAgo_v1=="1) GT 5 yrs ago" ~ factor(4),
                                                   .default = LH_smoke_status))
pheno$smoke_statusF <- as.factor(pheno$smoke_statusF) %>% droplevels(.,exclude=1)
pheno$smoke_statusF <- factor(pheno$smoke_statusF, levels = c(0,2,3,4,99))

pheno <- pheno %>% mutate(former_5yrs_split = case_when(LH_smoke_status == 0 ~ factor(0),
                                               LH_smoke_status == 2 ~ factor(1),
                                               LH_smoke_status == 1 & LH_TimeSinceSmked_v1 <= 5 ~ factor(2),
                                             LH_smoke_status == 1 & LH_TimeSinceSmked_v1 > 5 & LH_TimeSinceSmked_v1 <= 10 ~ factor(3),
                                             LH_smoke_status == 1 & LH_TimeSinceSmked_v1 > 10 & LH_TimeSinceSmked_v1 <= 15 ~ factor(4),
                                             LH_smoke_status == 1 & LH_TimeSinceSmked_v1 > 15 ~ factor(5),
                                             LH_smoke_status == 99 ~ factor(99)))
pheno$former_5yrs_split <- factor(pheno$former_5yrs_split, levels = c(0,1,2,3,4,5,99))
pheno <- pheno %>% mutate(former_10yrs_split = case_when(LH_smoke_status == 0 ~ factor(0),
                                                       LH_smoke_status == 2 ~ factor(1),
                                                       LH_smoke_status == 1 & LH_TimeSinceSmked_v1 <= 10 ~ factor(2),
                                                       LH_smoke_status == 1 & LH_TimeSinceSmked_v1 > 10 & LH_TimeSinceSmked_v1 <= 20 ~ factor(3),
                                                       LH_smoke_status == 1 & LH_TimeSinceSmked_v1 > 20 & LH_TimeSinceSmked_v1 <= 30 ~ factor(4),
                                                       LH_smoke_status == 1 & LH_TimeSinceSmked_v1 > 30 ~ factor(5),
                                                       LH_smoke_status == 99 ~ factor(99)))
pheno$former_10yrs_split <- factor(pheno$former_10yrs_split, levels = c(0,1,2,3,4,5,99))
##need to keep never smokers
betap <- align_betas(t(betas_miss_masked), pheno)
pheno_pc <- pheno %>% filter(European == 1,!is.na(PC1))
beta_pc <- align_betas(beta2, pheno_pc)
betap_pc <- align_betas(betap, pheno_pc)


pheno_pc_case <- pheno_pc %>% filter(LHSSCREEN_12142015 == 1)
beta_pc_case <- align_betas(beta_pc, pheno_pc_case)
betap_pc_case <- align_betas(betap_pc, pheno_pc_case)
pheno_pc_control <- pheno_pc %>% filter(LHSSCREEN_12142015 == 0)
beta_pc_control <- align_betas(beta_pc, pheno_pc_control)
betap_pc_control <- align_betas(betap_pc, pheno_pc_control)
pheno_former <- pheno %>% filter(LH_smoke_status==1)
beta_former <- align_betas(beta2, pheno_former)
pheno_formerpc <- pheno %>% filter(LH_smoke_status==1,European == 1,!is.na(PC1))
beta_formerpc <- align_betas(beta2, pheno_formerpc)
betap_former <- align_betas(betap, pheno_former)
betap_formerpc <- align_betas(betap, pheno_formerpc)
#######################################################################################

## Genome-wide weighted EWAS with the requested cessation groups
library(data.table)
cessation_dir <- file.path(output_dir, "former_stratified", "weighted_cessation_ewas_5yr_inclusive")
for (d in c("svyglm", "svyglm_anno", "significant_models")) {
  dir.create(file.path(cessation_dir, d), recursive=TRUE, showWarnings=FALSE)
}
manifest <- fread(file.path(project_dir, "references", "MSA.hg38.manifest.gencode.v41.tsv.gz"))
bonf <- 0.05/230275
runx1_results <- list()

cessation_groups <- function(dat, specification) {
  status <- as.character(dat$LH_smoke_status)
  years <- as.numeric(as.character(dat$LH_TimeSinceSmked_v1))
  former <- status %in% "1" & !is.na(years) & years >= 0
  group <- dplyr::case_when(status == "0" ~ "Never", status == "2" ~ "Current",
                            status == "99" ~ "Unknown")
  group[former & years <= 5] <- "Former_le5"

  if (specification == "le5_gt5") {
    group[former & years > 5] <- "Former_gt5"
    levels <- c("Never", "Current", "Former_le5", "Former_gt5", "Unknown")
  } else {
    stopifnot(specification == "le5_gt5to15_gt15")
    group[former & years > 5 & years <= 15] <- "Former_gt5_to15"
    group[former & years > 15] <- "Former_gt15"
    levels <- c("Never", "Current", "Former_le5", "Former_gt5_to15", "Former_gt15", "Unknown")
  }
  factor(group, levels=levels)
}

fit_cessation <- function(meth, dat1, mdl.formula, groups) {
  dat1$y <- as.numeric(meth)
  dat1 <- dat1[complete.cases(dat1[, unique(c(all.vars(mdl.formula), "asthma_weights")), drop=FALSE]), , drop=FALSE]
  counts <- table(factor(dat1$cessation_group, levels=groups))
  terms <- paste0("cessation_group", groups[-1])
  stats <- matrix(NA_real_, length(terms), 3L)
  if (counts["Never"] > 0 && sum(counts > 0) > 1) {
    dat <- svydesign(id=~Sample_ID, weights=~asthma_weights, data=dat1)
    mdl <- svyglm(mdl.formula, design=dat)
    mf <- model.frame(mdl)
    counts <- table(factor(mf$cessation_group, levels=groups))
    ct <- lmtest::coeftest(mdl, vcov=vcov(mdl), df=Inf)
    idx <- match(terms, rownames(ct))
    stats <- unname(ct[idx, c("Estimate", "Std. Error", "Pr(>|z|)"), drop=FALSE])
  }
  c(as.vector(t(stats)), as.integer(counts))
}

for (pop in c("EUR", "TA")) {
  dat1 <- if (pop == "EUR") pheno_pc else pheno
  meth <- if (pop == "EUR") betap_pc else betap
  stopifnot(identical(rownames(meth), as.character(dat1$Sample_ID)))
  # Use the same population-specific weights and covariates as primary EWAS.
  p_asthma_nested <- mean(dat1$LHSSCREEN_12142015 == 1)
  dat1$asthma_weights <- ifelse(dat1$LHSSCREEN_12142015 == 1,
                               0.06852481/p_asthma_nested,
                               (1-0.06852481)/(1-p_asthma_nested))
  covars <- c("ANYETS", "Gender", "LH_BMI", "AgeAtHomeVisit", "STATE",
              "B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino", paste0("PC", 1:10))
  if (pop == "TA") covars <- c(covars, "European")
  mdl.formula <- reformulate(c("cessation_group", covars), response="y")

  for (specification in c("le5_gt5", "le5_gt5to15_gt15")) {
    dat1$cessation_group <- cessation_groups(dat1, specification)
    groups <- levels(dat1$cessation_group)
    eligible <- complete.cases(dat1[, c("cessation_group", covars, "asthma_weights"), drop=FALSE])
    message(pop, " ", specification, " group counts before probe-specific missingness:")
    print(table(dat1$cessation_group[eligible]))
    results <- t(parApply(cl, meth, 2, fit_cessation, dat1, mdl.formula, groups))
    fitted <- as.data.table(results[, 3L*(length(groups)-1L) + seq_along(groups), drop=FALSE])
    setnames(fitted, paste0("N.", groups))

    for (i in seq_along(groups[-1])) {
      contrast <- groups[i+1L]
      j <- 3L*(i-1L)
      out <- data.table(Probe_ID=colnames(meth), Beta=results[, j+1L],
                        SE=results[, j+2L], P=results[, j+3L],
                        N=rowSums(fitted), N.exp=fitted[[paste0("N.", contrast)]],
                        N.unexp=fitted[["N.Never"]])
      out <- cbind(out, fitted)
      out[, `:=`(CI_lower=Beta-qnorm(0.975)*SE, CI_upper=Beta+qnorm(0.975)*SE)]
      fname <- paste(pop, specification, paste0(contrast, "_vs_never"), sep="_")
      runx1_results[[fname]] <- out[Probe_ID == "cg25815220_TC21"] %>%
        dplyr::mutate(Population=pop, Specification=specification, Contrast=paste0(contrast, "_vs_never"),
                      Significant_Bonferroni=P <= bonf)
      fwrite(out, file.path(cessation_dir, "svyglm", paste0(fname, ".csv")))
      anno <- dplyr::left_join(out, manifest, by=c("Probe_ID"="probeID"))
      fwrite(anno, file.path(cessation_dir, "svyglm_anno", paste0(fname, ".tsv")), sep="\t", na="")
      fwrite(anno[P <= bonf][order(P)],
             file.path(cessation_dir, "significant_models", paste0(fname, ".tsv")), sep="\t", na="")
    }
  }
}
fwrite(rbindlist(runx1_results, fill=TRUE),
       file.path(cessation_dir, "cg25815220_TC21_contrasts.tsv"), sep="\t", na="")
stopCluster(cl)
