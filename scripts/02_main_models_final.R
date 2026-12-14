### Example script - run an epigenome-wide association analysis with weights
### Oct 2024
### Mikyeong Lee (NIEHS)


### methylation & phenotype data
library(dplyr)
library(data.table)

## Run from the repository root.
project_dir <- "."
output_dir <- file.path(project_dir, "output")

for (d in c("svyglm", "svyglm_anno", "significant_models")) {
  dir.create(file.path(output_dir, d), recursive=TRUE, showWarnings=FALSE)
}

load("751_clean_pc.rdata")
betap <- t(betas_miss_masked)

align_betas <- function(x, dat) {
  ids <- as.character(dat$Sample_ID)
  idx <- match(ids, rownames(x))
  stopifnot(!anyDuplicated(ids), !anyDuplicated(rownames(x)), !anyNA(idx))
  x <- x[idx, , drop=FALSE]
  stopifnot(identical(rownames(x), ids))
  x
}

beta2 <- align_betas(beta2, pheno)
betap <- align_betas(betap, pheno)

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
clusterEvalQ(cl,library(estimatr))
clusterEvalQ(cl,library(dplyr))
clusterEvalQ(cl,library(robustbase))


################################
##pc only
#pheno=pheno%>%mutate(asthma_weights=ifelse(LHSSCREEN_12142015=="Case",w_asthma,w_nonasthma))
#pheno = pheno %>% filter(Gender == inrdsx)
pheno=pheno%>%mutate(LEL19=ifelse(LEL19=="Yes",1,ifelse(LEL19=="No",0,99)))
pheno$LEL19=as.factor(pheno$LEL19)

pheno=pheno%>%mutate(LH_smoke_status=case_when(LH_smoke_status=="Never"~0,
                                               LH_smoke_status=="Former"~1,
                                               LH_smoke_status=="Current"~2,
                                               LH_smoke_status=="M"~99, .default=99))
pheno$LH_smoke_status <- factor(pheno$LH_smoke_status, levels=c(0,1,2,99))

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


pheno_pc <- pheno %>% filter(European == 1,!is.na(PC1))
beta_pc <- align_betas(beta2, pheno_pc)
betap_pc <- align_betas(betap, pheno_pc)


pheno_pc_case <- pheno_pc %>% filter(LHSSCREEN_12142015 == 1)
beta_pc_case <- align_betas(beta_pc, pheno_pc_case)
betap_pc_case <- align_betas(betap_pc, pheno_pc_case)
pheno_pc_control <- pheno_pc %>% filter(LHSSCREEN_12142015 == 0)
beta_pc_control <- align_betas(beta_pc, pheno_pc_control)
betap_pc_control <- align_betas(betap_pc, pheno_pc_control)

pp <- pheno_pc %>% filter(LH_smoke_status != 'M')
bb <- align_betas(beta_pc, pp)
##########
##Model 1 unweighted euro
f.RLM.Adj.Robust.unwgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + LHSSCREEN_12142015 + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = summary(mdl)
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_current
  n.unexp <- n_never
  term <- "LH_smoke_status2"
  coef_table <- cf$coefficients
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|t|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta_pc, 2, f.RLM.Adj.Robust.unwgt, pheno_pc)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

results <- parApply(cl, betap_pc, 2, f.RLM.Adj.Robust.unwgt, pheno_pc)
results <- as.data.frame(t(results))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))




##Model 10
f.RLM.Adj.Robust.unwgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + European + LHSSCREEN_12142015 + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = coeftest(mdl, vcov=vcov(mdl))
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_current
  n.unexp <- n_never
  term <- "LH_smoke_status2"
  coef_table <- cf
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|z|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta2, 2, f.RLM.Adj.Robust.unwgt, pheno)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap, 2, f.RLM.Adj.Robust.unwgt, pheno)
results <- as.data.frame(t(results))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))

##########
##
##########################################################################################################################
##weighted
################
##smokers
p_asthma_overall = 0.06852481 # n_asthma_overall/(n_asthma_overall+n_nonasthma_overall) 

n_asthma = sum(pheno_pc$LHSSCREEN_12142015 == 1)
n_nonasthma = sum(pheno_pc$LHSSCREEN_12142015 == 0)
p_asthma_nested = n_asthma/(n_asthma+n_nonasthma) # n_asthma_nested/(n_asthma_nested+n_nonasthma_nested)   
p_nonasthma_overall = 1- p_asthma_overall # n_nonasthma_overall/(n_asthma_overall+n_nonasthma_overall) 
p_nonasthma_nested = 1- p_asthma_nested # n_nonasthma_nested/(n_asthma_nested+n_nonasthma_nested) 
w_asthma <- 1/(p_asthma_nested/p_asthma_overall) 
w_nonasthma <- 1/(p_nonasthma_nested/p_nonasthma_overall) 
pheno_pc$asthma_weights [pheno_pc$LHSSCREEN_12142015 == 0] <- w_nonasthma 
pheno_pc$asthma_weights [pheno_pc$LHSSCREEN_12142015 == 1] <- w_asthma 
pp$asthma_weights [pp$LHSSCREEN_12142015 == 0] <- w_nonasthma 
pp$asthma_weights [pp$LHSSCREEN_12142015 == 1] <- w_asthma 
###########
## Model 3
f.RLM.Adj.Robust.wgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, weights = ~asthma_weights, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS  + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = coeftest(mdl, vcov=vcov(mdl))
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_current
  n.unexp <- n_never
  term <- "LH_smoke_status2"
  coef_table <- cf
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|z|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta_pc, 2, f.RLM.Adj.Robust.wgt, pheno_pc)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "weighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap_pc, 2, f.RLM.Adj.Robust.wgt, pheno_pc)
results <- as.data.frame(t(results))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_weighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

##############################
##Model 12
n_asthma = sum(pheno$LHSSCREEN_12142015 == 1)
n_nonasthma = sum(pheno$LHSSCREEN_12142015 == 0)
p_asthma_nested = n_asthma/(n_asthma+n_nonasthma) # n_asthma_nested/(n_asthma_nested+n_nonasthma_nested)   
p_nonasthma_overall = 1- p_asthma_overall # n_nonasthma_overall/(n_asthma_overall+n_nonasthma_overall) 
p_nonasthma_nested = 1- p_asthma_nested # n_nonasthma_nested/(n_asthma_nested+n_nonasthma_nested) 
w_asthma <- 1/(p_asthma_nested/p_asthma_overall) 
w_nonasthma <- 1/(p_nonasthma_nested/p_nonasthma_overall) 
pheno$asthma_weights [pheno$LHSSCREEN_12142015 == 0] <- w_nonasthma 
pheno$asthma_weights [pheno$LHSSCREEN_12142015 == 1] <- w_asthma 
f.RLM.Adj.Robust.wgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, weights = ~asthma_weights, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + European + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = coeftest(mdl, vcov=vcov(mdl))
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_current
  n.unexp <- n_never
  term <- "LH_smoke_status2"
  coef_table <- cf
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|z|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta2, 2, f.RLM.Adj.Robust.wgt, pheno)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "weighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap, 2, f.RLM.Adj.Robust.wgt, pheno)
results <- as.data.frame(t(results))

write.csv(results, file.path(output_dir, "svyglm", "unimputed_weighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))



##########################################################################################################################################
## former-smokers
##########
##########################################################################################################################################

##Model 1 unweighted euro
f.RLM.Adj.Robust.unwgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + LHSSCREEN_12142015 + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = summary(mdl)
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_former
  n.unexp <- n_never
  term <- "LH_smoke_status1"
  coef_table <- cf$coefficients
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|t|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta_pc, 2, f.RLM.Adj.Robust.unwgt, pheno_pc)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

results <- parApply(cl, betap_pc, 2, f.RLM.Adj.Robust.unwgt, pheno_pc)
results <- as.data.frame(t(results))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

##Model 10
f.RLM.Adj.Robust.unwgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + European + LHSSCREEN_12142015 + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = coeftest(mdl, vcov=vcov(mdl))
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_former
  n.unexp <- n_never
  term <- "LH_smoke_status1"
  coef_table <- cf
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|z|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta2, 2, f.RLM.Adj.Robust.unwgt, pheno)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap, 2, f.RLM.Adj.Robust.unwgt, pheno)
results <- as.data.frame(t(results))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))




##weighted
################
##formersmokers
p_asthma_overall = 0.06852481 # n_asthma_overall/(n_asthma_overall+n_nonasthma_overall) 

n_asthma = sum(pheno_pc$LHSSCREEN_12142015 == 1)
n_nonasthma = sum(pheno_pc$LHSSCREEN_12142015 == 0)
p_asthma_nested = n_asthma/(n_asthma+n_nonasthma) # n_asthma_nested/(n_asthma_nested+n_nonasthma_nested)   
p_nonasthma_overall = 1- p_asthma_overall # n_nonasthma_overall/(n_asthma_overall+n_nonasthma_overall) 
p_nonasthma_nested = 1- p_asthma_nested # n_nonasthma_nested/(n_asthma_nested+n_nonasthma_nested) 
w_asthma <- 1/(p_asthma_nested/p_asthma_overall) 
w_nonasthma <- 1/(p_nonasthma_nested/p_nonasthma_overall) 
pheno_pc$asthma_weights [pheno_pc$LHSSCREEN_12142015 == 0] <- w_nonasthma 
pheno_pc$asthma_weights [pheno_pc$LHSSCREEN_12142015 == 1] <- w_asthma 


###########
## Model 3
f.RLM.Adj.Robust.wgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, weights = ~asthma_weights, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS  + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = coeftest(mdl, vcov=vcov(mdl))
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_former
  n.unexp <- n_never
  term <- "LH_smoke_status1"
  coef_table <- cf
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|z|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta_pc, 2, f.RLM.Adj.Robust.wgt, pheno_pc)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "weighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap_pc, 2, f.RLM.Adj.Robust.wgt, pheno_pc)
results <- as.data.frame(t(results))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_weighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

##############################
##Model 12
n_asthma = sum(pheno$LHSSCREEN_12142015 == 1)
n_nonasthma = sum(pheno$LHSSCREEN_12142015 == 0)
p_asthma_nested = n_asthma/(n_asthma+n_nonasthma) # n_asthma_nested/(n_asthma_nested+n_nonasthma_nested)   
p_nonasthma_overall = 1- p_asthma_overall # n_nonasthma_overall/(n_asthma_overall+n_nonasthma_overall) 
p_nonasthma_nested = 1- p_asthma_nested # n_nonasthma_nested/(n_asthma_nested+n_nonasthma_nested) 
w_asthma <- 1/(p_asthma_nested/p_asthma_overall) 
w_nonasthma <- 1/(p_nonasthma_nested/p_nonasthma_overall) 
pheno$asthma_weights [pheno$LHSSCREEN_12142015 == 0] <- w_nonasthma 
pheno$asthma_weights [pheno$LHSSCREEN_12142015 == 1] <- w_asthma 
f.RLM.Adj.Robust.wgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, weights = ~asthma_weights, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + European + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf = coeftest(mdl, vcov=vcov(mdl))
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_former
  n.unexp <- n_never
  term <- "LH_smoke_status1"
  coef_table <- cf
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|z|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta2, 2, f.RLM.Adj.Robust.wgt, pheno)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "weighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap, 2, f.RLM.Adj.Robust.wgt, pheno)
results <- as.data.frame(t(results))

write.csv(results, file.path(output_dir, "svyglm", "unimputed_weighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"))



########################################################################################
#######################################################################################
## CASE CONTROL SENSITIVITY Models 4, 5, 13, 14

#########
##Model 4 controls euro
f.RLM.Adj.Robust.unwgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf <- summary(mdl)
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_current
  n.unexp <- n_never
  term <- "LH_smoke_status2"
  coef_table <- cf$coefficients
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|t|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}

results <- parApply(cl, beta_pc_control, 2, f.RLM.Adj.Robust.unwgt, pheno_pc_control)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_smokers_controls_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

results <- parApply(cl, betap_pc_control, 2, f.RLM.Adj.Robust.unwgt, pheno_pc_control)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_smokers_controls_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

##########
##Model 5 cases euro

results <- parApply(cl, beta_pc_case, 2, f.RLM.Adj.Robust.unwgt, pheno_pc_case)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_smokers_cases_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

results <- parApply(cl, betap_pc_case, 2, f.RLM.Adj.Robust.unwgt, pheno_pc_case)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_smokers_cases_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))

#########
##Model 13 controls trans
f.RLM.Adj.Robust.unwgt <- function(meth, dat1) {
  dat <- svydesign(id = ~Sample_ID, data = data.frame(y = meth, dat1))
  mdl.formula <- formula(paste("y ~ LH_smoke_status + ANYETS + European  + Gender + LH_BMI + AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino +
                               PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10")) 
  mdl <- svyglm(formula = mdl.formula, design = dat)
  cf <- summary(mdl)
  smoke <- as.character(model.frame(mdl)$LH_smoke_status)
  N <- length(smoke)
  n_never <- sum(smoke == "0")
  n_former <- sum(smoke == "1")
  n_current <- sum(smoke == "2")
  n_unknown <- sum(smoke == "99")
  n.exp <- n_current
  n.unexp <- n_never
  term <- "LH_smoke_status2"
  coef_table <- cf$coefficients
  if (!term %in% rownames(coef_table)) {
    coef_table <- rbind(coef_table, setNames(rep(NA_real_, ncol(coef_table)), colnames(coef_table)))
    rownames(coef_table)[nrow(coef_table)] <- term
  }
  coef = coef_table[term,"Estimate"]
  se = coef_table[term,"Std. Error"]
  p.value = coef_table[term,"Pr(>|t|)"]
  out = c(coef, se, p.value, N, n.exp, n.unexp, n_never, n_former, n_current, n_unknown)
  names(out) = c("Beta","SE", "P", "N", "N.exp", "N.unexp", "N.never", "N.former", "N.current", "N.unknown"); return(out)
}
pheno_control <- pheno %>% filter(LHSSCREEN_12142015 == 0)
beta_control <- align_betas(beta2, pheno_control)
betap_control <- align_betas(betap, pheno_control)
results <- parApply(cl, beta_control, 2, f.RLM.Adj.Robust.unwgt, pheno_control)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_smokers_controls_EWAS_Results_transanc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap_control, 2, f.RLM.Adj.Robust.unwgt, pheno_control)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_smokers_controls_EWAS_Results_transanc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))
##########
##Model 14 cases transanc
pheno_case <- pheno %>% filter(LHSSCREEN_12142015== 1)
beta_case <- align_betas(beta2, pheno_case)
betap_case <- align_betas(betap, pheno_case)
results <- parApply(cl, beta_case, 2, f.RLM.Adj.Robust.unwgt, pheno_case)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unweighted_smokers_cases_EWAS_Results_transanc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))
results <- parApply(cl, betap_case, 2, f.RLM.Adj.Robust.unwgt, pheno_case)
results <- as.data.frame(t(results))
Nbeta <- sum(!is.na(results$P))
write.csv(results, file.path(output_dir, "svyglm", "unimputed_unweighted_smokers_cases_EWAS_Results_transanc_only_smoke_gender_BMI_age_state_cells_pcs.csv"))
#########






stopCluster(cl)

## Annotate and filter the results from this analysis directory.
bonf <- 0.05/230275
manifest <- fread(file.path(project_dir, "references", "MSA.hg38.manifest.gencode.v41.tsv.gz"))
fin <- list.files(file.path(output_dir, "svyglm"), pattern="\\.csv$", full.names=TRUE)

for (f in fin) {
  uws <- fread(f)
  uws <- dplyr::arrange(uws, P)
  anno <- dplyr::left_join(uws, manifest, by=c("V1"="probeID"))
  fname <- paste0(tools::file_path_sans_ext(basename(f)), ".tsv")
  fwrite(anno, file.path(output_dir, "svyglm_anno", fname), sep="\t", na="")
  sig <- anno %>% dplyr::filter(P <= bonf) %>% dplyr::rename(Probe_ID=V1)
  fwrite(sig, file.path(output_dir, "significant_models", fname), sep="\t", na="")
}
