## Run from a single Biowulf allocation; both ancestry groups are included.
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           BLIS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
library(dplyr)
library(data.table)
project_dir <- Sys.getenv("GI_PROJECT_DIR", unset=".")
output_root <- file.path(project_dir, "output")
anno_dir <- file.path(output_root, "svyglm_anno")
setDTthreads(1L)
inflation_dir <- file.path(output_root, "genomic_inflation")
for (d in c(inflation_dir, file.path(inflation_dir, c("full", "significant")))) {
  dir.create(d, recursive=TRUE, showWarnings=FALSE)
}
bonf = 0.05/230275
wes <- fread(file.path(anno_dir, "unimputed_weighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.tsv")) %>%
              mutate(Z = Beta/SE,
                     chisq = Z^2)
wef <- fread(file.path(anno_dir, "unimputed_weighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.tsv")) %>%
               mutate(Z = Beta/SE,
                     chisq = Z^2)

wts <- fread(file.path(anno_dir, "unimputed_weighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv")) %>%
              mutate(Z = Beta/SE,
                     chisq = Z^2)
wtf <- fread(file.path(anno_dir, "unimputed_weighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv")) %>%
              mutate(Z = Beta/SE,
                     chisq = Z^2)
lambda_gc <- function(beta, se) {
  z <- beta / se
  z <- z[is.finite(z)]
  
  median(z^2) / qchisq(0.5, df = 1)
}
lambda_gc_p <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  chisq <- qchisq(p, df = 1, lower.tail = FALSE)
  
  median(chisq) / qchisq(0.5, df = 1)
}
lambda_gc_z <- function(z) {
  z <- z[is.finite(z)]
  median(z^2) / qchisq(0.5, df = 1)
}

## Raw lambda for the four observed models
lambda_table <- data.frame(
  Model=c("Smokers, Euro", "Former smokers, Euro", "Smokers, Transancestry", "Former smokers, Transancestry"),
  Lambda_GC=c(lambda_gc(wes$Beta, wes$SE), lambda_gc(wef$Beta, wef$SE),
              lambda_gc(wts$Beta, wts$SE), lambda_gc(wtf$Beta, wtf$SE))
)
fwrite(lambda_table, file.path(inflation_dir, "lambda_GC_summary.tsv"), sep="\t")
print(lambda_table)

## Run weighted current-versus-never permutations for EUR and TA
library(survey)
library(parallel)

n_perm <- as.integer(Sys.getenv("GI_N_PERM", unset="100"))
allocated <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset="1"))
requested <- as.integer(Sys.getenv("GI_CPUS", unset=as.character(allocated)))
stopifnot(is.finite(n_perm), n_perm >= 1L, is.finite(allocated), allocated >= 1L,
          is.finite(requested), requested >= 1L)
n_workers <- min(allocated, requested, 2L*n_perm)
message("Using ", n_workers, " worker(s) for ", n_perm, " permutations per population")

input_file <- file.path(project_dir, "751_clean_pc.rdata")
locked <- new.env()
load(input_file, envir=locked)
pheno <- locked$pheno
betap <- t(locked$betas_miss_masked)
rm(locked)
invisible(gc())

## Match the coding in 02_main_models_final.R.
pheno <- pheno %>% mutate(
  LH_smoke_status=factor(case_when(LH_smoke_status == "Never" ~ 0,
                                    LH_smoke_status == "Former" ~ 1,
                                    LH_smoke_status == "Current" ~ 2,
                                    TRUE ~ 99), levels=c(0,1,2,99)),
  ANYETS=factor(case_when(ANYETS == "No" ~ 0, ANYETS == "Yes" ~ 1, TRUE ~ 99)),
  European=factor(case_when(European == "European" ~ 1, European == "Non_European" ~ 0,
                             European == "GWAS sample failure" ~ 99)),
  LHSSCREEN_12142015=factor(case_when(LHSSCREEN_12142015 == "Control" ~ 0,
                                      LHSSCREEN_12142015 == "Case" ~ 1)),
  Gender=case_when(Gender == "male" ~ 0, Gender == "female" ~ 1),
  STATE=factor(case_when(STATE == "IA" ~ 0, STATE == "NC" ~ 1))
)
stopifnot(!anyDuplicated(pheno$Sample_ID), !anyDuplicated(rownames(betap)))
ta_rows <- match(as.character(pheno$Sample_ID), rownames(betap))
eur_rows <- which(pheno$European == 1 & !is.na(pheno$PC1))
stopifnot(!anyNA(ta_rows), identical(rownames(betap)[ta_rows], as.character(pheno$Sample_ID)))

prepare_design <- function(dat) {
  p_asthma_overall <- 0.06852481
  p_asthma_nested <- mean(dat$LHSSCREEN_12142015 == 1)
  stopifnot(is.finite(p_asthma_nested), p_asthma_nested > 0, p_asthma_nested < 1)
  dat$asthma_weights <- ifelse(dat$LHSSCREEN_12142015 == 1,
                               p_asthma_overall/p_asthma_nested,
                               (1-p_asthma_overall)/(1-p_asthma_nested))
  dat$y <- NA_real_
  svydesign(id=~Sample_ID, weights=~asthma_weights, data=dat)
}

designs <- list(euro=prepare_design(pheno[eur_rows, ]), trans=prepare_design(pheno))
beta_rows <- list(euro=ta_rows[eur_rows], trans=ta_rows)
covars <- c("LH_smoke_status", "ANYETS", "Gender", "LH_BMI", "AgeAtHomeVisit", "STATE",
            "B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino", paste0("PC", 1:10))
formulas <- list(euro=reformulate(covars, response="y"),
                 trans=reformulate(append(covars, "European", after=2), response="y"))

fit_current <- function(meth, dat, mdl.formula) {
  dat$variables$y <- meth
  mdl <- svyglm(mdl.formula, design=dat)
  smoking <- model.frame(mdl)$LH_smoke_status
  term <- "LH_smoke_status2"
  beta <- unname(coef(mdl)[term])
  se <- if (term %in% rownames(vcov(mdl))) sqrt(vcov(mdl)[term, term]) else NA_real_
  c(Beta=beta, SE=se, P=2*pnorm(abs(beta/se), lower.tail=FALSE),
    N=length(smoking), N.exp=sum(smoking == "2"), N.unexp=sum(smoking == "0"))
}

## Confirm that the unpermuted fit reproduces the saved primary EWAS.
probe_ids <- colnames(betap)
for (pop in names(designs)) {
  observed <- if (pop == "euro") wes else wts
  id_col <- if ("Probe_ID" %in% names(observed)) "Probe_ID" else "V1"
  stopifnot(nrow(observed) == length(probe_ids), !anyDuplicated(observed[[id_col]]),
            setequal(observed[[id_col]], probe_ids))
  ok <- which(is.finite(observed$Beta) & is.finite(observed$SE))
  check <- unique(c(head(ok, 3L), tail(ok, 3L), ok[which.min(observed$P[ok])]))
  stopifnot(length(check) > 0L)
  for (i in check) {
    probe <- match(observed[[id_col]][i], probe_ids)
    fit <- fit_current(betap[beta_rows[[pop]], probe], designs[[pop]], formulas[[pop]])
    ref <- unlist(observed[i, c("Beta", "SE")], use.names=FALSE)
    if (!isTRUE(all.equal(unname(fit[c("Beta","SE")]), ref, tolerance=1e-8))) {
      stop(pop, " observed-model check failed at ", probe_ids[probe],
           ". Check that 751_clean_pc.rdata and svyglm_anno come from the same revision.")
    }
  }
}

perm_dir <- file.path(output_root, "perm")
for (pop in names(designs)) dir.create(file.path(perm_dir, pop), recursive=TRUE, showWarnings=FALSE)

## One checkpoint per completed permutation. Reuse only with the same inputs and code.
file_version <- function(path) {
  info <- file.info(path)
  c(size=info$size, mtime=as.numeric(info$mtime))
}
script_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
run_key <- list(input=file_version(input_file),
                observed_euro=list(Beta=wes$Beta, SE=wes$SE),
                observed_trans=list(Beta=wts$Beta, SE=wts$SE),
                script=if (length(script_arg)) unname(tools::md5sum(sub("^--file=", "", script_arg[1]))) else NA_character_)
key_file <- file.path(perm_dir, "permutation_run_key.rds")
if (file.exists(key_file)) {
  if (!identical(readRDS(key_file), run_key)) {
    stop("Existing permutation checkpoints use different inputs or code. Move the old perm directory aside before rerunning.")
  }
} else {
  saveRDS(run_key, key_file)
}

run_permutation <- function(task) {
  pop <- task$population
  b <- task$permutation
  dir <- file.path(perm_dir, pop)
  dest <- file.path(dir, sprintf("weighted_%s_smokers_perm_%03d.tsv", pop, b))
  checkpoint <- paste0(dest, ".lambda.rds")
  if (file.exists(dest) && file.exists(checkpoint)) return(readRDS(checkpoint))

  set.seed(if (pop == "euro") 1000L+b else 2000L+b)
  dat <- designs[[pop]]
  smoke <- dat$variables$LH_smoke_status
  valid <- which(smoke != "99")
  for (ii in split(valid, dat$variables$LHSSCREEN_12142015[valid])) {
    smoke[ii] <- smoke[ii[sample.int(length(ii))]]
  }
  changed <- sum(smoke != dat$variables$LH_smoke_status)
  dat$variables$LH_smoke_status <- smoke

  rows <- beta_rows[[pop]]
  mdl.formula <- formulas[[pop]]
  res <- as.data.table(t(vapply(seq_along(probe_ids), function(i) {
    fit_current(betap[rows, i], dat, mdl.formula)
  }, c(Beta=0, SE=0, P=0, N=0, N.exp=0, N.unexp=0))))
  res[, Probe_ID := probe_ids]
  row <- data.table(population=pop, permutation=b, n_labels_changed=changed,
                    lambda=lambda_gc(res$Beta, res$SE))
  stopifnot(is.finite(row$lambda))
  tmp <- tempfile(tmpdir=dir)
  fwrite(res, tmp, sep="\t")
  stopifnot(file.rename(tmp, dest))
  tmp <- tempfile(tmpdir=dir)
  saveRDS(row, tmp)
  stopifnot(file.rename(tmp, checkpoint))
  message(pop, " permutation ", b, "/", n_perm, ": lambda = ", round(row$lambda, 4))
  row
}

## Fork workers share the read-only matrix. Schedule both populations across the allocation.
tasks <- expand.grid(population=names(designs), permutation=seq_len(n_perm), stringsAsFactors=FALSE)
results <- mclapply(seq_len(nrow(tasks)), function(i) run_permutation(tasks[i, ]),
                    mc.cores=n_workers, mc.preschedule=FALSE, mc.set.seed=FALSE)
good <- vapply(results, function(x) inherits(x, "data.frame"), logical(1))
if (!all(good)) {
  for (i in which(!good)) message(tasks$population[i], " ", tasks$permutation[i], ": ", results[[i]])
  stop("One or more permutations failed. Rerun this script to resume from completed checkpoints.")
}
lambda_all <- rbindlist(results)
setorder(lambda_all, population, permutation)
for (pop in names(designs)) {
  fwrite(lambda_all[population == pop], file.path(perm_dir, pop, "permutation_lambdas.tsv"), sep="\t")
}
fwrite(lambda_all, file.path(perm_dir, "all_permutation_lambdas.tsv"), sep="\t")

observed_lambdas <- data.table(population=c("euro", "trans"),
                              observed_lambda=lambda_table$Lambda_GC[c(1L,3L)])
lambda_summary <- merge(lambda_all, observed_lambdas, by="population")[, .(
  n_permutations=.N,
  observed_lambda=first(observed_lambda),
  permutation_min=min(lambda),
  permutation_median=median(lambda),
  permutation_mean=mean(lambda),
  permutation_q025=quantile(lambda, 0.025),
  permutation_q975=quantile(lambda, 0.975),
  permutation_max=max(lambda),
  n_at_or_above_observed=sum(lambda >= first(observed_lambda)),
  empirical_P=(1+sum(lambda >= first(observed_lambda)))/(.N+1)
), by=population]
fwrite(lambda_summary, file.path(perm_dir, "permutation_summary.tsv"), sep="\t")
print(lambda_summary)

## Optional BACON diagnostics
if (Sys.getenv("GI_RUN_BACON", unset="1") == "1") {
  library(bacon)
  wtsu <- fread(file.path(anno_dir, "unimputed_unweighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv")) %>%
    mutate(Z = Beta/SE, chisq = Z^2)
  wtsu_bc <-bacon(teststatistics = wtsu$Z,effectsizes = wtsu$Beta, standarderrors = wtsu$SE)
  inflation(wtsu_bc)

  wes_bc <- bacon(teststatistics = wes$Z,effectsizes = wes$Beta, standarderrors = wes$SE)
  inflation(wes_bc)
  #sigma.0
  #1.173726
  wes$Beta_bacon <- es(wes_bc, corrected = TRUE)
  wes$SE_bacon   <- se(wes_bc, corrected = TRUE)
  wes$P_bacon    <- pval(wes_bc, corrected = TRUE)
  c(
    uncorrected = lambda_gc_z(tstat(wes_bc, corrected = FALSE)),
    bacon_corrected = lambda_gc_z(tstat(wes_bc, corrected = TRUE))
  )
  wes_sig <- wes %>%
    filter(P_bacon <= bonf)
  lambda_gc(wes$Beta,wes$SE)
  estimates(wes_bc)
  pdf(file = file.path(inflation_dir, "weighted_euro_smoker_GI.pdf"),height = 18,width = 20)

  print(traces(wes_bc,burnin = F))
  print(posteriors(wes_bc))
  print(plot(wes_bc,type='hist'))
  print(plot(wes_bc,type='qq'))
  dev.off()


  wef_bc <- bacon(teststatistics = wef$Z,effectsizes = wef$Beta, standarderrors = wef$SE)
  inflation(wef_bc)

  #sigma.0
  #1.066241
  wef$Beta_bacon <- es(wef_bc, corrected = TRUE)
  wef$SE_bacon   <- se(wef_bc, corrected = TRUE)
  wef$P_bacon    <- pval(wef_bc, corrected = TRUE)
  c(
    uncorrected = lambda_gc_z(tstat(wef_bc, corrected = FALSE)),
    bacon_corrected = lambda_gc_z(tstat(wef_bc, corrected = TRUE))
  )
  wef_sig <- wef %>%
    filter(P_bacon <= bonf)
  lambda_gc(wef$Beta,wef$SE)
  pdf(file = file.path(inflation_dir, "weighted_euro_formersmoker_GI.pdf"),height = 18,width = 20)
  estimates(wef_bc)
  print(traces(wef_bc,burnin = F))
  print(posteriors(wef_bc))
  print(plot(wef_bc,type='hist'))
  print(plot(wef_bc,type='qq'))
  dev.off()

  wts_bc <- bacon(teststatistics = wts$Z,effectsizes = wts$Beta, standarderrors = wts$SE)
  inflation(wts_bc)
  # sigma.0
  #1.180236
  wts$Beta_bacon <- es(wts_bc, corrected = TRUE)
  wts$SE_bacon   <- se(wts_bc, corrected = TRUE)
  wts$P_bacon    <- pval(wts_bc, corrected = TRUE)

  c(
    uncorrected = lambda_gc_z(tstat(wts_bc, corrected = FALSE)),
    bacon_corrected = lambda_gc_z(tstat(wts_bc, corrected = TRUE))
  )

  wts_sig <- wts %>%
    filter(P_bacon <= bonf)
  lambda_gc(wts$Beta,wts$SE)
  pdf(file = file.path(inflation_dir, "weighted_transanc_smoker_GI.pdf"),height = 18,width = 20)
  estimates(wts_bc)
  print(traces(wts_bc,burnin = F))
  print(posteriors(wts_bc))
  print(plot(wts_bc,type='hist'))
  print(plot(wts_bc,type='qq'))
  dev.off()

  wtf_bc <- bacon(teststatistics = wtf$Z,effectsizes = wtf$Beta, standarderrors = wtf$SE)
  inflation(wtf_bc)
  # sigma.0
  #1.086478
  wtf$Beta_bacon <- es(wtf_bc, corrected = TRUE)
  wtf$SE_bacon   <- se(wtf_bc, corrected = TRUE)
  wtf$P_bacon    <- pval(wtf_bc, corrected = TRUE)

  c(
    uncorrected = lambda_gc_z(tstat(wtf_bc, corrected = FALSE)),
    bacon_corrected = lambda_gc_z(tstat(wtf_bc, corrected = TRUE))
  )

  wtf_sig <- wtf %>%
    filter(P_bacon <= bonf)
  lambda_gc(wtf$Beta,wtf$SE)
  estimates(wtf_bc)
  pdf(file = file.path(inflation_dir, "weighted_transanc_formersmoker_GI.pdf"),height = 18,width = 20)
  print(traces(wtf_bc,burnin = F))
  print(posteriors(wtf_bc))
  print(plot(wtf_bc,type='hist'))
  print(plot(wtf_bc,type='qq'))
  dev.off()



  library(data.table)
  library(dplyr)

  manifest_dir <- file.path(project_dir, "references")

  epic_manifest <- fread(
    file.path(manifest_dir, "EPIC.hg38.manifest.tsv.gz"),
    select = "Probe_ID"
  )

  hm450_manifest <- fread(
    file.path(manifest_dir, "HM450.hg38.manifest.tsv.gz"),
    select = "Probe_ID"
  )

  epic_probes <- unique(na.omit(epic_manifest$Probe_ID))
  hm450_probes <- unique(na.omit(hm450_manifest$Probe_ID))

  wes_sig <- wes_sig %>%
    mutate(
      CpG_ID  = sub("_.*$", "", V1),
      on_EPIC = CpG_ID %in% epic_probes,
      on_450K = CpG_ID %in% hm450_probes,
      array_overlap = case_when(
        on_EPIC & on_450K ~ "EPIC_AND_450K",
        on_EPIC           ~ "EPIC_ONLY",
        on_450K           ~ "450K_ONLY",
        TRUE              ~ "MSA_ONLY"
      )
    )

  table(wes_sig$array_overlap)

  wef_sig <- wef_sig %>%
    mutate(
      CpG_ID  = sub("_.*$", "", V1),
      on_EPIC = CpG_ID %in% epic_probes,
      on_450K = CpG_ID %in% hm450_probes,
      array_overlap = case_when(
        on_EPIC & on_450K ~ "EPIC_AND_450K",
        on_EPIC           ~ "EPIC_ONLY",
        on_450K           ~ "450K_ONLY",
        TRUE              ~ "MSA_ONLY"
      )
    )

  table(wef_sig$array_overlap)


  wts_sig <- wts_sig %>%
    mutate(
      CpG_ID  = sub("_.*$", "", V1),
      on_EPIC = CpG_ID %in% epic_probes,
      on_450K = CpG_ID %in% hm450_probes,
      array_overlap = case_when(
        on_EPIC & on_450K ~ "EPIC_AND_450K",
        on_EPIC           ~ "EPIC_ONLY",
        on_450K           ~ "450K_ONLY",
        TRUE              ~ "MSA_ONLY"
      )
    )

  table(wts_sig$array_overlap)


  wtf_sig <- wtf_sig %>%
    mutate(
      CpG_ID  = sub("_.*$", "", V1),
      on_EPIC = CpG_ID %in% epic_probes,
      on_450K = CpG_ID %in% hm450_probes,
      array_overlap = case_when(
        on_EPIC & on_450K ~ "EPIC_AND_450K",
        on_EPIC           ~ "EPIC_ONLY",
        on_450K           ~ "450K_ONLY",
        TRUE              ~ "MSA_ONLY"
      )
    )

  table(wtf_sig$array_overlap)


  all_sig <- bind_rows(
    "Smokers, Euro"  = wes_sig,
    "Former, Euro"   = wef_sig,
    "Smokers, Trans" = wts_sig,
    "Former, Trans"  = wtf_sig,
    .id = "Model"
  )

  msa_only_unique <- all_sig %>%
    filter(array_overlap == "MSA_ONLY") %>%
    distinct(CpG_ID, .keep_all = TRUE)

  dim(msa_only_unique)
  msa_only_unique


  write.table(wes_sig,file=file.path(inflation_dir, "significant/unimputed_weighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)

  write.table(wef_sig,file=file.path(inflation_dir, "significant/unimputed_weighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)

  write.table(wts_sig,file=file.path(inflation_dir, "significant/unimputed_weighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)

  write.table(wtf_sig,file=file.path(inflation_dir, "significant/unimputed_weighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)


  write.table(wes,file=file.path(inflation_dir, "full/unimputed_weighted_smokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)

  write.table(wef,file=file.path(inflation_dir, "full/unimputed_weighted_formersmokers_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)

  write.table(wts,file=file.path(inflation_dir, "full/unimputed_weighted_smokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)

  write.table(wtf,file=file.path(inflation_dir, "full/unimputed_weighted_formersmokers_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.tsv"),
              sep='\t',quote=F,na='',row.names = F)
}
