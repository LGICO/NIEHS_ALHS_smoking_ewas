## S7–S8 sensitivity analysis excluding former smokers who quit <1 year before blood draw.
## Use the same weighted models and compare against the existing S7–S8 outputs.
library(dplyr)
library(data.table)
library(survey)
library(parallel)

project_dir <- "."
input_file <- "751_clean_pc.rdata"
baseline_dir <- file.path(project_dir, "output", "former_vs_current")
output_dir <- file.path(project_dir, "output", "former_vs_current_exclude_lt1yr")
model_names <- c(
  "unimputed_weighted_restricted_former_vs_current_euro",
  "unimputed_weighted_restricted_former_vs_current_transancestry"
)
baseline_paths <- file.path(baseline_dir, "annotated", paste0(model_names, "_annotated.tsv"))
stopifnot(all(file.exists(baseline_paths)))

dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)

load(input_file)

## Use the unimputed methylation values, matching the primary reported analyses.
betap <- t(betas_miss_masked)

## Recode smoking status using Current as the reference category.
smoke_raw <- as.character(pheno$LH_smoke_status)
pheno$LH_smoke_status <- dplyr::case_when(
  smoke_raw %in% c("Never", "0") ~ "Never",
  smoke_raw %in% c("Former", "1") ~ "Former",
  smoke_raw %in% c("Current", "2") ~ "Current",
  smoke_raw %in% c("M", "Missing", "Unknown", "99") ~ "Missing",
  TRUE ~ NA_character_
)

## Retain the same coding used in the primary EWAS models.
anyets_raw <- as.character(pheno$ANYETS)
pheno$ANYETS <- dplyr::case_when(
  anyets_raw %in% c("No", "0") ~ "No",
  anyets_raw %in% c("Yes", "1") ~ "Yes",
  TRUE ~ "99"
)
pheno$ANYETS <- factor(pheno$ANYETS, levels=c("No", "Yes", "99"))

screen_raw <- as.character(pheno$LHSSCREEN_12142015)
pheno$LHSSCREEN_12142015 <- dplyr::case_when(
  screen_raw %in% c("Control", "0") ~ "Control",
  screen_raw %in% c("Case", "1") ~ "Case",
  TRUE ~ NA_character_
)
pheno$LHSSCREEN_12142015 <- factor(
  pheno$LHSSCREEN_12142015,
  levels=c("Control", "Case")
)

gender_raw <- tolower(as.character(pheno$Gender))
pheno$Gender <- dplyr::case_when(
  gender_raw %in% c("male", "0") ~ "male",
  gender_raw %in% c("female", "1") ~ "female",
  TRUE ~ NA_character_
)
pheno$Gender <- factor(pheno$Gender, levels=c("male", "female"))

state_raw <- as.character(pheno$STATE)
pheno$STATE <- dplyr::case_when(
  state_raw %in% c("IA", "0") ~ "IA",
  state_raw %in% c("NC", "1") ~ "NC",
  TRUE ~ NA_character_
)
pheno$STATE <- factor(pheno$STATE, levels=c("IA", "NC"))

european_raw <- as.character(pheno$European)
pheno$European <- dplyr::case_when(
  european_raw %in% c("European", "1") ~ "European",
  european_raw %in% c("Non_European", "Non-European", "0") ~ "Non_European",
  european_raw %in% c("GWAS sample failure", "99") ~ "GWAS_sample_failure",
  TRUE ~ NA_character_
)
pheno$European <- factor(
  pheno$European,
  levels=c("Non_European", "European", "GWAS_sample_failure")
)

## Match methylation rows explicitly to phenotype order.
stopifnot(
  all(pheno$Sample_ID %in% rownames(betap)),
  all(c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino") %in% names(pheno))
)
betap <- betap[match(pheno$Sample_ID, rownames(betap)), , drop=FALSE]
stopifnot(identical(rownames(betap), pheno$Sample_ID))

## Calculate the same asthma sampling weights before restricting smoking groups.
p_asthma_overall <- 0.06852481

add_asthma_weights <- function(dat) {
  n_asthma <- sum(dat$LHSSCREEN_12142015 == "Case", na.rm=TRUE)
  n_nonasthma <- sum(dat$LHSSCREEN_12142015 == "Control", na.rm=TRUE)
  p_asthma_nested <- n_asthma/(n_asthma+n_nonasthma)
  p_nonasthma_overall <- 1-p_asthma_overall
  p_nonasthma_nested <- 1-p_asthma_nested
  w_asthma <- 1/(p_asthma_nested/p_asthma_overall)
  w_nonasthma <- 1/(p_nonasthma_nested/p_nonasthma_overall)
  dat$asthma_weights <- ifelse(
    dat$LHSSCREEN_12142015 == "Case",
    w_asthma,
    w_nonasthma
  )
  dat
}

pheno_pc_all <- pheno %>%
  dplyr::filter(European == "European", !is.na(PC1)) %>%
  droplevels()

pheno <- add_asthma_weights(pheno)
pheno_pc_all <- add_asthma_weights(pheno_pc_all)

## Use the same years-since-quitting field as the other cessation analyses.
if (!"LH_TimeSinceSmked_v1" %in% names(pheno)) {
  cessation <- fread(
    file.path(project_dir, "samplesheets", "lhs28901_Methylation_Phenotype_2025APR29.txt"),
    select=c("LHID", "partid", "COMMENT", "LH_TimeSinceSmked_v1")
  ) %>%
    dplyr::filter(LHID %in% pheno$LHID, COMMENT != "Replicate") %>%
    dplyr::select(LHID, partid, LH_TimeSinceSmked_v1)
  matched <- dplyr::left_join(pheno, cessation, by=c("LHID", "partid"))
  stopifnot(identical(matched$Sample_ID, pheno$Sample_ID))
  pheno$LH_TimeSinceSmked_v1 <- matched$LH_TimeSinceSmked_v1
}

former <- pheno$LH_smoke_status %in% "Former"
years_since_quit <- as.numeric(as.character(pheno$LH_TimeSinceSmked_v1))
stopifnot(all(is.finite(years_since_quit[former])), all(years_since_quit[former] >= 0))
excluded_ids <- pheno$Sample_ID[former & years_since_quit < 1]
excluded_eur <- sum(pheno_pc_all$Sample_ID %in% excluded_ids)
stopifnot(length(excluded_ids) == 2L, excluded_eur == 1L)
message("Excluded recent quitters: EUR=", excluded_eur, ", TA=", length(excluded_ids))

## Restrict the EWAS to former and current smokers only.
## Current is the reference, so LH_smoke_statusFormer is Former minus Current.
pheno_fc <- pheno %>%
  dplyr::filter(
    LH_smoke_status %in% c("Current", "Former"),
    !Sample_ID %in% excluded_ids
  ) %>%
  dplyr::mutate(
    LH_smoke_status=factor(
      LH_smoke_status,
      levels=c("Current", "Former")
    )
  ) %>%
  droplevels()

pheno_pc_fc <- pheno_pc_all %>%
  dplyr::filter(
    LH_smoke_status %in% c("Current", "Former"),
    !Sample_ID %in% excluded_ids
  ) %>%
  dplyr::mutate(
    LH_smoke_status=factor(
      LH_smoke_status,
      levels=c("Current", "Former")
    )
  ) %>%
  droplevels()

betap_fc <- betap[match(pheno_fc$Sample_ID, rownames(betap)), , drop=FALSE]
betap_pc_fc <- betap[match(pheno_pc_fc$Sample_ID, rownames(betap)), , drop=FALSE]

stopifnot(
  identical(rownames(betap_fc), pheno_fc$Sample_ID),
  identical(rownames(betap_pc_fc), pheno_pc_fc$Sample_ID),
  identical(levels(pheno_fc$LH_smoke_status), c("Current", "Former")),
  identical(levels(pheno_pc_fc$LH_smoke_status), c("Current", "Former"))
)

## Extract the direct Former minus Current coefficient.
extract_former_current <- function(mdl, meth, dat1, use_t=FALSE) {
  b <- coef(mdl)
  V <- vcov(mdl)
  coefficient_name <- "LH_smoke_statusFormer"

  if (!coefficient_name %in% names(b)) {
    stop("The direct Former minus Current coefficient was not estimable")
  }

  estimate <- as.numeric(b[coefficient_name])
  se <- as.numeric(sqrt(V[coefficient_name, coefficient_name]))
  statistic <- estimate/se

  if (use_t) {
    p_value <- 2*pt(abs(statistic), df=mdl$df.residual, lower.tail=FALSE)
  } else {
    p_value <- 2*pnorm(abs(statistic), lower.tail=FALSE)
  }

  mf <- model.frame(mdl)
  N <- nrow(mf)
  n_former <- sum(mf$LH_smoke_status == "Former")
  n_current <- sum(mf$LH_smoke_status == "Current")

  out <- c(estimate, se, statistic, p_value, N, n_former, n_current)
  names(out) <- c("Beta", "SE", "tstat", "P", "N", "N.exp", "N.unexp")
  out
}

fit_weighted_euro <- function(meth, dat1) {
  dat <- svydesign(
    id=~Sample_ID,
    weights=~asthma_weights,
    data=data.frame(y=meth, dat1)
  )
  mdl <- svyglm(
    y ~ LH_smoke_status + ANYETS + Gender + LH_BMI + AgeAtHomeVisit +
      STATE + B + NK + CD4T + CD8T + Mono + Neutro + Eosino + PC1 +
      PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10,
    design=dat
  )
  extract_former_current(mdl, meth, dat1, use_t=FALSE)
}

fit_weighted_trans <- function(meth, dat1) {
  dat <- svydesign(
    id=~Sample_ID,
    weights=~asthma_weights,
    data=data.frame(y=meth, dat1)
  )
  mdl <- svyglm(
    y ~ LH_smoke_status + ANYETS + European + Gender + LH_BMI +
      AgeAtHomeVisit + STATE + B + NK + CD4T + CD8T + Mono + Neutro +
      Eosino + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 +
      PC10,
    design=dat
  )
  extract_former_current(mdl, meth, dat1, use_t=FALSE)
}

allocated_cpus <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "33"))
stopifnot(!is.na(allocated_cpus), allocated_cpus >= 2L)
cl <- makeCluster(allocated_cpus-1L)
clusterEvalQ(cl, {
  library(survey)
  NULL
})
clusterExport(cl, "extract_former_current", envir=environment())

run_model <- function(beta_data, phenotype_data, model_function, output_name) {
  results <- parApply(
    cl,
    beta_data,
    2,
    model_function,
    dat1=phenotype_data
  )
  results <- as.data.frame(t(results))
  write.csv(
    results,
    file=file.path(output_dir, output_name),
    row.names=TRUE
  )
  results
}

## N.exp is former smokers and N.unexp is current smokers.
results_weighted_euro <- run_model(
  betap_pc_fc,
  pheno_pc_fc,
  fit_weighted_euro,
  "unimputed_weighted_restricted_former_vs_current_EWAS_Results_europc_only_smoke_gender_BMI_age_state_cells_pcs.csv"
)

results_weighted_trans <- run_model(
  betap_fc,
  pheno_fc,
  fit_weighted_trans,
  "unimputed_weighted_restricted_former_vs_current_EWAS_Results_transanc_smoke_gender_BMI_age_state_cells_pcs.csv"
)

stopCluster(cl)

bonf <- 0.05/230275

## Annotate all results and save Bonferroni-significant results separately
###############################################################################

annotated_dir <- file.path(output_dir, "annotated")
annotated_filtered_dir <- file.path(output_dir, "annotated_filtered")

dir.create(annotated_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(annotated_filtered_dir, recursive=TRUE, showWarnings=FALSE)

reference_dir <- file.path(project_dir, "references")

msa_annotation <- data.table::fread(
  file.path(reference_dir, "MSA.hg38.manifest.gencode.v41.tsv.gz")
)

epic_cpgs <- data.table::fread(
  file.path(reference_dir, "EPIC.hg38.manifest.gencode.v36.tsv.gz"),
  select="probeID"
)$probeID

epicv2_cpgs <- data.table::fread(
  file.path(reference_dir, "EPICv2.hg38.manifest.gencode.v41.tsv.gz"),
  select="probeID"
)$probeID

hm450_cpgs <- data.table::fread(
  file.path(reference_dir, "HM450.hg38.manifest.tsv.gz"),
  select="Probe_ID"
)$Probe_ID

epic_cpgs <- unique(sub("_.*$", "", epic_cpgs))
epicv2_cpgs <- unique(sub("_.*$", "", epicv2_cpgs))
hm450_cpgs <- unique(sub("_.*$", "", hm450_cpgs))

annotate_ewas_results <- function(results) {
  annotated <- data.frame(
    Probe_ID=rownames(results),
    results,
    row.names=NULL,
    check.names=FALSE
  ) %>%
    dplyr::mutate(
      CpG_ID=sub("_.*$", "", Probe_ID),
      on_EPIC=CpG_ID %in% epic_cpgs,
      on_EPICv2=CpG_ID %in% epicv2_cpgs,
      on_450K=CpG_ID %in% hm450_cpgs,
      array_overlap=dplyr::case_when(
        on_EPIC & on_EPICv2 & on_450K ~ "EPIC_EPICv2_450K",
        on_EPIC & on_EPICv2 ~ "EPIC_EPICv2",
        on_EPIC & on_450K ~ "EPIC_450K",
        on_EPICv2 & on_450K ~ "EPICv2_450K",
        on_EPIC ~ "EPIC",
        on_EPICv2 ~ "EPICv2",
        on_450K ~ "450K",
        TRUE ~ "MSA_ONLY"
      )
    ) %>%
    dplyr::left_join(msa_annotation, by=c("Probe_ID"="probeID")) %>%
    dplyr::relocate(
      dplyr::any_of(c(
        "Probe_ID", "CpG_ID", "CpG_chrm", "CpG_beg", "CpG_end",
        "probe_strand", "genesUniq", "on_EPIC", "on_EPICv2", "on_450K",
        "array_overlap"
      ))
    )

  annotated
}

model_results <- setNames(list(results_weighted_euro, results_weighted_trans), model_names)
comparison_summary <- list()
crossing_probes <- list()

compare_results <- function(baseline, rerun, population, bonf) {
  stopifnot(
    !anyDuplicated(baseline$Probe_ID),
    !anyDuplicated(rerun$Probe_ID),
    setequal(baseline$Probe_ID, rerun$Probe_ID)
  )
  rerun <- rerun[match(baseline$Probe_ID, rerun$Probe_ID), ]
  sig_before <- is.finite(baseline$P) & baseline$P <= bonf
  sig_after <- is.finite(rerun$P) & rerun$P <= bonf
  change <- sig_before != sig_after
  finite_beta <- is.finite(baseline$Beta) & is.finite(rerun$Beta)
  beta_shift <- abs(rerun$Beta[finite_beta] - baseline$Beta[finite_beta])

  list(
    summary=data.table(
      Population=population,
      Tested_before=sum(is.finite(baseline$P)),
      Tested_after=sum(is.finite(rerun$P)),
      Significant_before=sum(sig_before),
      Significant_after=sum(sig_after),
      Retained=sum(sig_before & sig_after),
      Gained=sum(!sig_before & sig_after),
      Lost=sum(sig_before & !sig_after),
      Median_abs_beta_change=median(beta_shift),
      Max_abs_beta_change=max(beta_shift)
    ),
    changed=data.table(
      Population=rep(population, sum(change)),
      Probe_ID=baseline$Probe_ID[change],
      Gene=rerun$genesUniq[change],
      Change=ifelse(sig_after[change], "Gained", "Lost"),
      Beta_before=baseline$Beta[change],
      Beta_after=rerun$Beta[change],
      P_before=baseline$P[change],
      P_after=rerun$P[change],
      N_former_before=baseline$N.exp[change],
      N_former_after=rerun$N.exp[change]
    )
  )
}

for (i in seq_along(model_results)) {
  model_name <- model_names[i]
  annotated_results <- annotate_ewas_results(model_results[[i]])
  baseline <- fread(
    baseline_paths[i],
    select=c("Probe_ID", "Beta", "P", "N.exp")
  )
  comparison <- compare_results(baseline, annotated_results, c("EUR", "TA")[i], bonf)
  comparison_summary[[i]] <- comparison$summary
  crossing_probes[[i]] <- comparison$changed
  significant_annotated_results <- annotated_results %>%
    dplyr::filter(P <= bonf)

  data.table::fwrite(
    annotated_results,
    file=file.path(
      annotated_dir,
      paste0(model_name, "_annotated.tsv")
    ),
    sep="\t",
    na="NA"
  )

  data.table::fwrite(
    significant_annotated_results,
    file=file.path(
      annotated_filtered_dir,
      paste0(model_name, "_significant_annotated.tsv")
    ),
    sep="\t",
    na="NA"
  )
}

summary <- rbindlist(comparison_summary)
fwrite(summary, file.path(output_dir, "comparison_summary.tsv"), sep="\t")
fwrite(rbindlist(crossing_probes), file.path(output_dir, "significance_changes.tsv"), sep="\t")
print(summary)
