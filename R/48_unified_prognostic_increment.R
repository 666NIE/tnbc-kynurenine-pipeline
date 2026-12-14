# 48_unified_prognostic_increment.R
# Exploratory cross-cohort prognostic discrimination and incremental association.
# METABRIC: age + NPI + CD8_score; separately add IDO1_z or Kyn_score.
# GSE21653: CD8_score; add IDO1_z.
# C-index bootstrap CIs describe apparent discrimination; they are not external validation,
# optimism correction, decision-curve analysis, or evidence of clinical utility.
source("R/00_config.R")
source("R/00_cd8_ido1_profile.R")
suppressPackageStartupMessages(library(survival))

BOOT_N <- 1000L
BOOT_SEED <- 20261209L

c_index <- function(fit) unname(summary(fit)$concordance[1])
lrt_p <- function(base, full) {
  a <- anova(base, full, test = "LRT")
  pc <- grep("^Pr", colnames(a), value = TRUE)
  if (!length(pc)) stop("LRT p-value column not found.")
  as.numeric(a[2, pc[1]])
}

fit_increment <- function(dat, cohort, added_label, base_vars, boot_n = BOOT_N) {
  need <- c("time", "event", base_vars, "added")
  dat <- dat[complete.cases(dat[, need, drop = FALSE]) & dat$time > 0, , drop = FALSE]
  if (nrow(dat) < 20 || sum(dat$event) < 5) {
    stop(cohort, "/", added_label, ": insufficient complete cases or events.")
  }
  base_formula <- reformulate(base_vars, response = "Surv(time, event)")
  full_formula <- reformulate(c(base_vars, "added"), response = "Surv(time, event)")
  base <- coxph(base_formula, data = dat)
  full <- coxph(full_formula, data = dat)
  sf <- summary(full)
  added_hr <- unname(sf$conf.int["added", "exp(coef)"])
  added_lo <- unname(sf$conf.int["added", "lower .95"])
  added_hi <- unname(sf$conf.int["added", "upper .95"])
  added_p <- unname(sf$coefficients["added", "Pr(>|z|)"])

  set.seed(BOOT_SEED)
  boots <- vector("list", boot_n)
  for (b in seq_len(boot_n)) {
    ii <- sample.int(nrow(dat), replace = TRUE)
    bd <- dat[ii, , drop = FALSE]
    ans <- tryCatch({
      fb <- coxph(base_formula, data = bd)
      ff <- coxph(full_formula, data = bd)
      cb <- c_index(fb); cf <- c_index(ff)
      c(base = cb, full = cf, delta = cf - cb)
    }, error = function(e) c(base = NA_real_, full = NA_real_, delta = NA_real_))
    boots[[b]] <- ans
  }
  bm <- do.call(rbind, boots)
  ci <- function(x) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE, type = 6))
  cb_ci <- ci(bm[, "base"]); cf_ci <- ci(bm[, "full"]); dc_ci <- ci(bm[, "delta"])
  out <- data.frame(
    cohort = cohort, added_variable = added_label,
    base_model = paste(base_vars, collapse = " + "),
    n = nrow(dat), events = sum(dat$event),
    added_HR_per_SD = added_hr, added_HR_lo = added_lo, added_HR_hi = added_hi,
    added_p = added_p, C_base = c_index(base), C_base_lo = cb_ci[1], C_base_hi = cb_ci[2],
    C_full = c_index(full), C_full_lo = cf_ci[1], C_full_hi = cf_ci[2],
    delta_C = c_index(full) - c_index(base), delta_C_lo = dc_ci[1], delta_C_hi = dc_ci[2],
    LRT_p = lrt_p(base, full), bootstrap_requested = boot_n,
    bootstrap_success = sum(complete.cases(bm)), seed = BOOT_SEED,
    estimand = "apparent_C_index_with_percentile_bootstrap_CI",
    stringsAsFactors = FALSE
  )
  list(summary = out, bootstrap = data.frame(cohort = cohort, added_variable = added_label,
                                             iteration = seq_len(boot_n), bm),
       base_fit = base, full_fit = full)
}

all_results <- list(); all_boots <- list(); fitted_models <- list()

# ---- METABRIC: accept either 06_ or 13_ filenames, but validate object structure. ----
find_metabric_input <- function(candidates, label) {
  for (dd in c("results", ".", "data-raw/manual_downloads")) {
    for (fn in candidates) {
      f <- file.path(dd, fn)
      if (file.exists(f)) {
        message(label, " input: ", f)
        return(f)
      }
    }
  }
  stop("Missing ", label, ". Tried: ", paste(candidates, collapse = ", "),
       ". Place the existing file under results/; do not rename an unrelated object.")
}
extract_metabric_survival <- function(x) {
  if (!is.null(x$msurv)) return(x$msurv)
  # Some older objects store the TNBC clinical/score table as x$metabric but not x$msurv.
  if (is.null(x$metabric)) {
    stop("The METABRIC RDS contains neither 'msurv' nor 'metabric'. Object top-level names: ",
         paste(names(x), collapse = ", "))
  }
  d <- x$metabric
  pick <- function(pattern) {
    hit <- grep(pattern, colnames(d), value = TRUE, ignore.case = TRUE)
    if (length(hit)) hit[1] else NA_character_
  }
  osc <- pick("^OS[_\\.]STATUS$")
  otc <- pick("^OS[_\\.]MONTHS$")
  if (any(is.na(c(osc, otc)))) {
    stop("x$metabric lacks OS status/months. Available columns include: ",
         paste(head(colnames(d), 40), collapse = ", "))
  }
  d$os_event <- ifelse(grepl("DECEASED|1:", d[[osc]]), 1, 0)
  d$os_time <- suppressWarnings(as.numeric(d[[otc]]))
  d <- d[!is.na(d$os_time) & d$os_time > 0, , drop = FALSE]
  d
}
metabric_file <- find_metabric_input(c("06_metabric.rds", "13_metabric.rds"), "METABRIC clinical/survival")
expr_file <- find_metabric_input(c("06_metabric_expr.rds", "13_metabric_expr.rds"), "METABRIC expression")
x <- readRDS(metabric_file)
msurv <- extract_metabric_survival(x)
required_m <- c("PATIENT_ID_EXPR", "AGE_AT_DIAGNOSIS", "NPI", "Kyn_score")
missing_m <- setdiff(required_m, colnames(msurv))
if (length(missing_m)) {
  stop("METABRIC survival table lacks required column(s): ", paste(missing_m, collapse = ", "),
       ". Available columns include: ", paste(head(colnames(msurv), 50), collapse = ", "))
}
mexpr <- readRDS(expr_file)
prof_m <- make_cd8_ido1_profile(mexpr, colnames(mexpr), "METABRIC")
write.csv(prof_m, file.path(dirs$results, "48_metabric_profile_perpatient.csv"), row.names = FALSE)
write.csv(profile_prevalence(prof_m, "METABRIC"),
          file.path(dirs$results, "48_metabric_profile_prevalence.csv"), row.names = FALSE)
idx <- match(msurv$PATIENT_ID_EXPR, prof_m$sample)
if (anyNA(idx)) stop("Some METABRIC survival patients were not matched to expression profiles.")
msurv$CD8_score <- prof_m$CD8_score[idx]
msurv$IDO1_z <- prof_m$IDO1_z[idx]
msurv$age <- suppressWarnings(as.numeric(as.character(msurv$AGE_AT_DIAGNOSIS)))
msurv$NPI <- suppressWarnings(as.numeric(as.character(msurv$NPI)))
msurv$time <- msurv$os_time; msurv$event <- msurv$os_event
# Age and NPI are scaled once within the TNBC survival object; added variables are per-SD z scores.
msurv$age_z <- as.numeric(scale(msurv$age))
msurv$NPI_z <- as.numeric(scale(msurv$NPI))
msurv$Kyn_z <- as.numeric(scale(msurv$Kyn_score))

for (nm in c("IDO1_z", "Kyn_z")) {
  dat <- msurv; dat$added <- dat[[nm]]
  label <- if (nm == "IDO1_z") "IDO1" else "Kyn score"
  fit <- fit_increment(dat, "METABRIC", label, c("age_z", "NPI_z", "CD8_score"))
  key <- paste("METABRIC", nm, sep = "_")
  all_results[[key]] <- fit$summary; all_boots[[key]] <- fit$bootstrap
  fitted_models[[key]] <- list(base = fit$base_fit, full = fit$full_fit)
}

# ---- GSE21653: output from updated script 36 is mandatory. ----
f53 <- file.path(dirs$results, "36_gse21653_perpatient.csv")
if (!file.exists(f53)) stop("Run updated R/36_gse21653_decomposition.R before script 48.")
d53 <- read.csv(f53, check.names = FALSE)
assert_current_profile(d53, f53)
required53 <- c("t", "e", "CD8_score", "IDO1_z")
if (!all(required53 %in% colnames(d53))) stop("GSE21653 output lacks locked continuous fields.")
d53$time <- d53$t; d53$event <- d53$e; d53$added <- d53$IDO1_z
fit53 <- fit_increment(d53, "GSE21653", "IDO1", "CD8_score")
all_results[["GSE21653_IDO1"]] <- fit53$summary
all_boots[["GSE21653_IDO1"]] <- fit53$bootstrap
fitted_models[["GSE21653_IDO1"]] <- list(base = fit53$base_fit, full = fit53$full_fit)

result48 <- do.call(rbind, all_results)
rownames(result48) <- NULL
boot48 <- do.call(rbind, all_boots)
write.csv(result48, file.path(dirs$results, "48_prognostic_increment_summary.csv"), row.names = FALSE)
write.csv(boot48, file.path(dirs$results, "48_prognostic_increment_bootstrap.csv"), row.names = FALSE)
saveRDS(fitted_models, file.path(dirs$results, "48_prognostic_increment_models.rds"))
print(result48)
writeLines(c(
  paste0("Profile definition: ", PROFILE_DEFINITION_VERSION),
  "METABRIC base model: age + NPI + CD8_score; IDO1 and Kyn score were added separately.",
  "GSE21653 base model: CD8_score; IDO1 was added as a continuous z score.",
  "C-index intervals are apparent, nonparametric percentile-bootstrap intervals; no clinical utility is implied."
), file.path(dirs$results, "48_analysis_notes.txt"))
message("48 done under ", PROFILE_DEFINITION_VERSION)
