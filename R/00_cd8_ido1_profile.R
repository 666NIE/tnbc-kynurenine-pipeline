# 00_cd8_ido1_profile.R
# Locked cross-cohort operational definition, version 1.
# For EACH cohort, use TNBC samples only. Z-standardize CD8A, CD8B and IDO1
# separately across ALL eligible TNBC samples before endpoint complete-case filtering.
# CD8_score = mean(CD8A_z, CD8B_z); profile-positive = CD8_score < 0 & IDO1_z < 0.
# z < 0 means below the cohort TNBC mean, NOT below the median.

PROFILE_DEFINITION_VERSION <- "CD8A_CD8B_IDO1_z_within_TNBC_v1"
PROFILE_REQUIRED_GENES <- c("CD8A", "CD8B", "IDO1")

z_within_tnbc <- function(x, label = "gene") {
  x <- as.numeric(x)
  ok <- is.finite(x)
  out <- rep(NA_real_, length(x))
  if (sum(ok) < 2L) stop(label, ": fewer than two finite TNBC values.")
  s <- stats::sd(x[ok])
  if (!is.finite(s) || s == 0) stop(label, ": zero/invalid SD among TNBC samples.")
  out[ok] <- (x[ok] - mean(x[ok])) / s
  out
}

make_cd8_ido1_profile <- function(expr, tnbc_ids = colnames(expr), cohort = "cohort") {
  if (is.null(rownames(expr)) || is.null(colnames(expr))) {
    stop(cohort, ": expression matrix must have gene row names and sample column names.")
  }
  rn <- toupper(trimws(rownames(expr)))
  if (anyDuplicated(rn)) stop(cohort, ": collapse probes/duplicate gene rows before profiling.")
  rownames(expr) <- rn
  tnbc_ids <- unique(as.character(tnbc_ids))
  tnbc_ids <- tnbc_ids[tnbc_ids %in% colnames(expr)]
  if (!length(tnbc_ids)) stop(cohort, ": no TNBC samples matched expression columns.")
  missing_genes <- setdiff(PROFILE_REQUIRED_GENES, rownames(expr))
  if (length(missing_genes)) {
    stop(cohort, ": missing required gene(s): ", paste(missing_genes, collapse = ", "))
  }
  e <- expr[PROFILE_REQUIRED_GENES, tnbc_ids, drop = FALSE]
  storage.mode(e) <- "numeric"
  ez <- t(vapply(seq_len(nrow(e)), function(i) {
    z_within_tnbc(e[i, ], paste0(cohort, "/", rownames(e)[i]))
  }, numeric(ncol(e))))
  rownames(ez) <- rownames(e)
  colnames(ez) <- colnames(e)
  cd8_score <- colMeans(ez[c("CD8A", "CD8B"), , drop = FALSE], na.rm = FALSE)
  ido1_z <- as.numeric(ez["IDO1", ])
  profile <- ifelse(is.na(cd8_score) | is.na(ido1_z), NA,
                    cd8_score < 0 & ido1_z < 0)
  out <- data.frame(
    sample = tnbc_ids,
    cohort = cohort,
    CD8A_z = as.numeric(ez["CD8A", ]),
    CD8B_z = as.numeric(ez["CD8B", ]),
    CD8_score = as.numeric(cd8_score),
    IDO1_z = ido1_z,
    CD8_low = ifelse(is.na(cd8_score), NA, cd8_score < 0),
    IDO1_low = ifelse(is.na(ido1_z), NA, ido1_z < 0),
    profile = as.logical(profile),
    profile_definition = PROFILE_DEFINITION_VERSION,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  stopifnot(nrow(out) == length(tnbc_ids))
  # Internal audit: means should be zero and SDs one among finite TNBC values.
  for (nm in c("CD8A_z", "CD8B_z", "IDO1_z")) {
    stopifnot(abs(mean(out[[nm]], na.rm = TRUE)) < 1e-8)
    stopifnot(abs(stats::sd(out[[nm]], na.rm = TRUE) - 1) < 1e-8)
  }
  out
}

assert_current_profile <- function(d, file_label = "input") {
  if (!"profile_definition" %in% colnames(d)) {
    stop(file_label, " is an old output without profile_definition; rerun its source script.")
  }
  if (any(d$profile_definition != PROFILE_DEFINITION_VERSION, na.rm = TRUE) ||
      any(is.na(d$profile_definition))) {
    stop(file_label, " uses a different/stale profile definition; rerun its source script.")
  }
  invisible(TRUE)
}

profile_prevalence <- function(d, cohort_label) {
  assert_current_profile(d, cohort_label)
  ok <- !is.na(d$profile)
  data.frame(
    cohort = cohort_label,
    n_tnbc = sum(ok),
    profile_n = sum(d$profile[ok]),
    profile_pct = 100 * mean(d$profile[ok]),
    profile_definition = PROFILE_DEFINITION_VERSION,
    stringsAsFactors = FALSE
  )
}
