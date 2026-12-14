# 49_chemotherapy_meta_analysis.R
# Exploratory pCR association meta-analysis: GSE25066 + GSE20194 + GSE20271.
# Effect direction: log OR > 0 means higher pCR odds in the CD8-low/IDO1-low profile.
# Random-effects REML; 0.5 continuity correction only when a cohort has a zero cell.
# This analysis does NOT establish immunotherapy specificity or predictive utility.
source("R/00_config.R")
source("R/00_cd8_ido1_profile.R")
source("R/00_geo_download.R")
if (!requireNamespace("metafor", quietly = TRUE)) {
  stop("Package 'metafor' is required. Run install.packages('metafor') once, then rerun script 49.")
}
options(timeout = 600)

ensure_geo_matrix <- function(gse) {
  filename <- paste0(gse, "_series_matrix.txt.gz")
  prefix <- sub("[0-9]{3}$", "nnn", gse)
  url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s", prefix, gse, filename)
  geo_find_or_download(filename, url)
}
strip_quotes <- function(x) gsub('^"|"$', "", x)

parse_series_matrix <- function(f) {
  lines <- gsub("\r$", "", geo_read_lines(f))
  tb <- which(lines == "!series_matrix_table_begin")
  te <- which(lines == "!series_matrix_table_end")
  stopifnot(length(tb) == 1L, length(te) == 1L)
  tbl <- lines[(tb + 1L):(te - 1L)]
  m <- read.table(textConnection(tbl), sep = "\t", quote = "\"", comment.char = "",
                  fill = TRUE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
  probes <- as.character(m[[1]])
  if (probes[1] %in% c("ID_REF", "ID")) {
    m <- m[-1, , drop = FALSE]; probes <- probes[-1]
  }
  mat <- as.matrix(m[, -1, drop = FALSE]); storage.mode(mat) <- "numeric"
  rownames(mat) <- probes
  gsm <- grep("^!Sample_geo_accession", lines, value = TRUE)
  samples <- strip_quotes(strsplit(gsm[1], "\t", fixed = TRUE)[[1]][-1])
  colnames(mat) <- samples

  ch_lines <- lines[grepl("^!Sample_characteristics_ch1", lines)]
  ch_list <- lapply(ch_lines, function(l) {
    strip_quotes(strsplit(sub("^!Sample_characteristics_ch1[ \t]+", "", l), "\t")[[1]])
  })
  clin <- vector("list", length(samples))
  for (j in seq_along(samples)) {
    kv <- list()
    for (v in vapply(ch_list, function(x) if (length(x) >= j) x[j] else NA_character_, character(1))) {
      if (is.na(v) || !nzchar(v)) next
      s <- strsplit(v, ": ", fixed = TRUE)[[1]]
      if (length(s) >= 2L) kv[[tolower(trimws(s[1]))]] <- trimws(paste(s[-1], collapse = ": "))
    }
    clin[[j]] <- kv
  }
  names(clin) <- samples
  list(expr = mat, clin = clin)
}
get_clin <- function(clin, key) {
  key <- tolower(key)
  vapply(clin, function(x) if (!is.null(x[[key]])) as.character(x[[key]]) else NA_character_, character(1))
}
collapse_gpl96 <- function(mat, annotation_file) {
  ann_full <- geo_read_annotation(annotation_file)
  gcol <- grep("Gene Symbol|GENE_SYMBOL", colnames(ann_full), ignore.case = TRUE, value = TRUE)[1]
  pcol <- grep("^(ID|ID_REF)$", colnames(ann_full), value = TRUE)[1]
  ecol <- grep("^ENTREZ_GENE_ID$", colnames(ann_full), ignore.case = TRUE, value = TRUE)[1]
  if (any(is.na(c(gcol, pcol)))) stop("GPL96 annotation ID/Gene Symbol columns not found.")
  ann <- ann_full[ann_full[[pcol]] %in% rownames(mat), c(pcol, gcol)]
  colnames(ann) <- c("probe", "symbol")
  ann$symbol <- toupper(trimws(vapply(
    strsplit(as.character(ann$symbol), "\\s*///\\s*"), `[`, character(1), 1)))
  if (!is.na(ecol)) {
    ent <- as.character(ann_full[[ecol]][match(ann$probe, ann_full[[pcol]])])
    ent_first <- trimws(vapply(strsplit(ent, "\\s*///\\s*"), `[`, character(1), 1))
    required_entrez <- c(CD8A = "925", CD8B = "926", IDO1 = "3620")
    for (g in names(required_entrez)) {
      ann$symbol[!is.na(ent_first) & ent_first == required_entrez[[g]]] <- g
    }
  }
  ann <- ann[!is.na(ann$symbol) & nzchar(ann$symbol), , drop = FALSE]
  em <- rowMeans(mat, na.rm = TRUE)
  symbols <- sort(unique(ann$symbol))
  best_probe <- vapply(symbols, function(g) {
    probes <- ann$probe[ann$symbol == g]
    score <- em[probes]
    if (!length(probes) || !any(is.finite(score))) {
      stop("No finite expression values for annotated gene: ", g)
    }
    score[!is.finite(score)] <- -Inf
    unname(probes[which.max(score)])
  }, character(1))
  e <- mat[unname(best_probe), , drop = FALSE]
  rownames(e) <- names(best_probe)
  stopifnot(!anyDuplicated(rownames(e)))
  # Required GPL96 mappings verified against the official GEO annotation table.
  # Use raw-matrix probe rows directly to avoid incomplete legacy annotation subsets.
  required_gpl96_probes <- list(
    CD8A = "205758_at",
    CD8B = c("207979_s_at", "215332_s_at"),
    IDO1 = "210029_at"
  )
  direct_required <- lapply(names(required_gpl96_probes), function(g) {
    probes <- required_gpl96_probes[[g]]
    present <- probes[probes %in% rownames(mat)]
    if (!length(present)) stop("Raw GPL96 matrix lacks verified probe(s) for ", g)
    score <- rowMeans(mat[present, , drop = FALSE], na.rm = TRUE)
    if (!any(is.finite(score))) stop("No finite expression values for ", g)
    score[!is.finite(score)] <- -Inf
    chosen <- present[which.max(score)]
    out <- mat[chosen, , drop = FALSE]
    rownames(out) <- g
    out
  })
  direct_required <- do.call(rbind, direct_required)
  e <- e[!rownames(e) %in% rownames(direct_required), , drop = FALSE]
  e <- rbind(e, direct_required)
  missing_genes <- setdiff(PROFILE_REQUIRED_GENES, rownames(e))
  if (length(missing_genes)) {
    stop("GPL96 collapsed matrix is missing: ", paste(missing_genes, collapse = ", "))
  }
  e
}
normalize_pcr <- function(x) {
  x <- tolower(trimws(as.character(x)))
  ifelse(x %in% c("pcr", "pos", "positive", "1", "yes", "y"), "pCR",
  ifelse(x %in% c("rd", "neg", "negative", "0", "no", "n", "residual"), "RD", NA))
}
process_new_gpl96_cohort <- function(gse, annotation_file, keys, expected_n, expected_pcr) {
  f <- ensure_geo_matrix(gse)
  obj <- parse_series_matrix(f)
  er <- toupper(get_clin(obj$clin, keys["er"]))
  pr <- toupper(get_clin(obj$clin, keys["pr"]))
  her2 <- toupper(get_clin(obj$clin, keys["her2"]))
  pcr_all <- normalize_pcr(get_clin(obj$clin, keys["pcr"]))
  tnbc <- !is.na(er) & !is.na(pr) & !is.na(her2) & er == "N" & pr == "N" & her2 == "N"
  ids <- names(obj$clin)[tnbc]
  if (length(ids) != expected_n || sum(pcr_all[tnbc] == "pCR", na.rm = TRUE) != expected_pcr ||
      anyNA(pcr_all[tnbc])) {
    print(list(ER = table(er, useNA = "ifany"), PR = table(pr, useNA = "ifany"),
               HER2 = table(her2, useNA = "ifany"), pCR = table(pcr_all, useNA = "ifany")))
    stop(gse, ": TNBC/pCR denominator check failed. Expected ", expected_n, " TNBC and ",
         expected_pcr, " pCR; no meta-analysis was produced.")
  }
  e <- collapse_gpl96(obj$expr, annotation_file)
  prof <- make_cd8_ido1_profile(e, ids, gse)
  # Match against the verified clinical sample vector directly rather than
  # depending on names propagated through the pCR normalization step.
  idx <- match(prof$sample, names(obj$clin))
  if (anyNA(idx)) stop(gse, ": profile-to-clinical sample matching failed.")
  prof$pcr <- unname(pcr_all[idx])
  if (anyNA(prof$pcr) || sum(prof$pcr == "pCR") != expected_pcr) {
    stop(gse, ": pCR mapping audit failed after profile assignment; no meta-analysis was produced.")
  }
  write.csv(prof, file.path(dirs$results, paste0("49_", gse, "_perpatient.csv")), row.names = FALSE)
  message(gse, ": ", nrow(prof), " TNBC; ", sum(prof$pcr == "pCR"), " pCR; profile-positive ",
          sum(prof$profile, na.rm = TRUE))
  prof
}

ann_file <- geo_find_existing(c("GPL96-57554.txt", "GPL96.annot.gz"))
if (is.na(ann_file)) ann_file <- geo_find_or_download(
  "GPL96.annot.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz")

# Updated script 40 is the sole source for GSE25066.
f66 <- file.path(dirs$results, "40_gse25066_trap_assignment.csv")
if (!file.exists(f66)) stop("Run updated R/40_gse25066_validation.R before script 49.")
d66 <- read.csv(f66, check.names = FALSE)
assert_current_profile(d66, f66)
if (!"profile" %in% colnames(d66)) stop("GSE25066 output lacks the locked profile column.")
d66 <- d66[, c("sample", "profile", "pcr", "profile_definition")]

# Exact GEO characteristic keys verified from the series-matrix headers.
d194 <- process_new_gpl96_cohort(
  "GSE20194", ann_file,
  c(er = "er_status", pr = "pr_status", her2 = "her2 status", pcr = "pcr_vs_rd"), 71L, 25L)
d271 <- process_new_gpl96_cohort(
  "GSE20271", ann_file,
  c(er = "er status", pr = "pr status", her2 = "her 2 status", pcr = "pcr or rd"), 59L, 13L)

cohorts <- list(GSE25066 = d66,
                GSE20194 = d194[, c("sample", "profile", "pcr", "profile_definition")],
                GSE20271 = d271[, c("sample", "profile", "pcr", "profile_definition")])

effect_row <- function(d, cohort) {
  d <- d[!is.na(d$profile) & d$pcr %in% c("pCR", "RD"), ]
  a <- sum(d$profile & d$pcr == "pCR")  # profile+, pCR
  b <- sum(d$profile & d$pcr == "RD")   # profile+, RD
  cc <- sum(!d$profile & d$pcr == "pCR")# profile-, pCR
  dd <- sum(!d$profile & d$pcr == "RD") # profile-, RD
  raw <- matrix(c(a, b, cc, dd), nrow = 2, byrow = TRUE,
                dimnames = list(c("Profile+", "Profile-"), c("pCR", "RD")))
  fp <- fisher.test(raw)
  corrected <- any(raw == 0)
  z <- if (corrected) raw + 0.5 else raw
  log_or <- log((z[1, 1] * z[2, 2]) / (z[1, 2] * z[2, 1]))
  se <- sqrt(sum(1 / as.vector(z)))
  data.frame(cohort = cohort, n = nrow(d), profile_n = sum(d$profile), pcr_n = sum(d$pcr == "pCR"),
             profile_pcr = a, profile_rd = b, other_pcr = cc, other_rd = dd,
             OR = exp(log_or), log_OR = log_or, SE = se, OR_lo = exp(log_or - 1.96 * se),
             OR_hi = exp(log_or + 1.96 * se), Fisher_p = fp$p.value,
             continuity_correction = corrected, profile_definition = PROFILE_DEFINITION_VERSION,
             stringsAsFactors = FALSE)
}
effects <- do.call(rbind, Map(effect_row, cohorts, names(cohorts)))
rownames(effects) <- NULL
meta <- metafor::rma.uni(yi = effects$log_OR, sei = effects$SE, method = "REML")
pooled <- data.frame(
  model = "random-effects REML", k = meta$k, total_n = sum(effects$n),
  pooled_OR = unname(exp(meta$beta)), OR_lo = unname(exp(meta$ci.lb)),
  OR_hi = unname(exp(meta$ci.ub)), p = meta$pval, tau2 = meta$tau2,
  I2_percent = meta$I2, Q = meta$QE, Q_p = meta$QEp,
  interpretation = "exploratory chemotherapy association; not immunotherapy specificity",
  stringsAsFactors = FALSE
)
write.csv(effects, file.path(dirs$results, "49_chemotherapy_cohort_effects.csv"), row.names = FALSE)
write.csv(pooled, file.path(dirs$results, "49_chemotherapy_meta_summary.csv"), row.names = FALSE)
saveRDS(meta, file.path(dirs$results, "49_chemotherapy_meta_model.rds"))

pdf(file.path(dirs$figures, "FigureS_chemotherapy_meta.pdf"), width = 8, height = 4.5)
metafor::forest(meta, slab = effects$cohort, xlab = "Odds ratio for pCR (log scale)",
                atransf = exp, refline = 0, mlab = "Random-effects REML")
dev.off()
writeLines(c(
  paste0("Definition: ", PROFILE_DEFINITION_VERSION),
  "Only GSE25066, GSE20194 and GSE20271 were pooled.",
  "OR > 1 indicates higher pCR odds in the CD8-low/IDO1-low profile.",
  "The 0.5 continuity correction was applied only to cohorts with a zero cell and only for log-OR estimation.",
  "This exploratory analysis does not establish immunotherapy specificity or clinical predictive utility."
), file.path(dirs$results, "49_analysis_notes.txt"))
print(effects)
print(pooled)
message("49 done under ", PROFILE_DEFINITION_VERSION)
