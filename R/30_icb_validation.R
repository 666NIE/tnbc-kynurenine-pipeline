# 30_icb_validation.R
# I-SPY2 exploratory analysis under the locked within-TNBC CD8A/CD8B + IDO1 definition.
# This is not an immunotherapy-specific predictive validation.
source("R/00_config.R")
source("R/00_cd8_ido1_profile.R")
source("R/00_geo_download.R")
suppressPackageStartupMessages({library(tidyverse); library(data.table)})

ispy2_dir <- "data-raw/manual_downloads"
ispy2_expr <- geo_find_or_download(
  "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194040/suppl/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz",
  ispy2_dir)
ispy2_gpl20078 <- geo_find_or_download(
  "GSE194040-GPL20078_series_matrix.txt.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194040/matrix/GSE194040-GPL20078_series_matrix.txt.gz",
  ispy2_dir)
ispy2_gpl30493 <- geo_find_or_download(
  "GSE194040-GPL30493_series_matrix.txt.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194040/matrix/GSE194040-GPL30493_series_matrix.txt.gz",
  ispy2_dir)

parse_geo_meta <- function(f) {
  lines <- geo_read_lines(f)
  grab <- function(prefix) {
    hit <- lines[startsWith(lines, prefix)]
    if (!length(hit)) return(NULL)
    lapply(hit, function(h) {
      v <- strsplit(sub(paste0("^", prefix, "\t"), "", h), "\t")[[1]]
      gsub('^"|"$', "", v)
    })
  }
  chars <- grab("!Sample_characteristics_ch1")
  keys <- vapply(chars, function(x) sub(":.*$", "", x[1]), character(1))
  vals <- do.call(rbind, lapply(chars, function(x) sub("^[^:]*:\\s*", "", x)))
  meta <- as.data.frame(t(vals), stringsAsFactors = FALSE)
  colnames(meta) <- make.unique(keys)
  meta <- cbind(geo_accession = grab("!Sample_geo_accession")[[1]],
                title = grab("!Sample_title")[[1]], meta)
  rownames(meta) <- NULL
  meta
}
meta <- rbind(
  parse_geo_meta(ispy2_gpl20078),
  parse_geo_meta(ispy2_gpl30493)
)
meta$pid <- as.character(meta$`patient id`)
meta <- meta %>% filter(!duplicated(pid))
expr <- fread(ispy2_expr)
emat <- as.matrix(expr[, -1])
rownames(emat) <- as.character(expr[[1]])
storage.mode(emat) <- "numeric"
common <- intersect(meta$pid, colnames(emat))
meta <- meta %>% filter(pid %in% common)
emat <- emat[, meta$pid, drop = FALSE]

# Preserve the original pathway-score pipeline; only the profile definition is replaced.
ss_methods <- c("Kynurenine", "Glycolysis", "Glutamine", "Adenosine")
sc <- bind_cols(tibble(pid = colnames(emat)),
  as_tibble(sapply(names(params$gene_sets), function(nm) {
    v <- if (nm %in% ss_methods) simple_ssgsea(emat, params$gene_sets[[nm]])
         else calc_z(params$gene_sets[[nm]], emat)
    as.numeric(scale(v))
  })))
for (g in c("AFMID", "SLC7A5")) {
  if (g %in% rownames(emat)) sc[[g]] <- as.numeric(scale(emat[g, ]))
}

d <- meta %>%
  select(pid, hr, her2, mp, pcr, arm, `adjustment method`) %>%
  left_join(sc, by = "pid") %>%
  mutate(tnbc = hr == 0 & her2 == 0, pcr = as.integer(pcr))
tnbc_ids <- d$pid[d$tnbc]
prof <- make_cd8_ido1_profile(emat, tnbc_ids, "I-SPY2") %>%
  rename(pid = sample)
d <- d %>% left_join(prof %>% select(-cohort), by = "pid")
# File-level provenance is constant; profile values themselves remain TNBC-only.
d$profile_definition <- PROFILE_DEFINITION_VERSION

pembro <- d %>% filter(tnbc, arm == "Paclitaxel + Pembrolizumab",
                       !is.na(profile), !is.na(pcr))
ctrl <- d %>% filter(tnbc, arm == "Paclitaxel", !is.na(profile), !is.na(pcr))
cat("I-SPY2 TNBC n:", sum(d$tnbc), " | pembrolizumab evaluable:", nrow(pembro),
    " | paclitaxel evaluable:", nrow(ctrl), "\n")

# Main within-arm association and treatment interaction, both explicitly exploratory.
tab <- table(factor(pembro$profile, levels = c(FALSE, TRUE)),
             factor(pembro$pcr, levels = c(0, 1)))
ft <- fisher.test(tab)
m1 <- glm(pcr ~ profile, data = pembro, family = binomial)
m1b <- glm(pcr ~ profile + mp, data = pembro, family = binomial)
d2 <- d %>% filter(tnbc, arm %in% c("Paclitaxel + Pembrolizumab", "Paclitaxel"),
                   !is.na(profile), !is.na(pcr)) %>%
  mutate(pembro = arm != "Paclitaxel")
m2 <- glm(pcr ~ profile * pembro, data = d2, family = binomial)
interaction_p <- summary(m2)$coefficients["profileTRUE:pembroTRUE", "Pr(>|z|)"]
if (is.na(interaction_p)) interaction_p <- summary(m2)$coefficients[nrow(summary(m2)$coefficients), 4]
ct <- cor.test(d$T_cell[d$tnbc], d$Kynurenine[d$tnbc], method = "spearman")
ct2 <- cor.test(d$Cytotoxicity[d$tnbc], d$Kynurenine[d$tnbc], method = "spearman")

write.csv(d, file.path(dirs$results, "30_ispY2_annot_scores.csv"), row.names = FALSE)
write.csv(profile_prevalence(d %>% filter(tnbc) %>% rename(sample = pid), "I-SPY2"),
          file.path(dirs$results, "30_ispY2_profile_prevalence.csv"), row.names = FALSE)
summary_out <- data.frame(
  test = c("tnbc_n", "pembro_n", "pembro_profile_n", "control_n", "control_profile_n",
           "fisher_profile_pcr", "OR_profile", "OR_lo", "OR_hi", "interaction_p",
           "rho_kyn_tcell", "rho_kyn_cyto"),
  value = c(sum(d$tnbc), nrow(pembro), sum(pembro$profile), nrow(ctrl), sum(ctrl$profile),
            ft$p.value, unname(exp(coef(m1))["profileTRUE"]),
            suppressWarnings(exp(confint(m1))["profileTRUE", 1]),
            suppressWarnings(exp(confint(m1))["profileTRUE", 2]), interaction_p,
            unname(ct$estimate), unname(ct2$estimate)),
  stringsAsFactors = FALSE
)
write.csv(summary_out, file.path(dirs$results, "30_icb_validation_summary.csv"), row.names = FALSE)
print(tab)
print(summary_out)
message("30 done under ", PROFILE_DEFINITION_VERSION)
