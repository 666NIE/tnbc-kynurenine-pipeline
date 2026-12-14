# 47_unified_cd8_rerun.R
# TCGA rerun under the locked CD8A/CD8B + IDO1 within-TNBC definition.
# Run from repository root: Rscript R/47_unified_cd8_rerun.R
source("R/00_config.R")
source("R/00_cd8_ido1_profile.R")
suppressPackageStartupMessages(library(tidyverse))

coh <- readRDS(file.path(dirs$results, "01_cohort.rds"))
scr <- readRDS(file.path(dirs$results, "02_scores.rds"))
cl  <- readRDS(file.path(dirs$results, "03_cluster.rds"))
scores <- scr$scores
sub <- scores$patient
stopifnot(length(sub) > 0, all(sub %in% coh$patients))
expr <- coh$expr[, match(sub, coh$patients), drop = FALSE]
colnames(expr) <- sub
cluster <- as.character(cl$cluster[sub])
if (anyNA(cluster)) stop("TCGA cluster labels could not be aligned to patient IDs.")

prof <- make_cd8_ido1_profile(expr, sub, "TCGA")
stopifnot(identical(prof$sample, sub))
keep <- !is.na(prof$profile) & !is.na(cluster)
prof <- prof[keep, , drop = FALSE]
scores <- scores[keep, , drop = FALSE]
cluster <- cluster[keep]
profile <- prof$profile
is_c1 <- cluster == "C1"

# C1 concordance; low combined score predicts C1.
tab <- table(factor(profile, levels = c(FALSE, TRUE)),
             factor(is_c1, levels = c(FALSE, TRUE)))
ft <- fisher.test(tab)
tp <- tab["TRUE", "TRUE"]; fn <- tab["FALSE", "TRUE"]
fp <- tab["TRUE", "FALSE"]; tn <- tab["FALSE", "FALSE"]
sens <- tp / (tp + fn); spec <- tn / (tn + fp); ppv <- tp / (tp + fp)
combined_low <- prof$CD8_score + prof$IDO1_z
rs <- rank(combined_low)
n1 <- sum(is_c1); n0 <- sum(!is_c1)
auc_low <- 1 - (sum(rs[is_c1]) - n1 * (n1 + 1) / 2) / (n1 * n0)

# Panel-specificity analysis within profile-positive tumors.
d <- data.frame(
  patient = prof$sample[profile],
  kyn = scores$Kynurenine[profile],
  down = scores$Down_score[profile],
  subtype = cluster[profile],
  stringsAsFactors = FALSE
)
if (nrow(d) < 5) stop("Too few TCGA profile-positive tumors for panel-specificity analysis.")
ct <- cor.test(d$down, d$kyn, method = "spearman", exact = FALSE)
d$grp <- ifelse(d$down >= median(d$down, na.rm = TRUE), "high", "low")
f1 <- fisher.test(table(d$grp, d$subtype == "C1"))
p_high <- mean(d$subtype[d$grp == "high"] == "C1")
p_low <- mean(d$subtype[d$grp == "low"] == "C1")
f8 <- read.csv(file.path(dirs$results, "08_tide.csv"), check.names = FALSE)
d$tide <- f8$TIDE[match(d$patient, f8$patient)]
wt <- wilcox.test(tide ~ grp, data = d)

prof$cluster <- cluster
write.csv(prof, file.path(dirs$results, "47_tcga_profile_perpatient.csv"), row.names = FALSE)
prev <- profile_prevalence(prof, "TCGA")
res <- data.frame(
  item = c("cohort_n", "profile_n", "profile_pct", "tp", "c1_n", "sens", "spec", "ppv",
           "auc", "fisher_p", "ds_kyn_n", "ds_kyn_rho", "ds_kyn_p", "c1_prop_high",
           "c1_prop_low", "c1_fisher_p", "tide_wilcox_p"),
  value = c(prev$n_tnbc, prev$profile_n, prev$profile_pct, tp, tp + fn, sens, spec, ppv,
            auc_low, ft$p.value, nrow(d), unname(ct$estimate), ct$p.value, p_high,
            p_low, f1$p.value, wt$p.value),
  stringsAsFactors = FALSE
)
write.csv(res, file.path(dirs$results, "47_unified_cd8_results.csv"), row.names = FALSE)
writeLines(c(
  paste0("Locked definition: ", PROFILE_DEFINITION_VERSION,
         "; z < 0 denotes below the within-TNBC mean."),
  sprintf(paste0("The profile was present in %d/%d TCGA TNBC tumors (%.1f%%) and captured %d/%d C1 tumors ",
                 "(sensitivity %.1f%%, specificity %.1f%%, PPV %.1f%%, AUC %.3f; Fisher p = %.3g)."),
          prev$profile_n, prev$n_tnbc, prev$profile_pct, tp, tp + fn, 100 * sens,
          100 * spec, 100 * ppv, auc_low, ft$p.value),
  sprintf(paste0("Within profile-positive tumors (n = %d), downstream-node expression correlated with Kyn scores ",
                 "(Spearman rho = %.3f, p = %.3g); C1 proportions in downstream-low versus downstream-high groups ",
                 "were %.1f%% versus %.1f%% (Fisher p = %.3g), and the TIDE comparison gave Wilcoxon p = %.3g."),
          nrow(d), unname(ct$estimate), ct$p.value, 100 * p_low, 100 * p_high,
          f1$p.value, wt$p.value)
), file.path(dirs$results, "47_unified_cd8_sentences.txt"))
print(prev)
print(res)
message("47 done; all values were regenerated under ", PROFILE_DEFINITION_VERSION)
