# 40_gse25066_validation.R —— GSE25066 统一 profile 的 pCR 与 DRFS 分析
# CD8A/CD8B/IDO1 在全部 TNBC 内分别 z 标准化；不借用 T_cell 通路评分。
source("R/00_config.R")
source("R/00_cd8_ido1_profile.R")
source("R/00_geo_download.R")
suppressPackageStartupMessages({ library(survival); library(survminer) })

# ---- 0. 全仓库定位已有文件；找不到时从 GEO 下载 ----
f_expr <- geo_find_existing(c("GSE25066_series_matrix.txt.gz", "GSE25066_series_matrix.txt"))
if (is.na(f_expr)) f_expr <- geo_find_or_download(
  "GSE25066_series_matrix.txt.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25066/matrix/GSE25066_series_matrix.txt.gz")
f_ann <- geo_find_existing(c("GPL96-57554.txt", "GPL96.annot.gz"))
if (is.na(f_ann)) f_ann <- geo_find_or_download(
  "GPL96.annot.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz")

# ---- 1. 读 series matrix（兼容 .txt 与 .txt.gz）----
lines <- geo_read_lines(f_expr)
lines <- gsub("\r$", "", lines)   # 关键修复：剥掉 Windows 换行符（行尾隐藏的 \r 会摧毁引号解析）
tb <- which(lines == "!series_matrix_table_begin")
te <- which(lines == "!series_matrix_table_end")
stopifnot(length(tb) == 1, length(te) == 1)
tbl <- lines[(tb+1):(te-1)]
con2 <- textConnection(tbl)
m <- read.table(con2, sep = "\t", quote = "\"", comment.char = "", fill = TRUE,
                na.strings = c("", "NA"), stringsAsFactors = FALSE)
close(con2)
probe_ids <- as.character(m[[1]])
if (probe_ids[1] %in% c("ID_REF", "ID")) {   # 先移除表头，再转换数值，避免 coercion 警告
  m <- m[-1, , drop = FALSE]; probe_ids <- probe_ids[-1]
}
mat <- as.matrix(m[, -1, drop = FALSE]); storage.mode(mat) <- "numeric"
rownames(mat) <- probe_ids
gsm_line <- grep("^!Sample_geo_accession", lines, value = TRUE)
colnames(mat) <- sub('^"|"$', '', strsplit(gsm_line, "\t")[[1]][-1])
message("表达矩阵: ", nrow(mat), " 探针 x ", ncol(mat), " 样本")

# ---- 2. 临床特征：逐样本按字段名读取，不能按 characteristic 行位置对齐 ----
# GSE25066 contains three different characteristic-row layouts. Row-wise alignment
# can place RCB classes or follow-up times into the pCR/DRFS columns.
ch_lines <- lines[grep("^!Sample_characteristics_ch1", lines)]
ch_list <- lapply(ch_lines, function(l) {
  x <- strsplit(sub("^!Sample_characteristics_ch1[ \t]+", "", l), "\t", fixed = TRUE)[[1]]
  gsub('^"|"$', "", x)
})
clin <- vector("list", ncol(mat))
for (j in seq_len(ncol(mat))) {
  kv <- list()
  vals <- vapply(ch_list, function(x) if (length(x) >= j) x[j] else NA_character_, character(1))
  for (v in vals) {
    if (is.na(v) || !nzchar(v)) next
    s <- strsplit(v, ": ", fixed = TRUE)[[1]]
    if (length(s) >= 2L) {
      kv[[tolower(trimws(s[1]))]] <- trimws(paste(s[-1], collapse = ": "))
    }
  }
  clin[[j]] <- kv
}
names(clin) <- colnames(mat)
get_clin40 <- function(key) {
  vapply(clin, function(x) if (!is.null(x[[key]])) as.character(x[[key]]) else NA_character_, character(1))
}
f_er <- "er_status_ihc"; f_pr <- "pr_status_ihc"; f_her <- "her2_status"
f_pcr <- "pathologic_response_pcr_rd"
f_ev <- "drfs_1_event_0_censored"; f_tm <- "drfs_even_time_years"
ch_df <- data.frame(
  er_status_ihc = get_clin40(f_er), pr_status_ihc = get_clin40(f_pr),
  her2_status = get_clin40(f_her), pathologic_response_pcr_rd = get_clin40(f_pcr),
  drfs_1_event_0_censored = get_clin40(f_ev), drfs_even_time_years = get_clin40(f_tm),
  row.names = colnames(mat), check.names = FALSE, stringsAsFactors = FALSE
)
message("Clinical fields locked to per-sample keys: ", paste(c(f_er, f_pr, f_her, f_pcr, f_ev, f_tm), collapse = ", "))
for (ff in c(f_er, f_pr, f_her, f_pcr, f_ev)) print(table(ch_df[[ff]], useNA = "ifany"))

# ---- 3. 探针 → 基因 ----
ann_full <- geo_read_annotation(f_ann)
gcol <- grep("Gene Symbol|GENE_SYMBOL", colnames(ann_full), ignore.case = TRUE, value = TRUE)[1]
pcol <- grep("^(ID|ID_REF)$", colnames(ann_full), value = TRUE)[1]
ecol <- grep("^ENTREZ_GENE_ID$", colnames(ann_full), ignore.case = TRUE, value = TRUE)[1]
if (any(is.na(c(gcol, pcol)))) stop("GPL96 annotation ID/Gene Symbol columns not found.")
ann <- ann_full[ann_full[[pcol]] %in% rownames(mat), c(pcol, gcol)]
colnames(ann) <- c("probe", "symbol")
ann$symbol <- toupper(trimws(vapply(
  strsplit(as.character(ann$symbol), "\\s*///\\s*"), `[`, character(1), 1)))
# Independent audit of the three required genes using the first Entrez Gene ID.
# This only restores required-gene symbol mappings; it does not alter other genes.
if (!is.na(ecol)) {
  ent <- as.character(ann_full[[ecol]][match(ann$probe, ann_full[[pcol]])])
  ent_first <- trimws(vapply(strsplit(ent, "\\s*///\\s*"), `[`, character(1), 1))
  required_entrez <- c(CD8A = "925", CD8B = "926", IDO1 = "3620")
  for (g in names(required_entrez)) {
    ann$symbol[!is.na(ent_first) & ent_first == required_entrez[[g]]] <- g
  }
}
ann <- ann[!is.na(ann$symbol) & nzchar(ann$symbol), , drop = FALSE]
message("Profile-gene probe audit:")
print(ann[ann$symbol %in% PROFILE_REQUIRED_GENES, , drop = FALSE])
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
# GPL96 required-gene mappings independently verified against the official GEO table.
# Bypass any incomplete third-party/legacy annotation subset for these three genes only.
required_gpl96_probes <- list(
  CD8A = "205758_at",
  CD8B = c("207979_s_at", "215332_s_at"),
  IDO1 = "210029_at"
)
direct_required <- lapply(names(required_gpl96_probes), function(g) {
  probes <- required_gpl96_probes[[g]]
  present <- probes[probes %in% rownames(mat)]
  if (!length(present)) stop("GSE25066 raw matrix lacks verified GPL96 probe(s) for ", g)
  score <- rowMeans(mat[present, , drop = FALSE], na.rm = TRUE)
  if (!any(is.finite(score))) stop("No finite expression values for ", g)
  score[!is.finite(score)] <- -Inf
  chosen <- present[which.max(score)]
  message("GPL96 required-gene mapping: ", g, " <- ", chosen)
  out <- mat[chosen, , drop = FALSE]
  rownames(out) <- g
  out
})
direct_required <- do.call(rbind, direct_required)
e <- e[!rownames(e) %in% rownames(direct_required), , drop = FALSE]
e <- rbind(e, direct_required)
missing_profile_genes <- setdiff(PROFILE_REQUIRED_GENES, rownames(e))
if (length(missing_profile_genes)) {
  stop("GSE25066 collapsed matrix is missing: ", paste(missing_profile_genes, collapse = ", "))
}
message("基因矩阵: ", nrow(e), " x ", ncol(e), " | IDO1 在矩阵: ", "IDO1" %in% rownames(e))

# ---- 4. 圈 TNBC ----
auto_neg <- function(x){
  x <- tolower(as.character(x))
  x <- gsub('"$', '', x)                      # 清残留引号
  ifelse(x %in% c("n", "neg", "negative", "0", "-", "-1") | grepl("neg", x), TRUE,
  ifelse(x %in% c("p", "pos", "positive", "1", "+") | grepl("pos", x), FALSE, NA))
}
if (any(is.na(c(f_er, f_pr, f_her)))) stop("ER/PR/HER2 字段必须全部明确，不能用缺失 HER2 代替 TNBC。")
er_n  <- auto_neg(ch_df[[f_er]]); pr_n <- auto_neg(ch_df[[f_pr]])
her_n <- auto_neg(ch_df[[f_her]])
message("er 取值: "); print(table(ch_df[[f_er]], useNA = "ifany"))
message("pr 取值: "); print(table(ch_df[[f_pr]], useNA = "ifany"))
message("her2 取值: "); print(table(ch_df[[f_her]], useNA = "ifany"))
sel  <- which(er_n == TRUE & pr_n == TRUE & her_n == TRUE)  # 三者均须明确为阴性
mids <- colnames(e)[sel]
message("er 判定 NA 数: ", sum(is.na(er_n)), " | pr NA 数: ", sum(is.na(pr_n)))
message("TNBC 样本数: ", length(mids), " / ", ncol(e))
if (length(mids) == 0) stop("TNBC 过滤后样本数为 0——把 er/pr/her2 的 table() 输出发我")
e <- e[, mids]; ch_df <- ch_df[mids, ]

# ---- 5. 统一 CD8A/CD8B + IDO1 profile（全部 TNBC 为标准化分母）----
prof <- make_cd8_ido1_profile(e, colnames(e), "GSE25066")
trap <- prof$profile
message("profile-positive: ", sum(trap, na.rm = TRUE), " / ", sum(!is.na(trap)),
        " (", round(100 * mean(trap, na.rm = TRUE), 1), "%)")
write.csv(profile_prevalence(prof, "GSE25066"),
          "results/40_gse25066_profile_prevalence.csv", row.names = FALSE)

# ---- 7. pCR ----
pcr <- tolower(ch_df[[f_pcr]])
pcr_bin <- ifelse(pcr %in% c("pcr", "pos", "positive", "1", "yes", "y"), "pCR",
           ifelse(pcr %in% c("rd", "neg", "negative", "0", "no", "n", "residual"), "RD", NA))
keep_p <- !is.na(pcr_bin) & !is.na(trap)
# Independent denominator audit from the official per-sample GEO records:
# 178 TNBC; 170 with pCR/RD (57 pCR, 113 RD), and 8 with NA.
if (length(trap) != 178L || sum(keep_p) != 170L ||
    sum(pcr_bin[keep_p] == "pCR") != 57L || sum(pcr_bin[keep_p] == "RD") != 113L) {
  print(table(pcr, useNA = "ifany")); print(table(pcr_bin, useNA = "ifany"))
  stop("GSE25066 pCR denominator audit failed; no pCR result was produced.")
}
message("pCR 可用样本: ", sum(keep_p), " | 取值分布: "); print(table(pcr, useNA = "ifany"))
tb <- table(factor(trap[keep_p], levels = c(FALSE, TRUE)),
            factor(pcr_bin[keep_p], levels = c("RD", "pCR")))
print(addmargins(tb))
fp <- fisher.test(tb)
cat(sprintf("pCR Fisher: p = %.4f, OR = %.2f (95%%CI %.2f-%.2f)\n",
            fp$p.value, unname(fp$estimate), fp$conf.int[1], fp$conf.int[2]))

# ---- 8. DRFS ----
message("drfs event 取值: "); print(table(ch_df[[f_ev]], useNA = "ifany"))
ev <- tolower(ch_df[[f_ev]])
ev_bin <- ifelse(ev %in% c("1","yes","y","recurrence","event","true","relapse","distant"), 1,
          ifelse(ev %in% c("0","no","n","none","censor","censored","false",
                           "disease-free","disease free","no recurrence"), 0, NA))
tm <- suppressWarnings(as.numeric(ch_df[[f_tm]]))
keep <- !is.na(ev_bin) & !is.na(tm) & tm > 0 & !is.na(trap)
# Official per-sample records give 178 TNBC with valid DRFS and 64 events.
if (sum(keep) != 178L || sum(ev_bin[keep]) != 64L) {
  print(table(ev, useNA = "ifany")); print(table(ev_bin, useNA = "ifany"))
  stop("GSE25066 DRFS denominator audit failed; no survival result was produced.")
}
message("DRFS 可用样本: ", sum(keep))
fit <- survdiff(Surv(tm[keep], ev_bin[keep]) ~ trap[keep])
lp <- 1 - pchisq(fit$chisq, 1)
cox <- coxph(Surv(tm[keep], ev_bin[keep]) ~ trap[keep])
hr <- exp(coef(cox)); ci <- exp(confint(cox))
cat(sprintf("DRFS log-rank p = %.5f | HR = %.2f (95%%CI %.2f-%.2f)\n", lp, hr, ci[1], ci[2]))

# ---- 9. 图 + 输出 ----
dd <- data.frame(tm = tm[keep], ev = ev_bin[keep],
                 trap = factor(trap[keep], levels = c(TRUE, FALSE),
                               labels = c("CD8-low/IDO1-low", "Others")))
km <- survfit(Surv(tm, ev) ~ trap, data = dd)
g <- ggsurvplot(km, data = dd, pval = TRUE, risk.table = TRUE,
                title = "GSE25066 TNBC: trap-like profile vs others",
                legend.title = "", palette = c("#E41A1C", "#377EB8"))
ggsave("results/40_gse25066_KM.png", print(g), width = 7, height = 6)
write.csv(data.frame(sample = prof$sample, CD8_score = prof$CD8_score, IDO1_z = prof$IDO1_z,
                     profile = prof$profile, trap = prof$profile, pcr = pcr_bin,
                     drfs_event = ev_bin, drfs_time = tm,
                     profile_definition = prof$profile_definition),
          "results/40_gse25066_trap_assignment.csv", row.names = FALSE)
summary40 <- data.frame(
  test = c("tnbc_n", "trap_n", "trap_pct", "pCR_n", "pCR_profile_n", "pCR_fisher",
           "DRFS_n", "DRFS_events", "DRFS_logrank", "DRFS_HR", "DRFS_HR_lo", "DRFS_HR_hi"),
  value = c(sum(!is.na(trap)), sum(trap, na.rm = TRUE), 100 * mean(trap, na.rm = TRUE),
            sum(keep_p), sum(trap[keep_p], na.rm = TRUE), fp$p.value,
            sum(keep), sum(ev_bin[keep]), lp, hr, ci[1], ci[2]))
write.csv(summary40, "results/40_gse25066_summary.csv", row.names = FALSE)
print(summary40)
message("40 done under ", PROFILE_DEFINITION_VERSION)
