# 36_gse21653_decomposition.R —— GSE21653 统一 profile 与预后成分分解
# CD8A/CD8B/IDO1 在全部 TNBC 内分别 z 标准化；z < 0 表示低于 TNBC 均值。
# 产出: Figure_S11 三面板 KM + 逐患者数据 + 36_gse21653_decomposition_summary.csv
# 依赖: survival, survminer, ggplot2, patchwork
source("R/00_config.R")
source("R/00_cd8_ido1_profile.R")
source("R/00_geo_download.R")
suppressPackageStartupMessages({ library(survival); library(survminer)
  library(ggplot2); library(patchwork) })

f_expr <- geo_find_existing(c("GSE21653_series_matrix.txt.gz", "GSE21653_series_matrix.txt"))
if (is.na(f_expr)) f_expr <- geo_find_or_download(
  "GSE21653_series_matrix.txt.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE21nnn/GSE21653/matrix/GSE21653_series_matrix.txt.gz")
f_ann <- geo_find_existing(c("GPL570.annot.gz", "GPL570-55999.txt", "GPL570.annot", "GPL570.txt"))
if (is.na(f_ann)) f_ann <- geo_find_or_download(
  "GPL570.annot.gz",
  "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz")

# ---- 1. 读矩阵（兼容 .txt 与 .txt.gz）----
lines <- geo_read_lines(f_expr)
lines <- gsub("\r$", "", lines)
tb <- which(lines == "!series_matrix_table_begin"); te <- which(lines == "!series_matrix_table_end")
stopifnot(length(tb) == 1L, length(te) == 1L)
tbl <- lines[(tb+1):(te-1)]
first <- gsub('^"|"$', "", strsplit(tbl[1], "\t")[[1]])
if (first[1] %in% c("ID_REF","ID") || grepl("^GSM", first[2])) tbl <- tbl[-1]
con2 <- textConnection(tbl)
m <- read.table(con2, sep = "\t", quote = "\"", comment.char = "", fill = TRUE,
                na.strings = c("","NA"), stringsAsFactors = FALSE)
close(con2)
probe_ids <- as.character(m[[1]]); mat <- as.matrix(m[, -1]); storage.mode(mat) <- "numeric"
rownames(mat) <- probe_ids
colnames(mat) <- sub('^"|"$', '', strsplit(grep("^!Sample_geo_accession", lines, value = TRUE), "\t")[[1]][-1])

# ---- 2. 临床特征（逐样本字典法）----
ch_lines <- lines[grep("^!Sample_characteristics_ch1", lines)]
ch_list <- lapply(ch_lines, function(l)
  sub('^"|"$', '', strsplit(sub('^!Sample_characteristics_ch1[ \t]+"|"[ \t]*$', '', l), "\t")[[1]]))
n <- ncol(mat); clin <- vector("list", n)
for (j in seq_len(n)) {
  kv <- list()
  for (v in sapply(ch_list, `[`, j)) {
    if (is.na(v) || v == "") next
    s <- strsplit(v, ": ", fixed = TRUE)[[1]]
    if (length(s) >= 2) kv[[s[1]]] <- paste(s[-1], collapse = ": ") else kv[["misc"]] <- v
  }
  clin[[j]] <- kv
}
names(clin) <- colnames(mat)
getv <- function(k) vapply(clin, function(x) if (!is.null(x[[k]])) x[[k]] else NA_character_, character(1))
clean <- function(x) gsub('^[ \t]+|[ \t]+$|\"', '', x)
er  <- clean(getv("er ihc")); pr <- clean(getv("pr ihc")); her <- clean(getv("erbb2"))
negv <- function(x){ x <- tolower(x)
  ifelse(x %in% c("0","neg","negative","n","-","no"), "0",
  ifelse(x %in% c("1","pos","positive","p","+","yes"), "1", x)) }
er <- negv(er); pr <- negv(pr); her <- negv(her)
dtime <- suppressWarnings(as.numeric(clean(getv("dfs time (months)"))))
devt  <- suppressWarnings(as.numeric(clean(getv("dfs evt"))))
message("er 取值: "); print(table(er, useNA = "ifany"))
message("pr 取值: "); print(table(pr, useNA = "ifany"))
message("her 取值: "); print(table(her, useNA = "ifany"))

# ---- 3. 探针 -> 基因 ----
ann <- geo_read_annotation(f_ann)
gcol <- grep("Gene Symbol|GENE_SYMBOL", colnames(ann), ignore.case = TRUE, value = TRUE)[1]
pcol <- grep("^(ID|ID_REF)$", colnames(ann), value = TRUE)[1]
if (any(is.na(c(gcol, pcol)))) stop("GPL570 annotation ID/Gene Symbol columns not found.")
ann <- ann[ann[[pcol]] %in% rownames(mat), c(pcol, gcol)]
colnames(ann) <- c("probe","symbol")
ann <- ann[!is.na(ann$symbol) & ann$symbol != "", ]
ann$symbol <- toupper(trimws(vapply(
  strsplit(as.character(ann$symbol), "\\s*///\\s*"), `[`, character(1), 1)))
ann <- ann[!is.na(ann$symbol) & nzchar(ann$symbol), , drop = FALSE]
em <- rowMeans(mat, na.rm = TRUE)
best <- tapply(seq_len(nrow(ann)), ann$symbol, function(ii) ann$probe[ii][which.max(em[ann$probe[ii]])])
e <- mat[unlist(best), , drop = FALSE]; rownames(e) <- names(best)
message("基因矩阵: ", nrow(e), " x ", ncol(e))

# ---- 4. TNBC 内统一 profile；先锁定分母，再做生存完整病例筛选 ----
mids <- colnames(e)[!is.na(er) & !is.na(pr) & !is.na(her) & er == "0" & pr == "0" & her == "0"]
stopifnot(length(mids) > 0)
prof <- make_cd8_ido1_profile(e, mids, "GSE21653")
d <- data.frame(gsm = prof$sample,
                t = dtime[match(prof$sample, names(clin))] / 12,
                e = devt[match(prof$sample, names(clin))],
                CD8_score = prof$CD8_score, IDO1_z = prof$IDO1_z,
                profile = prof$profile, profile_definition = prof$profile_definition,
                stringsAsFactors = FALSE)
write.csv(profile_prevalence(prof, "GSE21653"),
          "results/36_gse21653_profile_prevalence.csv", row.names = FALSE)
d <- d[!is.na(d$t) & !is.na(d$e) & d$t > 0 & !is.na(d$profile), ]
# Aliases retained only for compatibility with existing downstream figure code.
d$tscore <- d$CD8_score; d$ido1z <- d$IDO1_z
d$cd8low <- d$CD8_score < 0; d$ido1low <- d$IDO1_z < 0; d$trap <- d$profile
message(sprintf("survival n=%d, events=%d | profile=%d, CD8low=%d, IDO1low=%d",
                nrow(d), sum(d$e), sum(d$profile), sum(d$cd8low), sum(d$ido1low)))
write.csv(d, "results/36_gse21653_perpatient.csv", row.names = FALSE)

# ---- 5. log-rank + Cox + 增量 LRT ----
lr <- list(); cx <- list()
for (g in c("cd8low","ido1low","trap")) {
  sd <- survdiff(Surv(t, e) ~ d[[g]], data = d)
  lr[[g]] <- 1 - pchisq(sd$chisq, 1)
  cx[[g]] <- coxph(Surv(t, e) ~ d[[g]], data = d)
}
c2 <- coxph(Surv(t, e) ~ cd8low + ido1low, data = d)
inc <- anova(c2, cx$cd8low)
cat(sprintf("CD8low HR=%.2f p=%.2e | IDO1low HR=%.2f p=%.2e | trap HR=%.2f p=%.2e | IDO1增量LRT p=%.3f\n",
            exp(coef(cx$cd8low))[1], lr$cd8low, exp(coef(cx$ido1low))[1], lr$ido1low,
            exp(coef(cx$trap))[1], lr$trap, inc$`Pr(>|Chi|)`[2]))

# ---- 6. 三面板 KM（Figure S11）----
mk <- function(g, title){
  fit <- survfit(Surv(t, e) ~ d[[g]], data = d)
  ggsurvplot(fit, data = d, pval = TRUE, risk.table = FALSE, legend.title = "",
             palette = c("#377EB8","#E41A1C"),
             legend.labs = c("Others", gsub("low","-low",title)),
             title = title, xlab = "Time (years)", ylab = "Disease-free survival")$plot
}
g <- (mk("cd8low","CD8-low alone") | mk("ido1low","IDO1-low alone") | mk("trap","Joint profile")) +
     plot_annotation(title = sprintf("GSE21653 TNBC (n=%d, %d events): prognostic decomposition", nrow(d), sum(d$e)))
ggsave("results/36_gse21653_decomposition.png", g, width = 14, height = 5, dpi = 300)

summary36 <- data.frame(test = names(lr), logrank_p = unlist(lr),
                        HR = sapply(cx, function(x) unname(exp(coef(x))[1])),
                        HR_lo = sapply(cx, function(x) unname(exp(confint(x))[1, 1])),
                        HR_hi = sapply(cx, function(x) unname(exp(confint(x))[1, 2])),
                        n = nrow(d), events = sum(d$e), profile_n = sum(d$profile),
                        profile_definition = PROFILE_DEFINITION_VERSION,
                        stringsAsFactors = FALSE)
write.csv(summary36, "results/36_gse21653_decomposition_summary.csv", row.names = FALSE)
message("36 done under ", PROFILE_DEFINITION_VERSION)
