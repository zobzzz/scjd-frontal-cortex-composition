options(timeout = 3600, stringsAsFactors = FALSE, warn = 1)
if (length(ls(globalenv())))
  stop("the R session is not empty (", length(ls(globalenv())), " objects, e.g. from a restored .RData); ",
       "restart R without restoring the workspace and run analysis.R again", call. = FALSE)

root <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  fr <- sys.frames()
  if (length(f)) dirname(normalizePath(f))
  else if (length(fr) && !is.null(fr[[1]]$ofile)) dirname(normalizePath(fr[[1]]$ofile))
  else getwd()
})
setwd(root)
for (d in c("data", "results", "figures")) dir.create(d, showWarnings = FALSE)

lock_file <- file.path(root, "renv.lock")
if (!file.exists(lock_file))
  stop("renv.lock must be in the same folder as analysis.R (", root, ")", call. = FALSE)
lock_txt <- paste(readLines(lock_file, warn = FALSE), collapse = "\n")
lock_value <- function(x) sub('(?s)^.*"([^"]+)"$', "\\1", x, perl = TRUE)
lock_match <- function(pattern) regmatches(lock_txt, gregexpr(pattern, lock_txt, perl = TRUE))[[1]]
lock_r <- lock_value(lock_match('"R": \\{\\s*"Version": "[^"]+"')[1])
lock_cran <- lock_value(lock_match('"Name": "CRAN",\\s*"URL": "[^"]+"')[1])
lock_hits <- lock_match('"Package": "[^"]+",\\s*"Version": "[^"]+"')
lock_pkgs <- setNames(lock_value(lock_hits), sub('(?s)^"Package": "([^"]+)".*$', "\\1", lock_hits, perl = TRUE))
r_minor <- function(v) sub("^([0-9]+\\.[0-9]+).*$", "\\1", as.character(v))
if (r_minor(lock_r) != r_minor(getRversion()))
  stop("R ", r_minor(lock_r), ".x is required (renv.lock was made with R ", lock_r, "); this is R ",
       getRversion(), call. = FALSE)
if (getRversion() != lock_r)
  warning("renv.lock was made with R ", lock_r, "; this is R ", getRversion(), call. = FALSE)

renv_boot <- file.path(root, "renv", "bootstrap")
if (!requireNamespace("renv", lib.loc = c(renv_boot, .libPaths()), quietly = TRUE)) {
  dir.create(renv_boot, recursive = TRUE, showWarnings = FALSE)
  install.packages("renv", lib = renv_boot, repos = lock_cran)
  loadNamespace("renv", lib.loc = renv_boot)
}
lib <- renv::paths$library(project = root)
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(lib)
pkg_version <- function(p) if (p %in% loadedNamespaces()) getNamespaceVersion(p)[[1]] else
  tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_)
pkg_wanted <- lock_pkgs[names(lock_pkgs) != "renv"]
pkg_off <- function() names(pkg_wanted)[vapply(names(pkg_wanted), function(p) {
  v <- pkg_version(p); is.na(v) || package_version(v) != package_version(pkg_wanted[[p]])
}, logical(1))]
if (length(pkg_off())) renv::restore(project = root, library = lib, lockfile = lock_file, prompt = FALSE)
off <- pkg_off()
if (length(off))
  stop("package versions differ from renv.lock (restart R if they were already loaded): ",
       paste0(off, " ", vapply(off, pkg_version, ""), " instead of ", pkg_wanted[off], collapse = "; "),
       call. = FALSE)

suppressPackageStartupMessages({
  library(limma); library(DESeq2); library(GEOquery); library(org.Hs.eg.db); library(BRETIGEA)
  library(dtangle); library(data.table); library(clusterProfiler); library(fgsea); library(msigdbr)
  library(openxlsx); library(ggplot2); library(patchwork); library(ggrepel)
})

hm <-if (packageVersion("msigdbr") < "10.0.0") {
  msigdbr(species = "Homo sapiens", category = "H")
} else tryCatch(msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) {
  message("msigdbr could not load the gene sets (", conditionMessage(e), "); installing msigdbdf")
  install.packages("msigdbdf", repos = c("https://igordot.r-universe.dev", getOption("repos")))
  if (!requireNamespace("msigdbdf", quietly = TRUE))
    remotes::install_github("igordot/msigdbdf", upgrade = "never")
  msigdbr(species = "Homo sapiens", collection = "H")
})
hm_sets <- split(as.character(hm[[intersect(c("ncbi_gene", "entrez_gene"), colnames(hm))[1]]]), hm$gs_name)
stopifnot(length(hm_sets) == 50)

seed <- 2026
n_perm <- 300
adj_markers <- list(main = c("neu", "ast", "mic"), neuron = "neu", all = c("neu", "ast", "mic", "oli"))
adj_deconv <- list(main = c("neu", "ast", "mic"), neuron = "neu")

out <- function(x, name) write.csv(x, file.path("results", name), row.names = FALSE)
geo_matrix <- function(gse, gpl = FALSE, dir = "data") {
  args <- list(gse, GSEMatrix = TRUE, getGPL = gpl, destdir = dir)
  if ("returnType" %in% names(formals(getGEO))) args$returnType <- "ExpressionSet"
  do.call(getGEO, args)
}
geo_supp <- function(gse, pattern) {
  f <- list.files(file.path("data", gse), pattern = pattern, full.names = TRUE)
  if (!length(f)) {
    getGEOSuppFiles(gse, baseDir = "data", filter_regex = pattern)
    f <- list.files(file.path("data", gse), pattern = pattern, full.names = TRUE)
  }
  f[1]
}
untar_once <- function(tar, dir) { if (!dir.exists(dir)) untar(tar, exdir = dir); dir }
ent2sym <- function(x) {
  x <- as.character(x); s <- rep(NA_character_, length(x)); ok <- !is.na(x) & x != ""
  if (any(ok)) s[ok] <- unname(mapIds(org.Hs.eg.db, x[ok], "SYMBOL", "ENTREZID", multiVals = "first"))
  s
}
to_symbol <- function(x) {
  s <- ent2sym(rownames(x)); ok <- !is.na(s) & !duplicated(s)
  x <- x[ok, , drop = FALSE]; rownames(x) <- s[ok]; x
}
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

e1 <- geo_matrix("GSE124571", gpl = TRUE)[[1]]
p1 <- pData(e1); f1 <- fData(e1)
keep <- p1$geo_accession != "GSM3536990"
x1 <- log2(exprs(e1)[, keep])
grp_a <- factor(ifelse(p1$`condition:ch1`[keep] == "Control", "Control", "sCJD"),
                levels = c("Control", "sCJD"))
ent <- as.character(f1[rownames(x1), "Entrez_Gene_ID"])
ok <- !is.na(ent) & ent != ""
x1 <- x1[ok, ]; ent <- ent[ok]
o <- order(-rowMeans(x1))
ex_a <- x1[o, ][!duplicated(ent[o]), ]
rownames(ex_a) <- ent[o][!duplicated(ent[o])]

ph_b <- pData(geo_matrix("GSE214373")[[1]])
cts <- read.csv(gzfile(geo_supp("GSE214373", "raw_counts")), row.names = 1, check.names = FALSE)
ens <- sub("\\..*$", "", rownames(cts))
cts <- as.matrix(cts[!duplicated(ens), ]); rownames(cts) <- ens[!duplicated(ens)]
idx_b <- match(colnames(cts), sub("_.*$", "", trimws(ph_b$title)))
stopifnot(!anyNA(idx_b))
grp_b <- factor(ifelse(ph_b$`condition:ch1`[idx_b] == "sCJD", "sCJD", "Control"),
                levels = c("Control", "sCJD"))
sex_b <- as.numeric(grepl("^m", tolower(ph_b$`Sex:ch1`[idx_b])))
cts <- cts[rowSums(cts >= 10) >= 5, ]
ens2ent <- mapIds(org.Hs.eg.db, rownames(cts), "ENTREZID", "ENSEMBL", multiVals = "first")

z_from_p <- function(p, s) sign(s) * qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE)
muffle_outliers <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("many outliers", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
failed <- function(what) function(e) {
  warning(what, " failed: ", conditionMessage(e), call. = FALSE); NULL
}
de_array <- function(ex, grp, cov = NULL) {
  d <- data.frame(grp = grp)
  if (!is.null(cov)) d <- cbind(d, as.data.frame(cov))
  tt <- topTable(eBayes(lmFit(ex, model.matrix(~ ., d)), trend = TRUE), coef = "grpsCJD",
                 number = Inf, sort.by = "none")
  data.frame(entrez = rownames(ex), lfc = tt$logFC, stat = tt$t, p = tt$P.Value,
             padj = tt$adj.P.Val, mean = tt$AveExpr)
}
de_seq <- function(cts, grp, cov = NULL, full = FALSE) {
  d <- data.frame(grp = grp, row.names = colnames(cts))
  if (!is.null(cov)) d <- cbind(d, scale(as.matrix(cov)))
  f <- as.formula(paste("~", paste(c(colnames(cov), "grp"), collapse = " + ")))
  dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, d, f), quiet = TRUE))
  r <- results(dds, name = "grp_sCJD_vs_Control")
  res <- data.frame(ensembl = rownames(r), entrez = unname(ens2ent[rownames(r)]),
                    lfc = r$log2FoldChange, stat = r$stat, p = r$pvalue, padj = r$padj,
                    mean = r$baseMean)
  if (full) return(res)
  res <- res[!is.na(res$entrez) & !is.na(res$p), ]
  res <- res[order(-res$mean), ]
  res[!duplicated(res$entrez), ]
}
meta_z <- function(a, b, na, nb) {
  m <- merge(a, b, by = "entrez", suffixes = c("_A", "_B"))
  wa <- sqrt(na); wb <- sqrt(nb)
  m$zA <- z_from_p(m$p_A, m$stat_A); m$zB <- z_from_p(m$p_B, m$stat_B)
  m$z_meta <- (wa * m$zA + wb * m$zB) / sqrt(wa^2 + wb^2)
  m$p_meta <- 2 * pnorm(-abs(m$z_meta))
  m$fdr_meta <- p.adjust(m$p_meta, "BH")
  m$concordant <- sign(m$zA) == sign(m$zB)
  m$repro <- m$fdr_meta < 0.05 & m$concordant & m$p_A < 0.05 & m$p_B < 0.05
  m
}
run_meta <- function(ex_a, grp_a, cts, grp_b, cov_a = NULL, cov_b = NULL)
  meta_z(de_array(ex_a, grp_a, cov_a), de_seq(cts, grp_b, cov_b), ncol(ex_a), ncol(cts))
adjusted <- function(cov_a, cov_b) {
  ma <- run_meta(ex_a, grp_a, cts, grp_b, cov_a, cov_b)
  ma <- ma[, c("entrez", "lfc_A", "p_A", "lfc_B", "p_B", "z_meta", "p_meta")]
  colnames(ma)[-1] <- paste0(colnames(ma)[-1], "_adj")
  x <- merge(m[m$repro, c("entrez", "symbol", "lfc_A", "lfc_B", "z_meta")], ma, by = "entrez")
  x$fdr_adj <- p.adjust(x$p_meta_adj, "BH")
  x$same_direction <- sign(x$lfc_A_adj) == sign(x$lfc_A) & sign(x$lfc_B_adj) == sign(x$lfc_B)
  x$nominal <- x$same_direction & x$p_A_adj < 0.05 & x$p_B_adj < 0.05
  x$fdr <- x$same_direction & x$fdr_adj < 0.05 & sign(x$z_meta_adj) == sign(x$z_meta)
  x
}
adj_summary <- function(res, sets) do.call(rbind, lapply(names(res), function(k) data.frame(
  adjustment = k, covariates = paste(sets[[k]], collapse = "+"), n_repro = nrow(res[[k]]),
  retained_nominal = sum(res[[k]]$nominal), retained_fdr = sum(res[[k]]$fdr))))

de_a <- de_array(ex_a, grp_a)
de_b_full <- de_seq(cts, grp_b, full = TRUE)
de_b <- de_seq(cts, grp_b)
m <- meta_z(de_a, de_b, ncol(ex_a), ncol(cts))
m$symbol <- ent2sym(m$entrez)
R <- m$entrez[m$repro]

sym_a <- ent2sym(de_a$entrez)
tab_a <- data.frame(gene = make.unique(ifelse(is.na(sym_a), de_a$entrez, sym_a)), entrez = de_a$entrez,
                    logFC = de_a$lfc, t = de_a$stat, P.Value = de_a$p, adj.P.Val = de_a$padj)
tab_b <- data.frame(ensembl = de_b_full$ensembl, entrez = de_b_full$entrez,
                    symbol = ent2sym(de_b_full$entrez), log2FoldChange = de_b_full$lfc,
                    stat = de_b_full$stat, pvalue = de_b_full$p, padj = de_b_full$padj,
                    baseMean = de_b_full$mean)
tab_m <- with(m, data.frame(entrez, symbol, logFC = lfc_A, t = stat_A, P.Value = p_A,
                            log2FoldChange = lfc_B, stat = stat_B, pvalue = p_B,
                            zA, zB, z_meta, p_meta, fdr_meta, concordant, repro))
out(tab_a, "de_GSE124571.csv"); out(tab_b, "de_GSE214373.csv"); out(tab_m, "meta_analysis.csv")

perm_file <- file.path("results", "permutations.csv")
md5_text <- function(x) {
  f <- tempfile(); on.exit(unlink(f))
  writeBin(charToRaw(paste(x, collapse = "\n")), f)
  unname(tools::md5sum(f))
}
perm_inputs <- sort(list.files("data", pattern = paste0("^(GSE124571|GSE214373|", annotation(e1), ")"),
                               recursive = TRUE, full.names = TRUE), method = "radix")
perm_fingerprint <- c(paste("seed", seed), paste("n_perm", n_perm), paste("R", r_minor(getRversion())),
                      paste("packages", md5_text(paste(names(lock_pkgs), lock_pkgs))),
                      paste(basename(perm_inputs), unname(tools::md5sum(perm_inputs))))
perm_id_file <- file.path("results", "permutations_fingerprint.txt")
if (file.exists(perm_file) && !(file.exists(perm_id_file) && identical(readLines(perm_id_file), perm_fingerprint)))
  stop("results/permutations.csv was produced with other inputs, packages or settings; ",
       "move or delete results/ and run again", call. = FALSE)
writeLines(perm_fingerprint, perm_id_file)
set.seed(seed)
perm_labels <- lapply(seq_len(n_perm), function(i) list(a = sample(grp_a), b = sample(grp_b)))
done <- if (file.exists(perm_file)) read.csv(perm_file)$i else integer(0)
for (i in setdiff(seq_len(n_perm), done)) {
  mp <- muffle_outliers(run_meta(ex_a, perm_labels[[i]]$a, cts, perm_labels[[i]]$b))
  write.table(data.frame(i = i, n_repro = sum(mp$repro)), perm_file, sep = ",", row.names = FALSE,
              col.names = !file.exists(perm_file), append = file.exists(perm_file))
  if (i %% 25 == 0) message("permutation ", i, "/", n_perm)
}
perm <- read.csv(perm_file)
perm <- perm[order(perm$i), ]
p_perm <- (1 + sum(perm$n_repro >= length(R))) / (nrow(perm) + 1)

zk <- function(x, n = 5000) {
  x <- x[order(-apply(x, 1, var))[seq_len(min(n, nrow(x)))], ]
  k <- colSums(((1 + cor(x)) / 2)^2) - 1
  (k - mean(k)) / sd(k)
}
vsd_b <- assay(vst(DESeqDataSetFromMatrix(cts, data.frame(grp = grp_b, row.names = colnames(cts)), ~ grp),
                   blind = TRUE))
zk_a <- zk(ex_a); zk_b <- zk(vsd_b)
extreme <- data.frame(cohort = c(rep("GSE124571", ncol(ex_a)), rep("GSE214373", ncol(cts))),
                      sample = c(colnames(ex_a), colnames(cts)),
                      group = c(as.character(grp_a), as.character(grp_b)),
                      Zk = round(c(zk_a, zk_b), 2))
extreme$extreme <- extreme$Zk < -2

sens <- list()
if (any(zk_a < -2) || any(zk_b < -2))
  sens[["without_extremes"]] <- muffle_outliers(run_meta(ex_a[, zk_a >= -2], grp_a[zk_a >= -2],
                                                         cts[, zk_b >= -2], grp_b[zk_b >= -2]))
for (j in seq_len(ncol(ex_a))) sens[[paste0("drop_", colnames(ex_a)[j])]] <-
  muffle_outliers(run_meta(ex_a[, -j], grp_a[-j], cts, grp_b))
for (j in seq_len(ncol(cts))) sens[[paste0("drop_", colnames(cts)[j])]] <-
  muffle_outliers(run_meta(ex_a, grp_a, cts[, -j], grp_b[-j]))
loo <- do.call(rbind, lapply(names(sens), function(k) {
  s <- sens[[k]]; rs <- s$entrez[s$repro]
  data.frame(analysis = k, n_repro = length(rs), overlap = length(intersect(rs, R)),
             jaccard = round(jaccard(rs, R), 3),
             spearman_cohorts = round(cor(s$zA, s$zB, method = "spearman"), 3))
}))
rm(sens)

cell_scores <- function(x) {
  invisible(capture.output(s <- brainCells(x, nMarker = 50, species = "human")))
  for (ct in colnames(s)) {
    mk <- intersect(head(markers_df_human_brain$markers[markers_df_human_brain$cell == ct], 50),
                    rownames(x))
    if (cor(s[, ct], colMeans(t(scale(t(x[mk, ]))))) < 0) s[, ct] <- -s[, ct]
  }
  s
}
vsd_ent <- vsd_b[!is.na(ens2ent[rownames(vsd_b)]), ]
rownames(vsd_ent) <- make.unique(unname(ens2ent[rownames(vsd_ent)]))
vsd_ent <- vsd_ent[!grepl("\\.", rownames(vsd_ent)), ]
spv_a <- cell_scores(to_symbol(ex_a)); spv_b <- cell_scores(to_symbol(vsd_ent))
scores <- data.frame(cohort = c(rep("GSE124571", nrow(spv_a)), rep("GSE214373", nrow(spv_b))),
                     sample = c(rownames(spv_a), rownames(spv_b)),
                     group = c(as.character(grp_a), as.character(grp_b)), rbind(spv_a, spv_b))
composition_markers <- do.call(rbind, lapply(colnames(spv_a), function(ct) data.frame(
  cell_type = ct,
  diff_A = unname(diff(tapply(spv_a[, ct], grp_a, mean))), p_A = wilcox.test(spv_a[, ct] ~ grp_a)$p.value,
  diff_B = unname(diff(tapply(spv_b[, ct], grp_b, mean))), p_B = wilcox.test(spv_b[, ct] ~ grp_b)$p.value)))

res_markers <- list()
for (k in names(adj_markers)) res_markers[[k]] <- tryCatch(
  adjusted(spv_a[, adj_markers[[k]], drop = FALSE], spv_b[, adj_markers[[k]], drop = FALSE]),
  error = failed(paste0("marker adjustment '", k, "'")))
res_markers <- Filter(Negate(is.null), res_markers)
stopifnot("main" %in% names(res_markers))
sum_markers <- adj_summary(res_markers, adj_markers)

g3 <- geo_matrix("GSE160208")[[1]]
ph3 <- pData(g3)
val_meta <- data.frame(gsm = ph3$geo_accession, dx = ifelse(ph3$`diagnosis:ch1` == "CJD", "CJD", "CT"),
                       region = ph3$`brain region:ch1`, sex = ph3$`gender:ch1`,
                       codon129 = ph3$`codon 129:ch1`, subtype = ph3$`cjd subtype:ch1`)
raw_dir <- untar_once(geo_supp("GSE160208", "_RAW\\.tar$"), file.path("data", "GSE160208", "raw"))
rcc_files <- list.files(raw_dir, pattern = "RCC", full.names = TRUE, ignore.case = TRUE)
read_rcc <- function(path) {
  l <- readLines(gzfile(path), warn = FALSE)
  read.csv(text = l[(grep("<Code_Summary>", l) + 1):(grep("</Code_Summary>", l) - 1)])
}
rcc <- lapply(rcc_files, read_rcc); names(rcc) <- sub("_.*$", "", basename(rcc_files))
raw <- sapply(rcc, function(x) x$Count); rownames(raw) <- rcc[[1]]$Name
cls <- rcc[[1]]$CodeClass
gmean <- function(x) exp(colMeans(log(pmax(x, 1))))
sf_pos <- gmean(raw[cls == "Positive", ]); nrm <- sweep(raw, 2, mean(sf_pos) / sf_pos, "*")
neg <- nrm[cls == "Negative", ]; bg <- colMeans(neg) + 2 * apply(neg, 2, sd)
endo <- pmax(sweep(nrm[cls == "Endogenous", ], 2, bg, "-"), 1)
hk <- nrm[cls == "Housekeeping", ]; endo <- sweep(endo, 2, mean(gmean(hk)) / gmean(hk), "*")
lg <- log2(endo)
lg <- lg[rowSums(nrm[cls == "Endogenous", ] > rep(bg, each = nrow(endo))) >= 12, ]

validate <- function(reg) {
  mt <- val_meta[val_meta$region == reg & val_meta$gsm %in% colnames(lg), ]
  x <- lg[, mt$gsm]
  dg <- factor(mt$dx, levels = c("CT", "CJD"))
  tt <- topTable(eBayes(lmFit(x, model.matrix(~ dg + mt$sex)), trend = TRUE), coef = 2, number = Inf)
  tt$symbol <- rownames(tt)
  tt$entrez <- unname(mapIds(org.Hs.eg.db, tt$symbol, "ENTREZID", "SYMBOL", multiVals = "first"))
  v <- merge(tt, m[, c("entrez", "z_meta", "repro")], by = "entrez")
  vr <- v[v$repro, ]
  conc <- sign(vr$logFC) == sign(vr$z_meta)
  up <- vr$symbol[vr$z_meta > 0]; dn <- vr$symbol[vr$z_meta < 0]
  zx <- t(scale(t(x)))
  s_up <- if (length(up)) colMeans(zx[up, , drop = FALSE]) else 0
  s_dn <- if (length(dn)) colMeans(zx[dn, , drop = FALSE]) else 0
  mt$score <- s_up - s_dn
  list(genes = v, samples = mt,
       summary = data.frame(region = reg, n_CJD = sum(dg == "CJD"), n_CT = sum(dg == "CT"),
                            genes_panel = nrow(vr), concordant = sum(conc), pct = round(100 * mean(conc), 1),
                            p_binomial = binom.test(sum(conc), length(conc))$p.value,
                            spearman = round(cor(vr$logFC, vr$z_meta, method = "spearman"), 3)))
}
v_fc <- validate("FC"); v_cb <- validate("CB")
val_summary <- rbind(v_fc$summary, v_cb$summary)
subtype_score <- rbind(v_fc$samples, v_cb$samples)
subtype_score$PrPSc_type <- ifelse(subtype_score$dx == "CT", NA,
  ifelse(grepl("1", subtype_score$subtype) & grepl("2", subtype_score$subtype), "1+2",
  ifelse(grepl("2", subtype_score$subtype), "2", "1")))
kw <- sapply(c("FC", "CB"), function(reg) {
  e <- subtype_score[subtype_score$region == reg & subtype_score$dx == "CJD", ]
  kruskal.test(score ~ codon129, e)$p.value
})

univ <- m$entrez
go_bp <- function(g) {
  r <- enrichGO(g, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP", universe = univ,
                pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
  if (is.null(r) || nrow(as.data.frame(r)) == 0) return(data.frame())
  as.data.frame(simplify(r))
}
go_up <- go_bp(m$entrez[m$repro & m$z_meta > 0])
go_down <- go_bp(m$entrez[m$repro & m$z_meta < 0])
gsea <- function(z) {
  s <- setNames(z, m$entrez); s <- s[!duplicated(names(s))]
  set.seed(seed); as.data.frame(fgsea(hm_sets, sort(s, decreasing = TRUE), minSize = 15, nproc = 1))
}
h_a <- gsea(m$zA); h_b <- gsea(m$zB)
hallmark <- merge(h_a[, c("pathway", "NES", "padj")], h_b[, c("pathway", "NES", "padj")],
                  by = "pathway", suffixes = c("_array", "_rnaseq"))
hallmark$concordant <- sign(hallmark$NES_array) == sign(hallmark$NES_rnaseq)

find_col <- function(ph, pattern) {
  k <- grep(pattern, colnames(ph), ignore.case = TRUE, value = TRUE); k <- k[grepl(":ch1$", k)]
  if (length(k)) k[1] else NA
}
covariates <- function(ph, idx) {
  ka <- find_col(ph, "^age"); ks <- find_col(ph, "^(sex|gender)")
  cv <- data.frame(row.names = seq_along(idx))
  if (!is.na(ka)) cv$age <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", ph[idx, ka])))
  if (!is.na(ks)) cv$sex <- as.numeric(grepl("^m", tolower(ph[idx, ks])))
  cv <- cv[, colSums(is.na(cv)) == 0 & vapply(cv, function(v) length(unique(v)) > 1, logical(1)), drop = FALSE]
  if (ncol(cv)) cv else NULL
}
cov_a <- covariates(p1[keep, ], seq_len(sum(keep)))
cov_b <- covariates(ph_b, idx_b)
if (!is.null(cov_a)) rownames(cov_a) <- colnames(ex_a)
if (!is.null(cov_b)) rownames(cov_b) <- colnames(cts)
m_cov <- run_meta(ex_a, grp_a, cts, grp_b, cov_a, cov_b)
r_cov <- m_cov$entrez[m_cov$repro]
sens_cov <- data.frame(covariates_GSE124571 = if (is.null(cov_a)) "none" else paste(names(cov_a), collapse = "+"),
                       covariates_GSE214373 = if (is.null(cov_b)) "none" else paste(names(cov_b), collapse = "+"),
                       n_repro = length(r_cov), n_repro_main = length(R),
                       overlap = length(intersect(r_cov, R)), jaccard = round(jaccard(r_cov, R), 3))
sex_table <- table(sex = ifelse(sex_b == 1, "M", "F"), group = grp_b)

ref_dir <- file.path("data", "GSE67835")
sc_dir <- untar_once(geo_supp("GSE67835", "_RAW\\.tar$"), file.path(ref_dir, "raw"))
g67 <- geo_matrix("GSE67835", dir = ref_dir)
cell_meta <- do.call(rbind, lapply(g67, function(x)
  data.frame(gsm = x$geo_accession, type = pData(x)$`cell type:ch1`)))
type_map <- c(neurons = "neu", astrocytes = "ast", microglia = "mic", oligodendrocytes = "oli",
              OPC = "opc", endothelial = "end")
cell_meta <- cell_meta[cell_meta$type %in% names(type_map), ]
cell_meta$type <- type_map[cell_meta$type]
sc_files <- list.files(sc_dir, full.names = TRUE)
sc_files <- sc_files[sub("_.*$", "", basename(sc_files)) %in% cell_meta$gsm]
cells <- lapply(sc_files, function(f) {
  x <- fread(f, header = FALSE, data.table = FALSE); x[[1]] <- trimws(x[[1]]); setNames(x[[2]], x[[1]])
})
sc_genes <- Reduce(intersect, lapply(cells, names))
sc_genes <- sc_genes[!grepl("^(__|no_feature|ambiguous|too_low_aQual|not_aligned|alignment_not_unique)", sc_genes)]
sc <- sapply(cells, function(v) v[sc_genes])
colnames(sc) <- sub("_.*$", "", basename(sc_files))
cell_type <- cell_meta$type[match(colnames(sc), cell_meta$gsm)]
rm(cells)
pb <- sapply(split(seq_along(cell_type), cell_type), function(i) rowSums(sc[, i, drop = FALSE]))
ref <- t(log2(t(t(pb) / colSums(pb)) * 1e6 + 1))

by_symbol <- function(x, sym) {
  ok <- !is.na(sym); x <- x[ok, ]; sym <- sym[ok]
  o <- order(-rowMeans(x)); x <- x[o, ]; sym <- sym[o]
  x <- x[!duplicated(sym), ]; rownames(x) <- sym[!duplicated(sym)]; x
}
mix_a <- by_symbol(ex_a, ent2sym(rownames(ex_a)))
mix_b <- by_symbol(log2(t(t(cts) / colSums(cts)) * 1e6 + 1),
                   unname(mapIds(org.Hs.eg.db, rownames(cts), "SYMBOL", "ENSEMBL", multiVals = "first")))
deconvolve <- function(mix, type, reference = ref, qn = TRUE) {
  g <- intersect(colnames(reference), rownames(mix))
  y <- rbind(reference[, g], t(mix[g, ]))
  if (qn) y <- t(normalizeBetweenArrays(t(y), method = "quantile"))
  est <- dtangle(y, pure_samples = as.list(seq_len(nrow(reference))), data_type = type)$estimates
  est <- est[-seq_len(nrow(reference)), , drop = FALSE]
  colnames(est) <- rownames(reference); rownames(est) <- colnames(mix); est
}
prop_a <- deconvolve(mix_a, "microarray-gene")
prop_b <- deconvolve(mix_b, "rna-seq")
props <- data.frame(cohort = c(rep("GSE124571", nrow(prop_a)), rep("GSE214373", nrow(prop_b))),
                    sample = c(rownames(prop_a), rownames(prop_b)),
                    group = c(as.character(grp_a), as.character(grp_b)), rbind(prop_a, prop_b))
compare_props <- function(prop, grp, spv, cohort) do.call(rbind, lapply(colnames(prop), function(ct) data.frame(
  cohort = cohort, cell_type = ct, control = round(mean(prop[grp == "Control", ct]), 3),
  sCJD = round(mean(prop[grp == "sCJD", ct]), 3), p_wilcoxon = signif(wilcox.test(prop[, ct] ~ grp)$p.value, 3),
  rho_BRETIGEA = round(cor(prop[, ct], spv[match(rownames(prop), rownames(spv)), ct], method = "spearman"), 2))))
composition_deconv <- rbind(compare_props(prop_a, grp_a, spv_a, "GSE124571"),
                            compare_props(prop_b, grp_b, spv_b, "GSE214373"))

res_deconv <- list()
for (k in names(adj_deconv)) res_deconv[[k]] <- tryCatch(
  adjusted(prop_a[colnames(ex_a), adj_deconv[[k]], drop = FALSE],
           prop_b[colnames(cts), adj_deconv[[k]], drop = FALSE]),
  error = failed(paste0("deconvolution adjustment '", k, "'")))
res_deconv <- Filter(Negate(is.null), res_deconv)
stopifnot("main" %in% names(res_deconv))
sum_deconv <- adj_summary(res_deconv, adj_deconv)
kept_markers <- res_markers$main$entrez[res_markers$main$nominal]
kept_deconv <- res_deconv$main$entrez[res_deconv$main$nominal]
core_entrez <- intersect(kept_markers, kept_deconv)

lake_gz <- geo_supp("GSE97930", "FrontalCortex")
lake_txt <- sub("\\.gz$", "", lake_gz)
if (!file.exists(lake_txt)) R.utils::gunzip(lake_gz, destname = lake_txt, remove = FALSE)
l2 <- readLines(lake_txt, n = 2)
lake_sep <- if (grepl("\t", l2[1])) "\t" else if (grepl(",", l2[1])) "," else " "
h <- gsub('"', "", strsplit(l2[1], lake_sep, fixed = TRUE)[[1]])
lake_cells <- if (length(strsplit(l2[2], lake_sep, fixed = TRUE)[[1]]) == length(h) + 1) h else h[-1]
lake_patterns <- c(neu = "^(Ex|In)", ast = "^Ast", oli = "^Oli", opc = "^OPC", mic = "^Mic", end = "^End", per = "^Per")
lake_type <- vapply(sub("_.*$", "", lake_cells), USE.NAMES = FALSE, FUN = function(p) {
  k <- names(lake_patterns)[vapply(lake_patterns, grepl, logical(1), x = p)]
  if (length(k)) k[1] else NA_character_
}, character(1))
stopifnot(sum(!is.na(lake_type)) > 1000)
lake_genes <- gsub('"', "", fread(lake_txt, header = FALSE, skip = 1, select = 1, sep = lake_sep)[[1]])
lake_pb <- sapply(split(which(!is.na(lake_type)), lake_type[!is.na(lake_type)]), function(idx) {
  s <- numeric(length(lake_genes))
  for (ch in split(idx, ceiling(seq_along(idx) / 2000)))
    s <- s + rowSums(as.matrix(fread(lake_txt, header = FALSE, skip = 1, select = ch + 1, sep = lake_sep)))
  s
})
lake_pb <- rowsum(lake_pb, lake_genes)
ref_lake <- t(log2(t(t(lake_pb) / colSums(lake_pb)) * 1e6 + 1))
lake_cell_counts <- table(lake_type)

prop_lake <- list(qn = list(a = deconvolve(mix_a, "microarray-gene", ref_lake, TRUE),
                            b = deconvolve(mix_b, "rna-seq", ref_lake, TRUE)),
                  no_qn = list(a = deconvolve(mix_a, "microarray-gene", ref_lake, FALSE),
                               b = deconvolve(mix_b, "rna-seq", ref_lake, FALSE)))
compare_refs <- function(p, grp, old, spv, cohort, version) do.call(rbind, lapply(colnames(p), function(ct) {
  rho <- function(v) if (ct %in% colnames(v)) round(cor(p[, ct], v[rownames(p), ct], method = "spearman"), 2) else NA
  data.frame(reference = "GSE97930", normalization = version, cohort = cohort, cell_type = ct,
             control = round(mean(p[grp == "Control", ct]), 3), sCJD = round(mean(p[grp == "sCJD", ct]), 3),
             p_wilcoxon = signif(wilcox.test(p[, ct] ~ grp)$p.value, 3),
             rho_GSE67835 = rho(old), rho_BRETIGEA = rho(spv))
}))
composition_lake <- do.call(rbind, lapply(names(prop_lake), function(v) rbind(
  compare_refs(prop_lake[[v]]$a, grp_a, prop_a, spv_a, "GSE124571", v),
  compare_refs(prop_lake[[v]]$b, grp_b, prop_b, spv_b, "GSE214373", v))))
lake_scenarios <- list(qn_main = list("qn", adj_deconv$main), qn_neuron = list("qn", "neu"),
                       no_qn_main = list("no_qn", adj_deconv$main))
res_lake <- lapply(lake_scenarios, function(s) tryCatch(
  adjusted(prop_lake[[s[[1]]]]$a[colnames(ex_a), s[[2]], drop = FALSE],
           prop_lake[[s[[1]]]]$b[colnames(cts), s[[2]], drop = FALSE]),
  error = failed("frontal-reference adjustment")))
res_lake <- Filter(Negate(is.null), res_lake)
sum_lake <- do.call(rbind, lapply(names(res_lake), function(k) {
  x <- res_lake[[k]]; kept <- x$entrez[x$nominal]
  data.frame(scenario = k, n_repro = nrow(x), retained_nominal = length(kept), retained_fdr = sum(x$fdr),
             shared_with_GSE67835_deconvolution = length(intersect(kept, kept_deconv)),
             shared_with_marker_adjustment = length(intersect(kept, kept_markers)),
             core_genes_retained = length(intersect(kept, core_entrez)),
             genes = paste(sort(x$symbol[x$nominal]), collapse = ", "))
}))

e33 <- geo_matrix("GSE33000", gpl = TRUE)[[1]]
f33 <- fData(e33); ph33 <- pData(e33)
ent33 <- as.character(f33$EntrezGeneID)
ex33 <- exprs(e33)
ok <- !is.na(ent33) & ent33 != "" & rowMeans(is.na(ex33)) < 0.2
ex33 <- ex33[ok, ]; ent33 <- ent33[ok]
o <- order(-apply(ex33, 1, IQR, na.rm = TRUE))
ex33 <- ex33[o, ][!duplicated(ent33[o]), ]; rownames(ex33) <- ent33[o][!duplicated(ent33[o])]
dx33 <- factor(ph33$`disease status:ch2`, levels = c("non-demented", "Alzheimer's disease", "Huntington's disease"),
               labels = c("ND", "AD", "HD"))
cov33 <- data.frame(dx = dx33, sex = ph33$`gender:ch2`)
cov_patterns <- c(age = "^age.*:ch2$", pmi = "pmi.*:ch2$", ph = "^ph.*:ch2$")
for (k in names(cov_patterns)) {
  col <- grep(cov_patterns[[k]], colnames(ph33), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(col)) next
  v <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", ph33[[col]])))
  if (mean(is.na(v)) < 0.1) cov33[[k]] <- v
}
cc <- complete.cases(cov33)
fit33 <- eBayes(lmFit(ex33[, cc], model.matrix(~ ., cov33[cc, ])))
t_ad <- topTable(fit33, coef = "dxAD", number = Inf, sort.by = "none")
t_hd <- topTable(fit33, coef = "dxHD", number = Inf, sort.by = "none")

overlap <- function(tt, name) {
  d <- data.frame(entrez = rownames(tt), t = tt$t, fdr = tt$adj.P.Val)
  x <- merge(m[m$repro, c("entrez", "symbol", "z_meta")], d, by = "entrez")
  x$shared <- x$fdr < 0.05 & sign(x$t) == sign(x$z_meta)
  x$opposite <- x$fdr < 0.05 & sign(x$t) != sign(x$z_meta)
  all <- merge(m[, c("entrez", "z_meta")], d, by = "entrez")
  list(genes = x, summary = data.frame(
    comparison = name, sCJD_genes_on_platform = nrow(x), same_direction_FDR = sum(x$shared),
    opposite_direction_FDR = sum(x$opposite), no_evidence = sum(!x$shared & !x$opposite),
    pct_same_direction = round(100 * mean(x$shared), 1),
    rho_sCJD_genes = round(cor(x$z_meta, x$t, method = "spearman"), 3),
    rho_genome = round(cor(all$z_meta, all$t, method = "spearman"), 3),
    marker_adjusted_shared = sum(x$shared & x$entrez %in% kept_markers),
    marker_adjusted_total = sum(x$entrez %in% kept_markers)))
}
o_ad <- overlap(t_ad, "AD vs non-demented"); o_hd <- overlap(t_hd, "HD vs non-demented")
overlap_summary <- rbind(o_ad$summary, o_hd$summary)
overlap_genes <- merge(o_ad$genes[, c("entrez", "symbol", "z_meta", "t", "fdr", "shared")],
                       o_hd$genes[, c("entrez", "t", "fdr", "shared")], by = "entrez", suffixes = c("_AD", "_HD"))
overlap_genes$category <- ifelse(overlap_genes$shared_AD & overlap_genes$shared_HD, "AD and HD",
                          ifelse(overlap_genes$shared_AD, "AD only",
                          ifelse(overlap_genes$shared_HD, "HD only", "none")))

x33 <- to_symbol(ex33)
x33 <- t(apply(x33, 1, function(v) { v[is.na(v)] <- mean(v, na.rm = TRUE); v }))
s33 <- cell_scores(x33)
composition_33 <- do.call(rbind, lapply(c("neu", "ast", "mic"), function(ct) {
  ad <- cc & cov33$dx %in% c("ND", "AD")
  data.frame(cell_type = ct, AD_vs_ND = round(diff(tapply(s33[cc, ct], cov33$dx[cc], mean)[c("ND", "AD")]), 3),
             p_AD = signif(wilcox.test(s33[ad, ct] ~ droplevels(cov33$dx[ad]))$p.value, 3),
             HD_vs_ND = round(diff(tapply(s33[cc, ct], cov33$dx[cc], mean)[c("ND", "HD")]), 3))
}))
fit33_adj <- eBayes(lmFit(ex33[, cc], model.matrix(~ ., cbind(cov33[cc, ], s33[cc, c("neu", "ast", "mic")]))))
t_ad_adj <- topTable(fit33_adj, coef = "dxAD", number = Inf, sort.by = "none")
t_hd_adj <- topTable(fit33_adj, coef = "dxHD", number = Inf, sort.by = "none")
overlap_adjusted <- function(t0, t1, name) {
  x <- merge(merge(data.frame(entrez = rownames(t0), t = t0$t, fdr = t0$adj.P.Val),
                   data.frame(entrez = rownames(t1), t_adj = t1$t, fdr_adj = t1$adj.P.Val), by = "entrez"),
             m[, c("entrez", "z_meta", "repro")], by = "entrez")
  xb <- merge(x, res_markers$main[, c("entrez", "z_meta_adj")], by = "entrez")
  data.frame(disease = name, DEG_unadjusted = sum(x$fdr < 0.05), DEG_adjusted = sum(x$fdr_adj < 0.05),
             pct_DEG_lost = round(100 * (1 - sum(x$fdr_adj < 0.05) / sum(x$fdr < 0.05)), 1),
             sCJD_shared_unadjusted = sum(x$repro & x$fdr < 0.05 & sign(x$t) == sign(x$z_meta)),
             sCJD_shared_adjusted = sum(x$repro & x$fdr_adj < 0.05 & sign(x$t_adj) == sign(x$z_meta)),
             rho_unadjusted = round(cor(x$z_meta[x$repro], x$t[x$repro], method = "spearman"), 3),
             rho_both_adjusted = round(cor(xb$z_meta_adj, xb$t_adj, method = "spearman"), 3))
}
overlap_adj <- rbind(overlap_adjusted(t_ad, t_ad_adj, "AD"), overlap_adjusted(t_hd, t_hd_adj, "HD"))

core <- setdiff(intersect(res_markers$main$symbol[res_markers$main$nominal],
                          res_deconv$main$symbol[res_deconv$main$nominal]), NA)
no_ev <- overlap_genes$symbol[overlap_genes$category == "none"]
cand <- data.frame(symbol = setdiff(union(core, no_ev[no_ev %in% c(res_markers$main$symbol[res_markers$main$nominal],
                                                                   res_deconv$main$symbol[res_deconv$main$nominal])]), NA))
cand$z_meta <- m$z_meta[match(cand$symbol, m$symbol)]
cand$direction <- ifelse(cand$z_meta > 0, "up", "down")
cand$marker_adjustment <- cand$symbol %in% res_markers$main$symbol[res_markers$main$nominal]
cand$deconvolution_adjustment <- cand$symbol %in% res_deconv$main$symbol[res_deconv$main$nominal]
cand$AD_HD <- overlap_genes$category[match(cand$symbol, overlap_genes$symbol)]
cand$AD_HD[is.na(cand$AD_HD)] <- "not on GSE33000 platform"
cand$tier <- factor(ifelse(cand$AD_HD == "not on GSE33000 platform", "core, not assessed in AD/HD",
                    ifelse(cand$marker_adjustment & cand$deconvolution_adjustment & cand$AD_HD == "none", "tier 1",
                    ifelse(cand$AD_HD == "none", "tier 2", "core, shared with AD/HD"))),
                    levels = c("tier 1", "tier 2", "core, shared with AD/HD", "core, not assessed in AD/HD"))
ref_name <- cand$symbol
missing <- !ref_name %in% colnames(ref)
ent_m <- m$entrez[match(cand$symbol[missing], m$symbol)]
if (any(!is.na(ent_m))) {
  al <- mapIds(org.Hs.eg.db, ent_m[!is.na(ent_m)], "ALIAS", "ENTREZID", multiVals = "list")
  ref_name[which(missing)[!is.na(ent_m)]] <- vapply(al, function(a) {
    a <- intersect(a, colnames(ref)); if (length(a)) a[1] else NA_character_ }, character(1))
}
cand$reference_symbol <- ref_name
expr_ref <- t(ref[, intersect(na.omit(ref_name), colnames(ref)), drop = FALSE])
expr_ref <- round(expr_ref[match(ref_name, rownames(expr_ref)), , drop = FALSE], 2)
rownames(expr_ref) <- NULL
cand <- cbind(cand, expr_ref)
ctypes <- rownames(ref)
cand$dominant_cell_type <- apply(cand[, ctypes], 1, function(v) if (all(is.na(v))) NA else ctypes[which.max(v)])
cand$specificity <- apply(cand[, ctypes], 1, function(v)
  if (all(is.na(v))) NA else round(max(v) - mean(v[-which.max(v)]), 2))
cand <- cand[order(cand$tier, -abs(cand$z_meta)), ]

search <- data.frame(
  database = c("GEO", "ArrayExpress", "ArrayExpress", "ArrayExpress", "ArrayExpress", "ENA", "OmicsDI"),
  query = c(paste('("Creutzfeldt-Jakob" OR "prion disease" OR "prion diseases" OR "fatal familial insomnia"',
                  'OR "Gerstmann-Straussler" OR kuru OR CJD) AND "Homo sapiens"[Organism] AND "gse"[Entry Type]'),
            "Creutzfeldt-Jakob", '"prion disease"', "scrapie", "prion",
            paste('study_title="*Creutzfeldt*" OR study_title="*prion*" OR study_title="*CJD*"',
                  'OR study_title="*fatal familial insomnia*"'),
            "Creutzfeldt-Jakob (Transcriptomics, Homo sapiens)"),
  date = "2026-12-10", records = c(16, 4, 37, 20, 58, 316, 5), new_human_tissue_cohorts = 0)

sheets <- list(
  S1_search = search, S2_DE_GSE124571 = tab_a, S3_DE_GSE214373 = tab_b, S4_meta_analysis = tab_m,
  S5_reproducible = tab_m[tab_m$repro, ], S6_GO_up = go_up, S7_GO_down = go_down,
  S8_Hallmark = hallmark, S9_permutations = perm, S10_extreme_samples = extreme, S11_leave_one_out = loo,
  S12_sex_adjustment = sens_cov, S13_validation_FC = v_fc$genes, S14_validation_CB = v_cb$genes,
  S15_subtype_score = subtype_score, S16_BRETIGEA_scores = scores, S17_dtangle_proportions = props,
  S18_composition = composition_deconv, S19_marker_adjustment = res_markers$main,
  S20_deconv_adjustment = res_deconv$main, S21_AD_HD_overlap = overlap_genes,
  S22_AD_HD_adjusted = overlap_adj, S23_candidates = cand)
wb <- createWorkbook()
bold <- createStyle(textDecoration = "bold")
for (s in names(sheets)) {
  addWorksheet(wb, s)
  writeData(wb, s, sheets[[s]], headerStyle = bold)
  freezePane(wb, s, firstRow = TRUE)
}
addWorksheet(wb, "S24_frontal_reference")
writeData(wb, "S24_frontal_reference", composition_lake, headerStyle = bold)
writeData(wb, "S24_frontal_reference", sum_lake, startRow = nrow(composition_lake) + 3, headerStyle = bold)
saveWorkbook(wb, file.path("results", "Supplementary_Tables.xlsx"), overwrite = TRUE)

out(extreme, "extreme_samples.csv"); out(loo, "leave_one_out.csv")
out(scores, "bretigea_scores.csv"); out(composition_markers, "composition_bretigea.csv")
out(sum_markers, "adjustment_markers_summary.csv")
for (k in names(res_markers)) out(res_markers[[k]], paste0("adjustment_markers_", k, ".csv"))
out(val_summary, "validation_summary.csv"); out(v_fc$genes, "validation_FC.csv"); out(v_cb$genes, "validation_CB.csv")
out(subtype_score, "subtype_score.csv"); out(go_up, "GO_BP_up.csv"); out(go_down, "GO_BP_down.csv")
out(hallmark, "hallmark.csv"); out(sens_cov, "sex_adjustment.csv")
out(props, "deconvolution_proportions.csv"); out(composition_deconv, "composition_deconvolution.csv")
out(sum_deconv, "adjustment_deconvolution_summary.csv")
for (k in names(res_deconv)) out(res_deconv[[k]], paste0("adjustment_deconvolution_", k, ".csv"))
out(overlap_summary, "AD_HD_overlap_summary.csv"); out(overlap_genes, "AD_HD_overlap_genes.csv")
out(composition_33, "composition_GSE33000.csv"); out(overlap_adj, "AD_HD_overlap_adjusted.csv")
out(cand, "candidates.csv")
out(composition_lake, "composition_frontal_reference.csv"); out(sum_lake, "adjustment_frontal_reference_summary.csv")
for (k in names(res_lake)) out(res_lake[[k]], paste0("adjustment_frontal_reference_", k, ".csv"))

hsig <- hallmark[hallmark$concordant & hallmark$padj_array < 0.05 & hallmark$padj_rnaseq < 0.05, ]
key <- data.frame(item = c(
  "samples GSE124571 (sCJD/control)", "samples GSE214373 (sCJD/control)",
  "DEG GSE124571 FDR<0.05", "DEG GSE214373 FDR<0.05 (Ensembl)", "genes in both cohorts",
  "reproducible genes", "reproducible up", "reproducible down", "Spearman zA vs zB",
  "permutation median", "permutation max", "permutation P",
  "extreme samples (Zk<-2)", "leave-one-out median genes", "leave-one-out median Jaccard",
  "leave-one-out min Jaccard", "sex-adjusted reproducible genes", "sex-adjusted Jaccard",
  "marker adjustment retained (nominal)", "marker adjustment retained (FDR)",
  "deconvolution adjustment retained (nominal)", "deconvolution adjustment retained (FDR)",
  "retained by both adjustments", "validation FC concordant/panel", "validation FC binomial P",
  "validation CB concordant/panel", "validation CB binomial P", "subtype Kruskal P (FC)",
  "Hallmark same direction", "Hallmark significant in both", "AD % same direction", "AD rho",
  "HD % same direction", "HD rho", "AD and HD / AD only / HD only / none",
  "AD rho after composition adjustment", "HD rho after composition adjustment",
  "tier 1 candidates", "tier 2 candidates", "frontal reference nuclei",
  "frontal reference retained (nominal, quantile)", "frontal reference retained (nominal, no quantile)",
  "frontal reference core genes retained (quantile / no quantile)"),
  value = c(
    paste(table(grp_a)[c("sCJD", "Control")], collapse = "/"),
    paste(table(grp_b)[c("sCJD", "Control")], collapse = "/"),
    sum(de_a$padj < 0.05), sum(de_b_full$padj < 0.05, na.rm = TRUE), nrow(m),
    length(R), sum(m$repro & m$z_meta > 0), sum(m$repro & m$z_meta < 0),
    round(cor(m$zA, m$zB, method = "spearman"), 3),
    median(perm$n_repro), max(perm$n_repro), signif(p_perm, 3),
    sum(extreme$extreme),
    median(loo$n_repro[loo$analysis != "without_extremes"]),
    median(loo$jaccard[loo$analysis != "without_extremes"]),
    min(loo$jaccard[loo$analysis != "without_extremes"]),
    sens_cov$n_repro, sens_cov$jaccard,
    sum_markers$retained_nominal[sum_markers$adjustment == "main"],
    sum_markers$retained_fdr[sum_markers$adjustment == "main"],
    sum_deconv$retained_nominal[sum_deconv$adjustment == "main"],
    sum_deconv$retained_fdr[sum_deconv$adjustment == "main"],
    length(core_entrez),
    paste0(v_fc$summary$concordant, "/", v_fc$summary$genes_panel), signif(v_fc$summary$p_binomial, 3),
    paste0(v_cb$summary$concordant, "/", v_cb$summary$genes_panel), signif(v_cb$summary$p_binomial, 3),
    signif(kw[["FC"]], 3),
    sum(hallmark$concordant), nrow(hsig),
    o_ad$summary$pct_same_direction, o_ad$summary$rho_sCJD_genes,
    o_hd$summary$pct_same_direction, o_hd$summary$rho_sCJD_genes,
    paste(table(factor(overlap_genes$category, levels = c("AD and HD", "AD only", "HD only", "none"))), collapse = "/"),
    overlap_adj$rho_both_adjusted[1], overlap_adj$rho_both_adjusted[2],
    paste(cand$symbol[cand$tier == "tier 1"], collapse = ", "), sum(cand$tier == "tier 2"),
    sum(lake_cell_counts),
    sum_lake$retained_nominal[sum_lake$scenario == "qn_main"],
    sum_lake$retained_nominal[sum_lake$scenario == "no_qn_main"],
    paste(sum_lake$core_genes_retained[match(c("qn_main", "no_qn_main"), sum_lake$scenario)], collapse = " / ")))
out(key, "key_numbers.csv")
print(key, right = FALSE)

col_up <- "#D55E00"; col_down <- "#0072B2"; col_ns <- "grey78"
col_grp <- c(Control = "grey55", sCJD = "#AA3377")
col_cohort <- c(GSE124571 = "#332288", GSE214373 = "#44AA99")
cohort_lab <- c(GSE124571 = "GSE124571 (microarray)", GSE214373 = "GSE214373 (RNA-seq)")
cohort_short <- c(GSE124571 = "Microarray\n(GSE124571)", GSE214373 = "RNA-seq\n(GSE214373)")
type_lab <- c(neu = "Neurons", ast = "Astrocytes", mic = "Microglia", oli = "Oligodendrocytes")
theme_set(theme_classic(base_size = 9, base_family = "sans") +
  theme(plot.title = element_blank(), axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9), legend.text = element_text(size = 8),
        legend.title = element_text(size = 8), legend.key.size = unit(9, "pt"),
        legend.background = element_blank(), strip.background = element_blank(),
        strip.text = element_text(size = 9), plot.tag = element_text(size = 10, face = "bold")))
full_width <- 174 / 25.4
save_fig <- function(g, name, w, h) {
  ggsave(file.path("figures", paste0(name, ".tiff")), g, width = w, height = h, dpi = 600,
         bg = "white", compression = "lzw")
  ggsave(file.path("figures", paste0(name, "_preview.png")), g, width = w, height = h, dpi = 200, bg = "white")
}
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
wrap <- function(x, n = 34) sapply(x, function(s) paste(strwrap(s, n), collapse = "\n"))
inside_legend <- function(pos, just) if (packageVersion("ggplot2") >= "3.5.0")
  theme(legend.position = "inside", legend.position.inside = pos, legend.justification = just) else
  theme(legend.position = pos, legend.justification = just)
log1p_x <- function(...) if ("transform" %in% names(formals(scale_x_continuous)))
  scale_x_continuous(transform = "log1p", ...) else scale_x_continuous(trans = "log1p", ...)

n_up <- sum(m$repro & m$z_meta > 0); n_dn <- sum(m$repro & m$z_meta < 0)
cx <- data.frame(
  x0 = c(2, 63, 119, 2, 62, 2, 45.5, 89, 132.5, 45.5),
  x1 = c(50, 114, 170, 54, 172, 41.5, 85, 128.5, 172, 172),
  y0 = c(96, 97, 97, 68, 68, 30, 30, 30, 30, 2),
  y1 = c(118, 117, 117, 88, 88, 56, 56, 56, 56, 21),
  fill = c("grey95", "#DDD9EE", "#D5EEEA", "grey95", "grey88", "grey95", "grey95", "grey95", "grey95", "#F3DCE8"),
  head = c("Systematic search", "GSE124571 \u00b7 microarray", "GSE214373 \u00b7 RNA-seq",
           "Functional enrichment", "Weighted Stouffer meta-analysis", "Robustness", "Replication",
           "Cell composition", "Disease overlap", "Candidate genes"),
  body = c("GEO \u00b7 ArrayExpress\nENA \u00b7 OmicsDI\nNo additional human\nbrain cohorts",
           sprintf("Frontal cortex\n%d sCJD, %d controls\nlimma", sum(grp_a == "sCJD"), sum(grp_a == "Control")),
           sprintf("Frontal cortex\n%d sCJD, %d controls\nDESeq2", sum(grp_b == "sCJD"), sum(grp_b == "Control")),
           "GO biological process\nMSigDB Hallmark (fgsea)",
           sprintf("FDR < 0.05, same direction, P < 0.05 in each cohort\n%s reproducible genes (%s up, %s down)",
                   fmt(length(R)), fmt(n_up), fmt(n_dn)),
           sprintf("%d label permutations\nLeave-one-out\nSex and age adjustment", nrow(perm)),
           sprintf("GSE160208 \u00b7 NanoString\nFrontal cortex %d vs %d\nCerebellum %d vs %d",
                   v_fc$summary$n_CJD, v_fc$summary$n_CT, v_cb$summary$n_CJD, v_cb$summary$n_CT),
           "BRETIGEA marker scores\ndtangle (GSE67835)\nAdjusted re-analysis",
           sprintf("GSE33000 \u00b7 prefrontal\n%d AD, %d HD\n%d controls",
                   sum(dx33[cc] == "AD"), sum(dx33[cc] == "HD"), sum(dx33[cc] == "ND")),
           ""))
cx$xm <- (cx$x0 + cx$x1) / 2
arrow_seg <- function(x, y, xend, yend) annotate("segment", x = x, y = y, xend = xend, yend = yend,
  linewidth = 0.35, arrow = arrow(length = unit(1.4, "mm"), type = "closed"))
line_seg <- function(x, y, xend, yend) annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = 0.35)
bus <- cx$xm[6:9]
t1 <- as.character(cand$symbol[cand$tier == "tier 1"])
fig1 <- ggplot(cx) +
  geom_rect(aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill), colour = "grey25", linewidth = 0.3) +
  scale_fill_identity() +
  geom_text(aes(xm, y1 - 3.6, label = head), fontface = "bold", size = 3, family = "sans") +
  geom_text(aes(xm, (y0 + y1 - 5) / 2, label = body), size = 2.85, lineheight = 0.95, family = "sans") +
  annotate("text", x = cx$xm[10], y = 13, size = 2.85, family = "sans",
           label = "Robust to composition adjustment, not shared with AD or HD") +
  annotate("text", x = cx$xm[10], y = 8.6, size = 2.85, family = "sans", parse = TRUE,
           label = sprintf("'Tier 1 (both methods): '*italic('%s')", paste(t1, collapse = ", "))) +
  annotate("text", x = cx$xm[10], y = 4.6, size = 2.85, family = "sans",
           label = sprintf("Tier 2 (one method): %d genes", sum(cand$tier == "tier 2"))) +
  annotate("rect", xmin = 59, xmax = 173, ymin = 94.5, ymax = 119.5, fill = NA, colour = "grey45",
           linewidth = 0.3, linetype = "dashed") +
  arrow_seg(50, 107, 59, 107) + arrow_seg(cx$xm[2], 97, cx$xm[2], 88) + arrow_seg(cx$xm[3], 97, cx$xm[3], 88) +
  arrow_seg(62, 78, 54, 78) + line_seg(cx$xm[5], 68, cx$xm[5], 62) + line_seg(min(bus), 62, max(bus), 62) +
  arrow_seg(bus[1], 62, bus[1], 56) + arrow_seg(bus[2], 62, bus[2], 56) +
  arrow_seg(bus[3], 62, bus[3], 56) + arrow_seg(bus[4], 62, bus[4], 56) +
  arrow_seg(cx$xm[8], 30, cx$xm[8], 21) + arrow_seg(cx$xm[9], 30, cx$xm[9], 21) +
  coord_fixed(xlim = c(0, 174), ylim = c(0, 120), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
save_fig(fig1, "Fig1_study_design", full_width, 120 / 25.4)

volcano <- function(lfc, p, fdr, sym) {
  d <- data.frame(lfc, p, fdr, sym)
  d <- d[!is.na(d$p) & !is.na(d$lfc), ]
  d$cls <- ifelse(!is.na(d$fdr) & d$fdr < 0.05, ifelse(d$lfc > 0, "Up", "Down"), "n.s.")
  top <- do.call(rbind, lapply(c("Up", "Down"), function(k) {
    x <- d[d$cls == k & !is.na(d$sym), ]; head(x[order(x$p), ], 3) }))
  ggplot(d, aes(lfc, -log10(p), colour = cls)) +
    geom_point(size = 0.35, alpha = 0.6, stroke = 0) +
    geom_text_repel(data = top, aes(label = sym), size = 2.85, colour = "black", fontface = "italic",
                    segment.size = 0.2, min.segment.length = 0,
                    nudge_x = ifelse(top$lfc > 0, 1, -1) * 0.12 * diff(range(d$lfc)),
                    ylim = c(0.3 * max(-log10(d$p)), NA), box.padding = 0.4, force = 2,
                    max.overlaps = Inf, seed = 1, bg.color = "white", bg.r = 0.15) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.15))) +
    scale_colour_manual(values = c(Up = col_up, Down = col_down, n.s. = col_ns), guide = "none") +
    annotate("text", x = max(d$lfc), y = 0, hjust = 1, vjust = -0.6, size = 2.85, colour = col_up,
             label = paste(fmt(sum(d$cls == "Up")), "up")) +
    annotate("text", x = min(d$lfc), y = 0, hjust = 0, vjust = -0.6, size = 2.85, colour = col_down,
             label = paste(fmt(sum(d$cls == "Down")), "down")) +
    labs(x = "log2 fold change", y = expression(-log[10]~italic(P)))
}
f2a <- volcano(tab_a$logFC, tab_a$P.Value, tab_a$adj.P.Val, tab_a$gene)
f2b <- volcano(tab_b$log2FoldChange, tab_b$pvalue, tab_b$padj, tab_b$symbol)
mc <- m; mc$cls <- ifelse(mc$repro, ifelse(mc$z_meta > 0, "Up", "Down"), "Not reproducible")
f2c <- ggplot(mc[order(mc$repro), ], aes(zA, zB, colour = cls)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(size = 0.35, alpha = 0.6, stroke = 0) +
  scale_colour_manual(values = c(Up = col_up, Down = col_down, "Not reproducible" = col_ns),
                      breaks = c("Up", "Down"), name = NULL) +
  annotate("text", x = min(mc$zA), y = max(mc$zB), hjust = 0, vjust = 1, size = 2.85,
           label = sprintf("%s reproducible genes\nSpearman rho = %.2f", fmt(length(R)),
                           cor(mc$zA, mc$zB, method = "spearman"))) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "z, microarray", y = "z, RNA-seq") +
  inside_legend(c(0.98, 0.04), c(1, 0))
save_fig((f2a | f2b | f2c) + plot_annotation(tag_levels = "a"), "Fig2_signature", full_width, 2.6)

go_plot <- function(g, col) {
  g <- head(g[order(g$p.adjust), ], 8)
  g$Description <- factor(wrap(g$Description), levels = rev(wrap(g$Description)))
  ggplot(g, aes(-log10(p.adjust), Description)) +
    geom_segment(aes(x = 0, xend = -log10(p.adjust), yend = Description), colour = col, linewidth = 0.6) +
    geom_point(colour = col, size = 1.6) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08)), breaks = scales::breaks_pretty(4)) +
    labs(x = expression(-log[10]~FDR), y = NULL) +
    theme(axis.text.y = element_text(lineheight = 0.8))
}
hl <- hsig
hl$set <- sub("^HALLMARK ", "", gsub("_", " ", hl$pathway))
hl$set <- factor(hl$set, levels = hl$set[order((hl$NES_array + hl$NES_rnaseq) / 2)])
hl <- rbind(data.frame(set = hl$set, NES = hl$NES_array, cohort = "GSE124571"),
            data.frame(set = hl$set, NES = hl$NES_rnaseq, cohort = "GSE214373"))
f3c <- ggplot(hl, aes(NES, set)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_line(aes(group = set), colour = "grey70", linewidth = 0.4) +
  geom_point(aes(colour = cohort, shape = cohort), size = 1.5) +
  scale_colour_manual(values = col_cohort, labels = c("Microarray", "RNA-seq"), name = NULL) +
  scale_shape_manual(values = c(16, 17), labels = c("Microarray", "RNA-seq"), name = NULL) +
  labs(x = "Normalized enrichment score (NES)", y = NULL) +
  theme(legend.position = "top", legend.justification = "right")
save_fig((go_plot(go_up, col_up) | go_plot(go_down, col_down)) / f3c + plot_layout(heights = c(1.2, 1.3)) +
           plot_annotation(tag_levels = "a"), "Fig3_pathways", full_width, 7.6)

f4a <- ggplot(perm, aes(n_repro)) +
  geom_histogram(bins = 30, fill = "grey60", colour = "white", linewidth = 0.2, na.rm = TRUE) +
  geom_vline(xintercept = length(R), colour = "black", linewidth = 0.5) +
  annotate("text", x = length(R), y = Inf, hjust = 1.05, vjust = 1.5, size = 2.85,
           label = sprintf("Observed\n%s genes", fmt(length(R)))) +
  log1p_x(breaks = c(0, 10, 100, 1000), labels = c("0", "10", "100", "1k"), limits = c(-0.5, length(R) * 1.6)) +
  labs(x = "Reproducible genes (label permutations)", y = "Permutations")
lo <- loo[loo$analysis != "without_extremes", ]
lo$sample <- sub("^drop_", "", lo$analysis)
lo$cohort <- extreme$cohort[match(lo$sample, extreme$sample)]
lo$extreme <- lo$sample %in% extreme$sample[extreme$extreme]
f4b <- ggplot(lo, aes(cohort_short[cohort], n_repro, colour = cohort)) +
  geom_hline(yintercept = length(R), linetype = "dashed", linewidth = 0.3) +
  geom_point(aes(shape = extreme), position = position_jitter(width = 0.15, height = 0, seed = 2), size = 1.4) +
  scale_colour_manual(values = col_cohort, guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c(`FALSE` = "Other", `TRUE` = "Extreme sample (Z.k < -2)"), name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Cohort of the removed sample", y = "Reproducible genes") +
  theme(legend.position = "bottom")
val_plot <- function(v) {
  v <- v[v$repro, ]
  v$conc <- ifelse(sign(v$logFC) == sign(v$z_meta), "Same direction", "Opposite")
  ggplot(v, aes(z_meta, logFC, colour = conc)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_point(size = 1, alpha = 0.8) +
    scale_colour_manual(values = c("Same direction" = "grey20", Opposite = "#EE7733"), name = NULL) +
    annotate("text", x = min(v$z_meta), y = max(v$logFC), hjust = 0, vjust = 1, size = 2.85,
             label = sprintf("%d of %d\nconcordant (%.0f%%)", sum(v$conc == "Same direction"), nrow(v),
                             100 * mean(v$conc == "Same direction"))) +
    labs(x = "Meta-analysis z (discovery)", y = "log2 FC (GSE160208)") +
    theme(legend.position = "bottom")
}
save_fig((f4a | f4b) / (val_plot(v_fc$genes) | val_plot(v_cb$genes)) + plot_annotation(tag_levels = "a"),
         "Fig4_robustness_replication", full_width, 5.6)

pl <- do.call(rbind, lapply(names(type_lab), function(ct)
  data.frame(cohort = cohort_lab[props$cohort], group = props$group, type = type_lab[[ct]], prop = props[[ct]])))
pl$type <- factor(pl$type, levels = type_lab)
f5a <- ggplot(pl, aes(type, 100 * prop, colour = group)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7, seed = 3),
             size = 1.1, alpha = 0.85) +
  stat_summary(aes(group = group), fun = median, fun.min = median, fun.max = median, geom = "crossbar",
               width = 0.3, linewidth = 0.3, position = position_dodge(width = 0.7), show.legend = FALSE) +
  facet_wrap(~ cohort) +
  scale_x_discrete(labels = function(x) sub("Oligodendrocytes", "Oligo-\ndendrocytes", x)) +
  scale_colour_manual(values = col_grp, name = NULL) +
  labs(x = NULL, y = "Estimated proportion (%)") +
  theme(legend.position = "top", legend.justification = "left")
dc <- res_deconv$main
dc$kept <- ifelse(dc$nominal, "Retained after adjustment", "Lost")
f5b <- ggplot(dc[order(dc$nominal), ], aes(z_meta, z_meta_adj, colour = kept)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(size = 0.6, alpha = 0.7, stroke = 0) +
  scale_colour_manual(values = c("Retained after adjustment" = "black", Lost = "grey70"), name = NULL) +
  coord_cartesian(ylim = range(c(dc$z_meta, dc$z_meta_adj))) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Meta-analysis z, unadjusted", y = "Meta-analysis z, adjusted") +
  inside_legend(c(0.02, 0.98), c(0, 1))
counts <- data.frame(step = c("Reproducible signature", "Retained, marker adjustment", "Retained, deconvolution",
                              "Retained by both"),
                     n = c(length(R), length(kept_markers), length(kept_deconv), length(core_entrez)))
counts$step <- factor(counts$step, levels = rev(counts$step))
f5c <- ggplot(counts, aes(n, step)) +
  geom_segment(aes(x = 1, xend = n, yend = step), colour = "grey60", linewidth = 0.5) +
  geom_point(size = 2) +
  geom_text(aes(label = fmt(n)), hjust = 0, nudge_x = 0.12, size = 2.85) +
  scale_x_log10(limits = c(1, length(R) * 4), breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1k")) +
  labs(x = "Genes (log scale)", y = NULL)
save_fig(f5a / (f5b | f5c) + plot_layout(heights = c(1.1, 1)) + plot_annotation(tag_levels = "a"),
         "Fig5_composition", full_width, 5.4)

overlap_plot <- function(tcol, fcol, name) {
  x <- overlap_genes
  x$sig <- x[[fcol]] < 0.05 & sign(x[[tcol]]) == sign(x$z_meta)
  ggplot(x[order(x$sig), ], aes(z_meta, .data[[tcol]], colour = sig)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_point(size = 0.5, alpha = 0.6, stroke = 0) +
    scale_colour_manual(values = c(`TRUE` = "grey20", `FALSE` = "grey75"), guide = "none") +
    annotate("text", x = min(x$z_meta), y = max(x[[tcol]]), hjust = 0, vjust = 1, size = 2.85,
             label = sprintf("%.0f%% shared\nSpearman rho = %.2f", 100 * mean(x$sig),
                             cor(x$z_meta, x[[tcol]], method = "spearman"))) +
    labs(x = "sCJD meta-analysis z", y = paste0("t, ", name, " vs controls"))
}
cat_lab <- c("AD and HD" = "Shared with AD and HD", "AD only" = "Shared with AD only",
             "HD only" = "Shared with HD only", opposite = "Opposite direction in AD or HD",
             none = "No change in AD or HD")
opp6 <- with(overlap_genes, category == "none" &
  ((fdr_AD < 0.05 & sign(t_AD) != sign(z_meta)) | (fdr_HD < 0.05 & sign(t_HD) != sign(z_meta))))
ct <- as.data.frame(table(factor(ifelse(opp6 %in% TRUE, "opposite", overlap_genes$category), levels = names(cat_lab))))
names(ct) <- c("cat", "n")
ct$cat <- factor(cat_lab[as.character(ct$cat)], levels = rev(cat_lab))
f6c <- ggplot(ct, aes(n, cat)) +
  geom_col(fill = "grey45", width = 0.6) +
  geom_text(aes(label = fmt(n)), hjust = -0.2, size = 2.85) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Reproducible sCJD genes", y = NULL)
save_fig((overlap_plot("t_AD", "fdr_AD", "Alzheimer's disease") | overlap_plot("t_HD", "fdr_HD", "Huntington's disease")) /
           free(f6c) + plot_layout(heights = c(1.6, 1)) + plot_annotation(tag_levels = "a"),
         "Fig6_disease_overlap", full_width, 5.0)

ss <- subtype_score[subtype_score$region == "FC", ]
ss$grp <- ifelse(ss$dx == "CT", "Control", paste0(ss$codon129, ss$PrPSc_type))
lev <- c("Control", "MM1", "MV1", "MM1+2", "MV1+2", "MV2", "VV2")
lev <- c(intersect(lev, unique(ss$grp)), setdiff(sort(unique(ss$grp)), lev))
ss$grp <- factor(ss$grp, levels = lev, labels = paste0(lev, "\nn = ", table(factor(ss$grp, levels = lev))))
ss$type <- factor(ifelse(ss$dx == "CT", "Control", paste("Type", ss$PrPSc_type)),
                  levels = c("Control", "Type 1", "Type 1+2", "Type 2"))
fs1 <- ggplot(ss, aes(grp, score, colour = type)) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar",
               width = 0.55, linewidth = 0.35, colour = "grey25") +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.6, alpha = 0.9) +
  scale_colour_manual(values = c(Control = "grey60", "Type 1" = "#E69F00", "Type 1+2" = "#CC79A7",
                                 "Type 2" = "#009E73"), drop = TRUE, name = "PrPSc") +
  scale_y_continuous(expand = expansion(mult = 0.08)) +
  labs(x = NULL, y = "Signature score (z, up \u2212 down)") +
  theme(legend.position = "top", legend.justification = "left")
save_fig(fs1, "FigS1_subtype_score", 84 / 25.4, 70 / 25.4)

cmp <- do.call(rbind, lapply(c("neu", "ast", "mic"), function(k) rbind(
  data.frame(cohort = cohort_lab[["GSE124571"]], group = as.character(grp_a), type = type_lab[[k]],
             dtangle = prop_a[, k], bretigea = spv_a[rownames(prop_a), k]),
  data.frame(cohort = cohort_lab[["GSE214373"]], group = as.character(grp_b), type = type_lab[[k]],
             dtangle = prop_b[, k], bretigea = spv_b[rownames(prop_b), k]))))
cmp$type <- factor(cmp$type, levels = type_lab[1:3])
rh <- do.call(rbind, lapply(split(cmp, list(cmp$cohort, cmp$type), drop = TRUE), function(x)
  data.frame(cohort = x$cohort[1], type = x$type[1],
             lab = sprintf("rho = %.2f", cor(x$dtangle, x$bretigea, method = "spearman")))))
fs2 <- ggplot(cmp, aes(bretigea, 100 * dtangle, colour = group)) +
  geom_point(size = 1.1) +
  geom_text(data = rh, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.1, vjust = 1.4, size = 2.85) +
  facet_grid(cohort ~ type, scales = "free") +
  scale_colour_manual(values = col_grp, name = NULL) +
  labs(x = "Marker-based score (BRETIGEA)", y = "Deconvolution estimate (%, dtangle)") +
  theme(legend.position = "top", legend.justification = "left")
save_fig(fs2, "FigS2_composition_methods", full_width, 4.4)

md5 <- data.frame(file = list.files("data", recursive = TRUE))
md5 <- md5[!grepl("/raw/", md5$file), , drop = FALSE]
md5$md5 <- unname(tools::md5sum(file.path("data", md5$file)))
out(md5, "input_md5.csv")
writeLines(capture.output(sessionInfo()), file.path("results", "sessionInfo.txt"))

rev_ids <- c(R1 = "effect attenuation after composition adjustment",
             R2 = "multicollinearity between group and composition covariates",
             R3 = "circularity between BRETIGEA markers and the signature",
             R4 = "FDR after composition adjustment",
             R5 = "standardized effect size (Hedges g) and its meta-analysis",
             R6 = "core genes in Alzheimer's and Huntington's disease with 95% CI",
             R7 = "leave-one-out stability of the adjusted candidates",
             R8 = "Hallmark GSEA after composition adjustment",
             R9 = "age and post-mortem interval in GSE214373",
             R10 = "NanoString label permutation",
             FigS3 = "Figure S3, effect attenuation",
             FigS4 = "Figure S4, Hedges g forest plot",
             outputs = "revision workbook and key numbers")
rev_res <- list()
rev_errors <- new.env()
rev_fail <- function(id) {
  handler <- failed(if (id %in% names(rev_ids)) paste0(id, " (", rev_ids[[id]], ")") else id)
  function(e) {
    assign(id, conditionMessage(e), envir = rev_errors)
    handler(e)
  }
}
rev_msg <- function(id) {
  k <- ls(rev_errors)
  k <- k[k == id | startsWith(k, paste0(id, ":"))]
  if (!length(k)) return("")
  paste(paste0(k, ": ", vapply(k, function(x) get(x, envir = rev_errors), "")), collapse = " | ")
}
rev_status_table <- function() {
  s <- data.frame(analysis = names(rev_ids), description = unname(rev_ids))
  s$status <- ifelse(s$analysis %in% names(rev_res), "ran", "failed")
  s$errors <- unname(vapply(s$analysis, rev_msg, ""))
  s$status[s$status == "ran" & s$errors != ""] <- "ran, with partial failures"
  s
}
rev_main <- c(markers_main = "BRETIGEA marker scores", deconv_main = "dtangle, GSE67835 reference",
              lake_qn_main = "dtangle, GSE97930 frontal reference, quantile normalization",
              lake_no_qn_main = "dtangle, GSE97930 frontal reference, no quantile normalization")
rev_cohorts <- c(A = "GSE124571", B = "GSE214373")
rev_focus <- c("POLR2A", "INCA1")
rev_core_sym <- m$symbol[match(core_entrez, m$entrez)]
rev_log10_to_log2 <- log2(10)
rev_cache <- new.env()
rev_scenario_cov <- function(k) {
  if (k == "markers_main")
    return(list(a = spv_a[, adj_markers$main, drop = FALSE], b = spv_b[, adj_markers$main, drop = FALSE]))
  if (k == "deconv_main")
    return(list(a = prop_a[colnames(ex_a), adj_deconv$main, drop = FALSE],
                b = prop_b[colnames(cts), adj_deconv$main, drop = FALSE]))
  s <- lake_scenarios[[sub("^lake_", "", k)]]
  if (is.null(s)) stop("unknown scenario ", k)
  list(a = prop_lake[[s[[1]]]]$a[colnames(ex_a), s[[2]], drop = FALSE],
       b = prop_lake[[s[[1]]]]$b[colnames(cts), s[[2]], drop = FALSE])
}
rev_scenario_res <- function(k) switch(k, markers_main = res_markers$main, deconv_main = res_deconv$main,
                                       lake_qn_main = res_lake$qn_main, lake_no_qn_main = res_lake$no_qn_main)
rev_meta_main <- function(k) {
  if (!exists(k, envir = rev_cache, inherits = FALSE)) {
    cv <- rev_scenario_cov(k)
    assign(k, run_meta(ex_a, grp_a, cts, grp_b, cv$a, cv$b), envir = rev_cache)
  }
  get(k, envir = rev_cache, inherits = FALSE)
}
rev_criteria <- function(mp) {
  ma <- mp[, c("entrez", "lfc_A", "p_A", "lfc_B", "p_B", "z_meta", "p_meta")]
  colnames(ma)[-1] <- paste0(colnames(ma)[-1], "_adj")
  x <- merge(m[m$repro, c("entrez", "symbol", "lfc_A", "lfc_B", "z_meta")], ma, by = "entrez")
  x$fdr_adj <- p.adjust(x$p_meta_adj, "BH")
  x$same_direction <- sign(x$lfc_A_adj) == sign(x$lfc_A) & sign(x$lfc_B_adj) == sign(x$lfc_B)
  x$nominal <- x$same_direction & x$p_A_adj < 0.05 & x$p_B_adj < 0.05
  x$fdr <- x$same_direction & x$fdr_adj < 0.05 & sign(x$z_meta_adj) == sign(x$z_meta)
  x
}
rev_q <- function(v, p) {
  v <- v[is.finite(v)]
  if (length(v)) unname(quantile(v, p)) else NA_real_
}
rev_ci <- function(est, lo, hi, d = 2)
  ifelse(is.na(est), NA_character_, sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), est, lo, hi))
rev_kv <- function(item, value) data.frame(item = item, value = as.character(value))
rev_bind <- function(l) {
  l <- Filter(function(d) is.data.frame(d) && nrow(d) > 0, l)
  if (!length(l)) return(data.frame())
  cols <- unique(unlist(lapply(l, names)))
  x <- do.call(rbind, lapply(l, function(d) {
    d[setdiff(cols, names(d))] <- NA
    d[cols]
  }))
  rownames(x) <- NULL
  x
}
rev_gene_status <- function(x, sym, flag = "nominal") {
  i <- match(sym, x$symbol)
  ifelse(is.na(i), "not in table", ifelse(x[[flag]][i] %in% TRUE, "retained", "not retained"))
}
rev_bretigea_used <- function(x, n = 50) {
  mk <- data.frame(markers = as.character(markers_df_human_brain$markers), cell = as.character(markers_df_human_brain$cell))
  rev_bind(lapply(unique(mk$cell), function(ct) {
    g <- mk$markers[mk$cell == ct]
    g <- g[g %in% rownames(x)]
    g <- g[vapply(g, function(s) sum(x[s, ] > 0) > 0, logical(1))]
    data.frame(cell_type = rep(ct, min(n, length(g))), marker = head(g, n))
  }))
}
rev_hedges <- function(x, grp) {
  i1 <- grp == "sCJD"
  i0 <- grp == "Control"
  n1 <- sum(i1)
  n0 <- sum(i0)
  sp <- sqrt(((n1 - 1) * apply(x[, i1, drop = FALSE], 1, var) + (n0 - 1) * apply(x[, i0, drop = FALSE], 1, var)) /
               (n1 + n0 - 2))
  d <- (rowMeans(x[, i1, drop = FALSE]) - rowMeans(x[, i0, drop = FALSE])) / sp
  j <- 1 - 3 / (4 * (n1 + n0) - 9)
  data.frame(n_sCJD = n1, n_control = n0, J = j, d = unname(d), g = unname(j * d),
             var_g = unname(j^2 * ((n1 + n0) / (n1 * n0) + d^2 / (2 * (n1 + n0)))))
}
rev_pool <- function(g, v) {
  w <- 1 / v
  sw <- rowSums(w)
  fe <- rowSums(w * g) / sw
  se_fe <- sqrt(1 / sw)
  q <- rowSums(w * (g - fe)^2)
  df <- ncol(g) - 1
  tau2 <- pmax(0, (q - df) / (sw - rowSums(w^2) / sw))
  wr <- 1 / (v + tau2)
  re <- rowSums(wr * g) / rowSums(wr)
  se_re <- sqrt(1 / rowSums(wr))
  z <- qnorm(0.975)
  data.frame(g_fixed = fe, se_fixed = se_fe, ci_low_fixed = fe - z * se_fe, ci_high_fixed = fe + z * se_fe,
             p_fixed = 2 * pnorm(-abs(fe / se_fe)), Q = q, p_Q = pchisq(q, df, lower.tail = FALSE),
             I2 = 100 * pmax(0, (q - df) / q), tau2 = tau2, g_random = re, se_random = se_re,
             ci_low_random = re - z * se_re, ci_high_random = re + z * se_re, p_random = 2 * pnorm(-abs(re / se_re)))
}
rev_gsea <- function(z, ids) {
  s <- setNames(z, ids)
  s <- s[!duplicated(names(s))]
  set.seed(seed)
  as.data.frame(fgsea(hm_sets, sort(s, decreasing = TRUE), minSize = 15, nproc = 1))
}
rev_num1 <- function(v) {
  s <- trimws(as.character(v))
  n <- regmatches(s, gregexpr("[0-9]+(\\.[0-9]+)?|\\.[0-9]+", s))
  bad <- lengths(n) != 1
  if (any(bad)) stop("values without exactly one number: ", paste(unique(s[bad]), collapse = ", "))
  as.numeric(unlist(n))
}
rev_pmi_hours <- function(v) {
  s <- tolower(trimws(as.character(v)))
  h <- rev_num1(s)
  h <- ifelse(grepl("d", s), 24 * h, h)
  h[grepl("^<\\s*0?\\.5\\s*h", s)] <- 0.5
  h
}

rev_res$R1 <- tryCatch(local({
  sig <- m[m$repro, c("entrez", "symbol", "lfc_A", "stat_A", "lfc_B", "stat_B", "z_meta")]
  genes <- list()
  summ <- list()
  check <- list()
  for (k in names(rev_main)) {
    mp <- rev_meta_main(k)
    adj <- mp[, c("entrez", "lfc_A", "stat_A", "p_A", "lfc_B", "stat_B", "p_B", "z_meta", "p_meta", "fdr_meta")]
    colnames(adj)[-1] <- paste0(colnames(adj)[-1], "_adj")
    names(adj)[names(adj) == "fdr_meta_adj"] <- "fdr_meta_adj_genome_wide"
    x <- merge(sig, adj, by = "entrez")
    crit <- rev_criteria(mp)
    x$retained_nominal <- crit$nominal[match(x$entrez, crit$entrez)]
    x$retained_fdr <- crit$fdr[match(x$entrez, crit$entrez)]
    for (co in names(rev_cohorts)) {
      l0 <- x[[paste0("lfc_", co)]]
      l1 <- x[[paste0("lfc_", co, "_adj")]]
      s0 <- l0 / x[[paste0("stat_", co)]]
      s1 <- l1 / x[[paste0("stat_", co, "_adj")]]
      x[[paste0("ratio_abs_", co)]] <- abs(l1) / abs(l0)
      x[[paste0("ratio_signed_", co)]] <- l1 / l0
      x[[paste0("lost_more_than_half_", co)]] <- l1 / l0 < 0.5
      x[[paste0("same_sign_", co)]] <- sign(l1) == sign(l0)
      x[[paste0("se_", co)]] <- s0
      x[[paste0("se_adj_", co)]] <- s1
      x[[paste0("se_ratio_", co)]] <- s1 / s0
    }
    x$scenario <- k
    x$core <- x$entrez %in% core_entrez
    genes[[k]] <- x
    for (co in names(rev_cohorts)) for (gs in c("signature", "core")) {
      y <- if (gs == "core") x[x$core, ] else x
      r <- y[[paste0("ratio_abs_", co)]]
      se <- y[[paste0("se_ratio_", co)]]
      summ[[length(summ) + 1]] <- data.frame(
        scenario = k, cohort = rev_cohorts[[co]], genes = gs, n = nrow(y),
        median_ratio = rev_q(r, 0.5), q1_ratio = rev_q(r, 0.25), q3_ratio = rev_q(r, 0.75),
        iqr_ratio = rev_q(r, 0.75) - rev_q(r, 0.25),
        pct_lost_more_than_half = 100 * mean(y[[paste0("lost_more_than_half_", co)]], na.rm = TRUE),
        pct_same_sign = 100 * mean(y[[paste0("same_sign_", co)]], na.rm = TRUE),
        median_se_ratio = rev_q(se, 0.5), q1_se_ratio = rev_q(se, 0.25), q3_se_ratio = rev_q(se, 0.75))
    }
    orig <- rev_scenario_res(k)
    check[[k]] <- data.frame(
      scenario = k, description = rev_main[[k]], signature_genes = nrow(sig), with_adjusted_estimates = nrow(x),
      retained_nominal = sum(crit$nominal), retained_nominal_original = if (is.null(orig)) NA else sum(orig$nominal),
      identical_to_original = !is.null(orig) && identical(sort(crit$entrez[crit$nominal]), sort(orig$entrez[orig$nominal])))
  }
  pg <- rev_bind(genes)
  front <- c("scenario", "entrez", "symbol", "core", "z_meta", "z_meta_adj", "p_meta_adj", "fdr_meta_adj_genome_wide",
             "retained_nominal", "retained_fdr")
  pg <- pg[, c(front, setdiff(names(pg), front))]
  sm <- rev_bind(summ)
  key <- list()
  for (k in c("markers_main", "deconv_main")) for (co in names(rev_cohorts)) {
    s <- sm[sm$scenario == k & sm$cohort == rev_cohorts[[co]] & sm$genes == "signature", ]
    key[[length(key) + 1]] <- rev_kv(
      paste0("R1 ", k, ", ", rev_cohorts[[co]], ": ", c("median |adjusted| / |unadjusted| log2FC (IQR)",
                                                         "% of genes losing more than half of the effect",
                                                         "median SE ratio adjusted / unadjusted (IQR)")),
      c(rev_ci(s$median_ratio, s$q1_ratio, s$q3_ratio), round(s$pct_lost_more_than_half, 1),
        rev_ci(s$median_se_ratio, s$q1_se_ratio, s$q3_se_ratio)))
  }
  list(tables = list(summary = sm, reproduction_of_original_adjustment = rev_bind(check), per_gene = pg),
       key = rev_bind(key))
}), error = rev_fail("R1"))

rev_res$FigS3 <- tryCatch(local({
  pg <- rev_res$R1$tables$per_gene
  if (is.null(pg)) stop("R1 did not run")
  sm <- rev_res$R1$tables$summary
  meth <- c(markers_main = "adjusted for marker scores", deconv_main = "adjusted for deconvolution")
  plat <- c(A = "microarray", B = "RNA-seq")
  panels <- list()
  for (k in names(meth)) for (co in names(rev_cohorts)) {
    x <- pg[pg$scenario == k, ]
    d <- data.frame(x = x[[paste0("lfc_", co)]], y = x[[paste0("lfc_", co, "_adj")]],
                    dir = ifelse(x$z_meta > 0, "Up", "Down"), core = x$core, symbol = x$symbol)
    lim <- range(c(d$x, d$y), na.rm = TRUE)
    s <- sm[sm$scenario == k & sm$cohort == rev_cohorts[[co]] & sm$genes == "signature", ]
    panels[[length(panels) + 1]] <- ggplot(d, aes(x, y)) +
      geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
      geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey30") +
      geom_point(data = d[!d$core, ], aes(colour = dir), size = 0.5, alpha = 0.45, stroke = 0) +
      geom_point(data = d[d$core, ], shape = 21, fill = "black", colour = "white", size = 1.7, stroke = 0.3) +
      geom_text_repel(data = d[d$core, ], aes(label = symbol), size = 2.6, fontface = "italic", segment.size = 0.2,
                      min.segment.length = 0, box.padding = 0.35, max.overlaps = Inf, seed = seed,
                      bg.color = "white", bg.r = 0.15) +
      annotate("text", x = lim[1], y = lim[2], hjust = 0, vjust = 1, size = 2.6,
               label = sprintf("Median |adjusted|/|unadjusted| = %.2f\n%.0f%% lost more than half",
                               s$median_ratio, s$pct_lost_more_than_half)) +
      scale_colour_manual(values = c(Up = col_up, Down = col_down),
                          labels = c(Up = "Up in signature", Down = "Down in signature"), name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
      coord_equal(xlim = lim, ylim = lim) +
      labs(x = paste0("log2 FC, unadjusted (", plat[[co]], ")"), y = paste0("log2 FC, ", meth[[k]]))
  }
  g <- wrap_plots(panels, ncol = 2) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(legend.position = "bottom")
  save_fig(g, "FigS3_effect_attenuation", full_width, 7.2)
  TRUE
}), error = rev_fail("FigS3"))

rev_res$R2 <- tryCatch(local({
  rows <- list()
  for (k in names(rev_main)) {
    cv <- rev_scenario_cov(k)
    for (co in names(rev_cohorts)) {
      z <- as.matrix(cv[[tolower(co)]])
      g <- if (co == "A") grp_a else grp_b
      y <- as.numeric(g == "sCJD")
      r2 <- summary(lm(y ~ z))$r.squared
      X <- model.matrix(~ ., data.frame(scale(z), grp = g))
      rho <- vapply(colnames(z), function(j) cor(z[, j], y, method = "spearman"), numeric(1))
      rows[[length(rows) + 1]] <- data.frame(
        scenario = k, description = rev_main[[k]], cohort = rev_cohorts[[co]], n = nrow(z),
        covariates = paste(colnames(z), collapse = "+"), R2_group_on_covariates = r2, VIF_group = 1 / (1 - r2),
        condition_number = kappa(X, exact = TRUE), as.list(setNames(rho, paste0("spearman_group_", colnames(z)))))
    }
  }
  tab <- rev_bind(rows)
  list(tables = list(collinearity = tab),
       key = rev_bind(list(
         rev_kv(paste0("R2 ", tab$scenario, ", ", tab$cohort, ": VIF of group"), round(tab$VIF_group, 2)),
         rev_kv(paste0("R2 ", tab$scenario, ", ", tab$cohort, ": condition number of the design"),
                round(tab$condition_number, 1)))))
}), error = rev_fail("R2"))

rev_res$R3 <- tryCatch(local({
  sets <- list(signature = setdiff(m$symbol[m$repro], NA),
               retained_marker_adjustment = setdiff(m$symbol[match(kept_markers, m$entrez)], NA),
               retained_deconvolution = setdiff(m$symbol[match(kept_deconv, m$entrez)], NA),
               core = setdiff(rev_core_sym, NA))
  mk <- data.frame(markers = as.character(markers_df_human_brain$markers), cell = as.character(markers_df_human_brain$cell))
  types <- unique(mk$cell)
  used <- list(GSE124571 = rev_bretigea_used(to_symbol(ex_a)), GSE214373 = rev_bretigea_used(to_symbol(vsd_ent)),
               `BRETIGEA list, top 50` = rev_bind(lapply(types, function(ct)
                 data.frame(cell_type = ct, marker = head(mk$markers[mk$cell == ct], 50)))))
  main_lab <- paste0("main (", paste(adj_markers$main, collapse = "+"), ")")
  groups <- c(setNames(as.list(types), types), setNames(list(adj_markers$main, types), c(main_lab, "all six")))
  ov <- list()
  for (co in names(used)) for (gr in names(groups)) {
    x <- unique(used[[co]]$marker[used[[co]]$cell_type %in% groups[[gr]]])
    ov[[length(ov) + 1]] <- data.frame(
      markers_from = co, cell_types = gr, n_markers = length(x),
      signature_genes = length(intersect(sets$signature, x)),
      retained_marker_adjustment = length(intersect(sets$retained_marker_adjustment, x)),
      retained_deconvolution = length(intersect(sets$retained_deconvolution, x)),
      core_genes = length(intersect(sets$core, x)),
      core_genes_that_are_markers = paste(sort(intersect(sets$core, x)), collapse = ", "),
      retained_genes_that_are_markers = paste(sort(intersect(union(sets$retained_marker_adjustment,
                                                                   sets$retained_deconvolution), x)), collapse = ", "),
      signature_genes_that_are_markers = paste(sort(intersect(sets$signature, x)), collapse = ", "))
  }
  ov <- rev_bind(ov)
  ul <- rev_bind(lapply(names(used), function(co) data.frame(markers_from = co, used[[co]],
                                                            in_signature = used[[co]]$marker %in% sets$signature,
                                                            core = used[[co]]$marker %in% sets$core)))
  tabs <- list(marker_overlap = ov)
  sel <- ov$markers_from %in% rev_cohorts & ov$cell_types %in% c(main_lab, "all six")
  key <- list(rev_kv(paste0("R3a ", ov$markers_from[sel], " BRETIGEA markers, ", ov$cell_types[sel], " (n = ",
                            ov$n_markers[sel], "): signature / retained, markers / retained, deconvolution / core"),
                     paste(ov$signature_genes[sel], ov$retained_marker_adjustment[sel], ov$retained_deconvolution[sel],
                           ov$core_genes[sel], sep = " / ")))
  sens <- tryCatch({
    sym_b <- unname(mapIds(org.Hs.eg.db, rownames(cts), "SYMBOL", "ENSEMBL", multiVals = "first"))
    drop <- union(sets$signature, setdiff(sym_b[unname(ens2ent[rownames(cts)]) %in% R], NA))
    xa <- to_symbol(ex_a[!rownames(ex_a) %in% R, , drop = FALSE])
    xa <- xa[!rownames(xa) %in% drop, , drop = FALSE]
    xb <- to_symbol(vsd_ent[!rownames(vsd_ent) %in% R, , drop = FALSE])
    xb <- xb[!rownames(xb) %in% drop, , drop = FALSE]
    sa <- cell_scores(xa)
    sb <- cell_scores(xb)
    pa <- deconvolve(mix_a[!rownames(mix_a) %in% drop, , drop = FALSE], "microarray-gene")
    pb <- deconvolve(mix_b[!rownames(mix_b) %in% drop, , drop = FALSE], "rna-seq")
    fits <- list(markers_main = adjusted(sa[, adj_markers$main, drop = FALSE], sb[, adj_markers$main, drop = FALSE]),
                 deconv_main = adjusted(pa[colnames(ex_a), adj_deconv$main, drop = FALSE],
                                        pb[colnames(cts), adj_deconv$main, drop = FALSE]))
    orig <- list(markers_main = kept_markers, deconv_main = kept_deconv)
    summ <- rev_bind(lapply(names(fits), function(k) {
      x <- fits[[k]]
      kept <- x$entrez[x$nominal]
      data.frame(method = k, symbols_removed_from_matrices = length(drop),
                 genes_left_GSE124571 = nrow(xa), genes_left_GSE214373 = nrow(xb),
                 signature_genes = nrow(x), retained_nominal = length(kept), retained_fdr = sum(x$fdr),
                 retained_original = length(orig[[k]]), overlap_with_original = length(intersect(kept, orig[[k]])),
                 jaccard_with_original = jaccard(kept, orig[[k]]), core_retained = sum(core_entrez %in% kept),
                 as.list(setNames(rev_gene_status(x, rev_focus), rev_focus)), check.names = FALSE)
    }))
    rho <- rev_bind(c(
      lapply(adj_markers$main, function(ct) data.frame(
        method = "markers_main", cell_type = ct,
        rho_GSE124571 = cor(spv_a[, ct], sa[rownames(spv_a), ct], method = "spearman"),
        rho_GSE214373 = cor(spv_b[, ct], sb[rownames(spv_b), ct], method = "spearman"))),
      lapply(adj_deconv$main, function(ct) data.frame(
        method = "deconv_main", cell_type = ct,
        rho_GSE124571 = cor(prop_a[, ct], pa[rownames(prop_a), ct], method = "spearman"),
        rho_GSE214373 = cor(prop_b[, ct], pb[rownames(prop_b), ct], method = "spearman")))))
    core_tab <- rev_bind(lapply(names(fits), function(k) {
      x <- fits[[k]][match(core_entrez, fits[[k]]$entrez), c("p_A_adj", "p_B_adj", "z_meta_adj", "fdr_adj", "nominal", "fdr")]
      data.frame(method = k, entrez = core_entrez, symbol = rev_core_sym, x, row.names = NULL)
    }))
    list(summary = summ, covariates_vs_original = rho, core_genes = core_tab)
  }, error = rev_fail("R3:b"))
  if (!is.null(sens)) {
    tabs <- c(tabs, list(without_signature_summary = sens$summary, without_signature_covariates = sens$covariates_vs_original,
                         without_signature_core_genes = sens$core_genes))
    s <- sens$summary
    key <- c(key,
             list(rev_kv(paste0("R3b ", s$method, ", covariates without the signature genes: retained (nominal)"),
                         s$retained_nominal),
                  rev_kv(paste0("R3b ", s$method, ", covariates without the signature genes: core genes retained"),
                         paste0(s$core_retained, "/", length(core_entrez)))),
             lapply(rev_focus, function(g) rev_kv(paste0("R3b ", s$method, ", covariates without the signature genes: ", g),
                                                  s[[g]])))
  }
  tabs$markers_used <- ul
  list(tables = tabs, key = rev_bind(key))
}), error = rev_fail("R3"))

rev_res$R4 <- tryCatch(local({
  summ <- list()
  long <- list()
  for (k in names(rev_main)) {
    x <- rev_scenario_res(k)
    if (is.null(x)) {
      summ[[k]] <- data.frame(scenario = k, description = rev_main[[k]], available = FALSE)
      next
    }
    summ[[k]] <- data.frame(scenario = k, description = rev_main[[k]], available = TRUE, n_repro = nrow(x),
                            retained_nominal = sum(x$nominal), retained_fdr = sum(x$fdr),
                            retained_fdr_and_nominal = sum(x$fdr & x$nominal),
                            retained_fdr_genes = paste(sort(x$symbol[x$fdr]), collapse = ", "))
    i <- match(core_entrez, x$entrez)
    long[[k]] <- data.frame(scenario = k, entrez = core_entrez, symbol = rev_core_sym, z_meta = x$z_meta[i],
                            z_meta_adj = x$z_meta_adj[i], p_meta_adj = x$p_meta_adj[i], fdr_adj = x$fdr_adj[i],
                            retained_nominal = x$nominal[i], retained_fdr = x$fdr[i])
  }
  sm <- rev_bind(summ)
  lt <- rev_bind(long)
  wide <- data.frame(entrez = core_entrez, symbol = rev_core_sym)
  for (k in unique(lt$scenario))
    wide[[paste0("fdr_adj_", k)]] <- lt$fdr_adj[lt$scenario == k][match(core_entrez, lt$entrez[lt$scenario == k])]
  list(tables = list(summary = sm, core_genes_fdr = wide, core_genes_detail = lt),
       key = rev_kv(paste0("R4 ", sm$scenario, ": retained with FDR < 0.05"), sm$retained_fdr))
}), error = rev_fail("R4"))

rev_res$R5 <- tryCatch(local({
  ens <- m$ensembl[match(R, m$entrez)]
  if (anyNA(ens) || !all(ens %in% rownames(vsd_b))) stop("RNA-seq features of the signature genes are missing from the VST matrix")
  ha <- rev_hedges(ex_a[R, , drop = FALSE], grp_a)
  hb <- rev_hedges(vsd_b[ens, , drop = FALSE], grp_b)
  z <- qnorm(0.975)
  tab <- data.frame(entrez = R, symbol = m$symbol[match(R, m$entrez)], core = R %in% core_entrez,
                    ensembl_GSE214373 = ens, z_meta = m$z_meta[match(R, m$entrez)],
                    g_GSE124571 = ha$g, var_g_GSE124571 = ha$var_g,
                    ci_low_GSE124571 = ha$g - z * sqrt(ha$var_g), ci_high_GSE124571 = ha$g + z * sqrt(ha$var_g),
                    g_GSE214373 = hb$g, var_g_GSE214373 = hb$var_g,
                    ci_low_GSE214373 = hb$g - z * sqrt(hb$var_g), ci_high_GSE214373 = hb$g + z * sqrt(hb$var_g),
                    rev_pool(cbind(ha$g, hb$g), cbind(ha$var_g, hb$var_g)))
  design <- data.frame(cohort = unname(rev_cohorts),
                       values = c("log2 expression used in limma", "VST (blind), Ensembl feature used in DESeq2"),
                       n_sCJD = c(ha$n_sCJD[1], hb$n_sCJD[1]), n_control = c(ha$n_control[1], hb$n_control[1]),
                       J = c(ha$J[1], hb$J[1]))
  summ <- data.frame(genes = nrow(tab),
                     same_sign_in_both_cohorts = sum(sign(tab$g_GSE124571) == sign(tab$g_GSE214373)),
                     fixed_same_sign_as_meta_z = sum(sign(tab$g_fixed) == sign(tab$z_meta)),
                     fixed_CI_excludes_0 = sum(tab$ci_low_fixed > 0 | tab$ci_high_fixed < 0),
                     random_CI_excludes_0 = sum(tab$ci_low_random > 0 | tab$ci_high_random < 0),
                     median_abs_g_fixed = median(abs(tab$g_fixed)), median_I2 = median(tab$I2),
                     I2_above_50 = sum(tab$I2 > 50))
  fk <- tab[match(rev_focus, tab$symbol), ]
  core_tab <- tab[tab$core, ]
  list(tables = list(design = design, summary = summ, core_genes = core_tab[order(-core_tab$g_random), ],
                     per_gene = tab),
       key = rev_bind(list(
         rev_kv(paste0("R5 ", rev_focus, ": Hedges g, fixed effect (95% CI)"),
                rev_ci(fk$g_fixed, fk$ci_low_fixed, fk$ci_high_fixed)),
         rev_kv(paste0("R5 ", rev_focus, ": Hedges g, random effects DerSimonian-Laird (95% CI)"),
                rev_ci(fk$g_random, fk$ci_low_random, fk$ci_high_random)),
         rev_kv(paste0("R5 ", rev_focus, ": I2 (%)"), round(fk$I2, 1)))))
}), error = rev_fail("R5"))

rev_res$FigS4 <- tryCatch(local({
  d0 <- rev_res$R5$tables$core_genes
  if (is.null(d0)) stop("R5 did not run")
  if (!nrow(d0)) stop("no core genes")
  lv <- c("GSE124571 (microarray)", "GSE214373 (RNA-seq)", "Combined, fixed effect", "Combined, random effects (DL)")
  d <- rbind(data.frame(symbol = d0$symbol, src = lv[1], g = d0$g_GSE124571, lo = d0$ci_low_GSE124571, hi = d0$ci_high_GSE124571),
             data.frame(symbol = d0$symbol, src = lv[2], g = d0$g_GSE214373, lo = d0$ci_low_GSE214373, hi = d0$ci_high_GSE214373),
             data.frame(symbol = d0$symbol, src = lv[3], g = d0$g_fixed, lo = d0$ci_low_fixed, hi = d0$ci_high_fixed),
             data.frame(symbol = d0$symbol, src = lv[4], g = d0$g_random, lo = d0$ci_low_random, hi = d0$ci_high_random))
  d$symbol <- factor(d$symbol, levels = d0$symbol)
  d$src <- factor(d$src, levels = rev(lv))
  pal <- setNames(c(col_cohort[["GSE124571"]], col_cohort[["GSE214373"]], "black", "grey45"), lv)
  g <- ggplot(d, aes(g, src, colour = src, shape = src)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.45, orientation = "y") +
    geom_point(size = 1.8) +
    facet_grid(symbol ~ ., switch = "y") +
    scale_colour_manual(values = pal, breaks = lv, name = NULL) +
    scale_shape_manual(values = setNames(c(16, 16, 18, 18), lv), breaks = lv, name = NULL) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    labs(x = "Hedges g, sCJD vs control (95% CI)", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "italic", hjust = 1),
          panel.spacing.y = unit(2, "pt"), legend.position = "bottom")
  save_fig(g, "FigS4_hedges_g_forest", 120 / 25.4, 0.55 * nlevels(d$symbol) + 1.1)
  TRUE
}), error = rev_fail("FigS4"))

rev_res$R6 <- tryCatch(local({
  fits <- list(unadjusted = fit33, composition_adjusted = fit33_adj)
  rows <- list()
  for (a in names(fits)) for (dz in c("AD", "HD")) {
    tt <- topTable(fits[[a]], coef = paste0("dx", dz), number = Inf, sort.by = "none", confint = TRUE)
    i <- match(core_entrez, rownames(tt))
    rows[[length(rows) + 1]] <- data.frame(
      entrez = core_entrez, symbol = rev_core_sym, disease = dz, model = a, on_GSE33000_platform = !is.na(i),
      logFC_GSE33000_scale = tt$logFC[i], CI_low_GSE33000_scale = tt$CI.L[i], CI_high_GSE33000_scale = tt$CI.R[i],
      log2FC = tt$logFC[i] * rev_log10_to_log2, CI_low_log2FC = tt$CI.L[i] * rev_log10_to_log2,
      CI_high_log2FC = tt$CI.R[i] * rev_log10_to_log2, t = tt$t[i], P.Value = tt$P.Value[i], adj.P.Val = tt$adj.P.Val[i])
  }
  tab <- rev_bind(rows)
  models <- data.frame(model = names(fits), samples = vapply(fits, function(f) nrow(f$design), numeric(1)),
                       design_columns = vapply(fits, function(f) paste(colnames(f$design), collapse = " + "), ""),
                       scale = "GSE33000 values are log10 ratios to a common pool (Rosetta Resolver); log2FC = logFC x log2(10)")
  key <- list()
  for (g in rev_focus) for (dz in c("AD", "HD")) for (a in names(fits)) {
    x <- tab[tab$symbol %in% g & tab$disease == dz & tab$model == a, ]
    key[[length(key) + 1]] <- rev_kv(paste0("R6 ", g, ", ", dz, " vs non-demented, ", a, ": log2FC (95% CI)"),
                                     if (nrow(x)) rev_ci(x$log2FC, x$CI_low_log2FC, x$CI_high_log2FC, 3) else NA)
  }
  list(tables = list(models = models, core_genes = tab), key = rev_bind(key))
}), error = rev_fail("R6"))

rev_res$R7 <- tryCatch(local({
  sym_a <- ent2sym(rownames(ex_a))
  sym_b <- unname(mapIds(org.Hs.eg.db, rownames(cts), "SYMBOL", "ENSEMBL", multiVals = "first"))
  cov_a <- function(x) list(
    markers_main = cell_scores(to_symbol(x))[colnames(x), adj_markers$main, drop = FALSE],
    deconv_main = deconvolve(by_symbol(x, sym_a), "microarray-gene")[colnames(x), adj_deconv$main, drop = FALSE])
  cov_b <- function(x) {
    g <- grp_b[match(colnames(x), colnames(cts))]
    vs <- assay(vst(DESeqDataSetFromMatrix(x, data.frame(grp = g, row.names = colnames(x)), ~ grp), blind = TRUE))
    ve <- vs[!is.na(ens2ent[rownames(vs)]), ]
    rownames(ve) <- make.unique(unname(ens2ent[rownames(ve)]))
    ve <- ve[!grepl("\\.", rownames(ve)), ]
    list(markers_main = cell_scores(to_symbol(ve))[colnames(x), adj_markers$main, drop = FALSE],
         deconv_main = deconvolve(by_symbol(log2(t(t(x) / colSums(x)) * 1e6 + 1), sym_b),
                                  "rna-seq")[colnames(x), adj_deconv$main, drop = FALSE])
  }
  meths <- c("markers_main", "deconv_main")
  full <- lapply(setNames(meths, meths), rev_scenario_cov)
  full_a <- lapply(full, function(cv) de_array(ex_a, grp_a, cv$a))
  full_b <- lapply(full, function(cv) muffle_outliers(de_seq(cts, grp_b, cv$b)))
  full_kept <- list(markers_main = kept_markers, deconv_main = kept_deconv)
  runs <- rbind(data.frame(cohort = rev_cohorts[["A"]], sample = colnames(ex_a), group = as.character(grp_a),
                           j = seq_len(ncol(ex_a))),
                data.frame(cohort = rev_cohorts[["B"]], sample = colnames(cts), group = as.character(grp_b),
                           j = seq_len(ncol(cts))))
  rows <- list()
  kept <- list()
  for (r in seq_len(nrow(runs))) {
    j <- runs$j[r]
    s <- runs$sample[r]
    on_a <- runs$cohort[r] == rev_cohorts[["A"]]
    cv <- tryCatch(if (on_a) cov_a(ex_a[, -j]) else cov_b(cts[, -j]), error = rev_fail(paste0("R7:", s, ":covariates")))
    for (k in meths) {
      x <- if (is.null(cv)) NULL else tryCatch(rev_criteria(
        if (on_a) meta_z(de_array(ex_a[, -j], grp_a[-j], cv[[k]]), full_b[[k]], ncol(ex_a) - 1, ncol(cts))
        else meta_z(full_a[[k]], muffle_outliers(de_seq(cts[, -j], grp_b[-j], cv[[k]])), ncol(ex_a), ncol(cts) - 1)),
        error = rev_fail(paste0("R7:", s, ":", k)))
      kp <- if (is.null(x)) NULL else x$entrez[x$nominal]
      if (!is.null(kp)) kept[[paste(k, s)]] <- kp
      rows[[length(rows) + 1]] <- data.frame(
        removed_sample = s, cohort = runs$cohort[r], group = runs$group[r], method = k,
        status = if (is.null(x)) "failed" else "ok",
        signature_genes = if (is.null(x)) NA else nrow(x),
        retained_nominal = if (is.null(x)) NA else length(kp),
        retained_fdr = if (is.null(x)) NA else sum(x$fdr),
        jaccard_with_full = if (is.null(x)) NA else jaccard(kp, full_kept[[k]]),
        core_retained = if (is.null(x)) NA else sum(core_entrez %in% kp),
        as.list(setNames(if (is.null(x)) rep(NA_character_, length(rev_focus)) else rev_gene_status(x, rev_focus),
                         rev_focus)), check.names = FALSE)
    }
    message("R7 leave-one-out: ", r, "/", nrow(runs), " (", s, ")")
  }
  rt <- rev_bind(rows)
  core <- rev_bind(lapply(meths, function(k) {
    ok <- rt$removed_sample[rt$method == k & rt$status == "ok"]
    ks <- lapply(ok, function(s) kept[[paste(k, s)]])
    hit <- matrix(vapply(core_entrez, function(e) vapply(ks, function(v) e %in% v, logical(1)), logical(length(ok))),
                  nrow = length(ok), ncol = length(core_entrez))
    data.frame(method = k, entrez = core_entrez, symbol = rev_core_sym, retained_in = colSums(hit),
               removals_ok = length(ok), removals_total = nrow(runs),
               lost_when_removing = vapply(seq_along(core_entrez), function(i) paste(ok[!hit[, i]], collapse = ", "), ""))
  }))
  summ <- rev_bind(lapply(meths, function(k) {
    y <- rt[rt$method == k & rt$status == "ok", ]
    data.frame(method = k, removals_ok = nrow(y), removals_total = nrow(runs), retained_full = length(full_kept[[k]]),
               retained_median = if (nrow(y)) median(y$retained_nominal) else NA,
               retained_min = if (nrow(y)) min(y$retained_nominal) else NA,
               retained_max = if (nrow(y)) max(y$retained_nominal) else NA,
               jaccard_median = if (nrow(y)) median(y$jaccard_with_full) else NA,
               jaccard_min = if (nrow(y)) min(y$jaccard_with_full) else NA)
  }))
  key <- list()
  for (k in meths) {
    s <- summ[summ$method == k, ]
    key[[length(key) + 1]] <- rev_kv(paste0("R7 ", k, ": genes retained per removal, median (min to max)"),
                                     sprintf("%s (%s to %s)", s$retained_median, s$retained_min, s$retained_max))
    cr <- core[core$method == k, ]
    i <- match(rev_focus, cr$symbol)
    key[[length(key) + 1]] <- rev_kv(paste0("R7 ", k, ": ", rev_focus, " retained in removals"),
                                     ifelse(is.na(i), NA, paste0(cr$retained_in[i], "/", cr$removals_ok[i],
                                       ifelse(cr$removals_ok[i] < cr$removals_total[i],
                                              paste0(" (", cr$removals_total[i] - cr$removals_ok[i], " failed)"), ""))))
  }
  list(tables = list(summary = summ, core_genes = core, per_removal = rt), key = rev_bind(key))
}), error = rev_fail("R7"))

rev_res$R8 <- tryCatch(local({
  tab <- hallmark[, c("pathway", "NES_array", "padj_array", "NES_rnaseq", "padj_rnaseq")]
  names(tab)[-1] <- paste0(names(tab)[-1], "_before")
  cnt <- list(data.frame(analysis = "before adjustment", pathways = nrow(hallmark), same_direction = sum(hallmark$concordant),
                         significant_both_same_direction = nrow(hsig),
                         pathways_significant = paste(sub("^HALLMARK_", "", sort(hsig$pathway)), collapse = ", ")))
  for (k in c("markers_main", "deconv_main")) {
    mp <- rev_meta_main(k)
    h <- merge(rev_gsea(mp$zA, mp$entrez)[, c("pathway", "NES", "padj")],
               rev_gsea(mp$zB, mp$entrez)[, c("pathway", "NES", "padj")], by = "pathway", suffixes = c("_array", "_rnaseq"))
    conc <- sign(h$NES_array) == sign(h$NES_rnaseq)
    sig <- (conc & h$padj_array < 0.05 & h$padj_rnaseq < 0.05) %in% TRUE
    b <- tab[match(h$pathway, tab$pathway), ]
    kept_dir <- sig & sign(h$NES_array) == sign(b$NES_array_before) & sign(h$NES_rnaseq) == sign(b$NES_rnaseq_before)
    cnt[[length(cnt) + 1]] <- data.frame(
      analysis = k, pathways = nrow(h), same_direction = sum(conc, na.rm = TRUE), significant_both_same_direction = sum(sig),
      also_significant_before = sum(sig & h$pathway %in% hsig$pathway),
      same_direction_as_before = sum(kept_dir %in% TRUE),
      pathways_significant = paste(sub("^HALLMARK_", "", sort(h$pathway[sig])), collapse = ", "))
    names(h)[-1] <- paste0(names(h)[-1], "_", k)
    h[[paste0("significant_both_", k)]] <- sig
    tab <- merge(tab, h, by = "pathway", all = TRUE)
  }
  tab$significant_both_before <- tab$pathway %in% hsig$pathway
  ct <- rev_bind(cnt)
  list(tables = list(summary = ct, pathways = tab),
       key = rev_kv(paste0("R8 Hallmark pathways significant in both cohorts, same direction, ", ct$analysis),
                    ct$significant_both_same_direction))
}), error = rev_fail("R8"))

rev_res$R9 <- tryCatch(local({
  tabs <- list()
  key <- list()
  pd <- tryCatch({
    cn <- colnames(p1)
    ch <- unlist(lapply(p1[, grepl("^characteristics", cn), drop = FALSE], as.character), use.names = FALSE)
    is_age <- function(x) grepl("(^|[^a-z])age([^a-z]|$)", tolower(x))
    is_pmi <- function(x) grepl("pmi|post.?mortem|postmortem", tolower(x))
    chk <- trimws(sub(":.*$", "", ch))
    data.frame(dataset = "GSE124571", age_columns = paste(cn[is_age(cn)], collapse = ", "),
               pmi_columns = paste(cn[is_pmi(cn)], collapse = ", "),
               age_in_characteristics = any(is_age(chk)), pmi_in_characteristics = any(is_pmi(chk)),
               characteristics = paste(unique(chk), collapse = "; "))
  }, error = rev_fail("R9:d"))
  if (!is.null(pd)) {
    tabs$GSE124571_pData <- pd
    key <- c(key, list(rev_kv("R9 GSE124571 pData has age / post-mortem interval",
                              paste(ifelse(nzchar(pd$age_columns) || pd$age_in_characteristics, "yes", "no"),
                                    ifelse(nzchar(pd$pmi_columns) || pd$pmi_in_characteristics, "yes", "no"), sep = " / "))))
  }
  mf <- tryCatch({
    f <- geo_supp("GSE214374", "sample_manifest")
    if (length(f) != 1 || is.na(f) || !file.exists(f)) stop("GSE214374 sample manifest not found")
    man <- read.csv(f, fileEncoding = "UTF-8-BOM", check.names = FALSE)
    names(man) <- trimws(names(man))
    if (!"Sample ID" %in% names(man))
      stop("no 'Sample ID' column in the manifest; columns: ", paste(names(man), collapse = ", "))
    ids <- trimws(as.character(man[["Sample ID"]]))
    miss <- setdiff(colnames(cts), ids)
    if (length(miss))
      stop(length(miss), " of the ", ncol(cts), " GSE214373 samples are missing from the manifest: ", paste(miss, collapse = ", "))
    hit <- ids %in% colnames(cts)
    if (anyDuplicated(ids[hit]))
      stop("duplicated Sample ID in the manifest: ", paste(unique(ids[hit][duplicated(ids[hit])]), collapse = ", "))
    man <- man[hit, , drop = FALSE][match(colnames(cts), ids[hit]), , drop = FALSE]
    cols <- tolower(names(man))
    pick <- function(pattern, exclude = character(0)) {
      k <- names(man)[grepl(pattern, cols) & !names(man) %in% c("Sample ID", exclude)]
      if (length(k) > 1 && any(grepl("death|died", tolower(k)))) k <- k[grepl("death|died", tolower(k))]
      if (length(k)) k[1] else NA_character_
    }
    k_sex <- pick("^\\s*(sex|gender)")
    k_age <- pick("(^|[^a-z])age([^a-z]|$)")
    if (is.na(k_sex) || is.na(k_age))
      stop("sex or age column not found in the manifest; columns: ", paste(names(man), collapse = ", "))
    k_pmi <- pick("pmi|post.?mortem|postmortem")
    k_cod <- pick("codon|129")
    k_prp <- pick("prp", k_cod)
    if (is.na(k_prp)) k_prp <- pick("subtype", k_cod)
    sex_m <- as.numeric(grepl("^m", tolower(trimws(as.character(man[[k_sex]])))))
    bad <- colnames(cts)[sex_m != sex_b]
    if (length(bad)) stop("sex in the manifest does not match GEO for: ", paste(bad, collapse = ", "))
    age <- rev_num1(man[[k_age]])
    pmi <- if (is.na(k_pmi)) NULL else tryCatch(rev_pmi_hours(man[[k_pmi]]), error = rev_fail("R9:PMI"))
    val <- function(k) if (is.na(k)) rep(NA_character_, ncol(cts)) else trimws(as.character(man[[k]]))
    list(columns = data.frame(variable = c("sample", "sex", "age", "post-mortem interval", "codon 129", "PrP type"),
                              manifest_column = c("Sample ID", k_sex, k_age, k_pmi, k_cod, k_prp), file = basename(f)),
         samples = data.frame(sample = colnames(cts), group_GEO = as.character(grp_b), sex_GEO = ifelse(sex_b == 1, "M", "F"),
                              sex_manifest = val(k_sex), age = age, pmi_manifest = val(k_pmi),
                              pmi_hours = if (is.null(pmi)) NA_real_ else pmi, codon129 = val(k_cod), PrP_type = val(k_prp)),
         age = age, pmi = pmi)
  }, error = rev_fail("R9:manifest"))
  if (!is.null(mf)) {
    ps <- mf$samples
    age <- mf$age
    pmi <- mf$pmi
    cnt <- function(v) {
      v[is.na(v) | v == ""] <- "missing"
      tb <- table(v)
      paste0(names(tb), ": ", as.integer(tb), collapse = "; ")
    }
    bg <- rev_bind(lapply(levels(grp_b), function(g) {
      i <- grp_b == g
      data.frame(group = g, n = sum(i), age_mean = mean(age[i]), age_sd = sd(age[i]), age_min = min(age[i]),
                 age_max = max(age[i]),
                 pmi_h_mean = if (is.null(pmi)) NA else mean(pmi[i]), pmi_h_median = if (is.null(pmi)) NA else median(pmi[i]),
                 pmi_h_min = if (is.null(pmi)) NA else min(pmi[i]), pmi_h_max = if (is.null(pmi)) NA else max(pmi[i]),
                 sex = cnt(ps$sex_GEO[i]), codon129 = cnt(ps$codon129[i]), PrP_type = cnt(ps$PrP_type[i]))
    }))
    tabs$manifest_columns <- mf$columns
    tabs$by_group <- bg
    key <- c(key, lapply(levels(grp_b), function(g) rev_kv(paste0("R9 GSE214373 age, mean (SD), ", g),
                                                           sprintf("%.1f (%.1f)", bg$age_mean[bg$group == g],
                                                                   bg$age_sd[bg$group == g]))))
    if (!is.null(pmi)) {
      pc <- data.frame(adjusted_for_pmi = FALSE, max_control_h = max(pmi[grp_b == "Control"]),
                       min_sCJD_h = min(pmi[grp_b == "sCJD"]), min_control_h = min(pmi[grp_b == "Control"]),
                       max_sCJD_h = max(pmi[grp_b == "sCJD"]))
      pc$groups_overlap <- !(pc$max_control_h < pc$min_sCJD_h || pc$max_sCJD_h < pc$min_control_h)
      tabs$post_mortem_interval <- pc
      key <- c(key,
               lapply(levels(grp_b), function(g) rev_kv(paste0("R9 GSE214373 post-mortem interval range (h), ", g),
                                                        paste(format(bg$pmi_h_min[bg$group == g]), "to",
                                                              format(bg$pmi_h_max[bg$group == g])))),
               list(rev_kv("R9 GSE214373 largest post-mortem interval among controls (h)", pc$max_control_h),
                    rev_kv("R9 GSE214373 smallest post-mortem interval among sCJD (h)", pc$min_sCJD_h),
                    rev_kv("R9 GSE214373 post-mortem intervals of the two groups overlap", pc$groups_overlap)))
    }
    sens <- tryCatch({
      covs <- list(age = data.frame(age = age, row.names = colnames(cts)),
                   age_sex = data.frame(age = age, sex = sex_b, row.names = colnames(cts)))
      rev_bind(lapply(names(covs), function(k) {
        mp <- run_meta(ex_a, grp_a, cts, grp_b, NULL, covs[[k]])
        r <- mp$entrez[mp$repro]
        data.frame(model = k, covariates_GSE124571 = "none", covariates_GSE214373 = paste(names(covs[[k]]), collapse = "+"),
                   n_repro = length(r), n_repro_main = length(R), overlap = length(intersect(r, R)),
                   jaccard = jaccard(r, R), core_reproducible = sum(core_entrez %in% r),
                   as.list(setNames(ifelse(m$entrez[match(rev_focus, m$symbol)] %in% r, "reproducible", "not reproducible"),
                                    rev_focus)), check.names = FALSE)
      }))
    }, error = rev_fail("R9:b"))
    if (!is.null(sens)) {
      tabs$age_sex_sensitivity <- sens
      key <- c(key, lapply(seq_len(nrow(sens)), function(i)
        rev_kv(paste0("R9 GSE214373 adjusted for ", sens$covariates_GSE214373[i],
                      c(": reproducible genes", ": Jaccard with the main signature")),
               c(sens$n_repro[i], round(sens$jaccard[i], 3)))))
    }
    tabs$samples <- ps
  }
  if (!length(tabs)) stop("no part of R9 could be completed")
  list(tables = tabs, key = rev_bind(key))
}), error = rev_fail("R9"))

rev_res$R10 <- tryCatch(local({
  n_nano <- 1000
  summ <- list()
  nulls <- list()
  for (reg in c("FC", "CB")) {
    v <- if (reg == "FC") v_fc else v_cb
    smp <- v$samples
    x <- lg[, smp$gsm]
    sx <- smp$sex
    vr <- v$genes[v$genes$repro, ]
    conc <- function(dg) {
      tt <- topTable(eBayes(lmFit(x, model.matrix(~ dg + sx)), trend = TRUE), coef = 2, number = Inf, sort.by = "none")
      lf <- tt[vr$symbol, "logFC"]
      if (anyNA(lf)) NA_real_ else sum(sign(lf) == sign(vr$z_meta))
    }
    dg0 <- factor(smp$dx, levels = c("CT", "CJD"))
    obs <- conc(dg0)
    if (!isTRUE(obs == v$summary$concordant))
      stop("observed concordance not reproduced in ", reg, ": ", obs, " vs ", v$summary$concordant)
    set.seed(seed)
    perms <- replicate(n_nano, sample(dg0), simplify = FALSE)
    null <- vapply(perms, conc, numeric(1))
    summ[[reg]] <- data.frame(region = reg, n_CJD = sum(dg0 == "CJD"), n_CT = sum(dg0 == "CT"), genes_panel = nrow(vr),
                              observed_concordant = obs, permutations = n_nano, degenerate_permutations = sum(is.na(null)),
                              null_median = median(null, na.rm = TRUE),
                              null_p95 = unname(quantile(null, 0.95, na.rm = TRUE)), null_max = max(null, na.rm = TRUE),
                              permutations_at_least_observed = sum(null >= obs, na.rm = TRUE),
                              p_empirical = (1 + sum(null >= obs, na.rm = TRUE)) / (n_nano + 1))
    nulls[[reg]] <- data.frame(region = reg, permutation = seq_len(n_nano), concordant = null)
  }
  sm <- rev_bind(summ)
  list(tables = list(summary = sm, null_distribution = rev_bind(nulls)),
       key = rev_bind(list(
         rev_kv(paste0("R10 NanoString ", sm$region, ": observed concordant / panel genes"),
                paste0(sm$observed_concordant, "/", sm$genes_panel)),
         rev_kv(paste0("R10 NanoString ", sm$region, ": null median / 95th percentile"),
                paste(sm$null_median, "/", sm$null_p95)),
         rev_kv(paste0("R10 NanoString ", sm$region, ": permutation P"), signif(sm$p_empirical, 3)))))
}), error = rev_fail("R10"))

rev_sheets <- c(R1 = "R1_effect_attenuation", R2 = "R2_multicollinearity", R3 = "R3_circularity",
                R4 = "R4_FDR_after_adjustment", R5 = "R5_Hedges_g", R6 = "R6_AD_HD_log2FC_CI",
                R7 = "R7_leave_one_out", R8 = "R8_GSEA_after_adjustment", R9 = "R9_age_PMI_GSE214373",
                R10 = "R10_NanoString_permutation")
rev_res$outputs <- tryCatch(local({
  st <- rev_status_table()
  st <- st[st$analysis != "outputs", ]
  wbr <- createWorkbook()
  for (id in names(rev_sheets)) {
    sh <- rev_sheets[[id]]
    addWorksheet(wbr, sh)
    tb <- rev_res[[id]]$tables
    if (is.null(tb)) {
      writeData(wbr, sh, data.frame(analysis = id, status = "failed", error = rev_msg(id)), headerStyle = bold)
      next
    }
    row <- 1
    for (nm in names(tb)) {
      x <- tb[[nm]]
      writeData(wbr, sh, nm, startRow = row)
      addStyle(wbr, sh, bold, rows = row, cols = 1)
      if (is.data.frame(x) && ncol(x)) {
        writeData(wbr, sh, x, startRow = row + 1, headerStyle = bold)
        row <- row + nrow(x) + 4
      } else {
        writeData(wbr, sh, "none", startRow = row + 1)
        row <- row + 4
      }
    }
  }
  saveWorkbook(wbr, file.path("results", "Supplementary_Tables_revision.xlsx"), overwrite = TRUE)
  kn <- rev_bind(c(list(data.frame(analysis = st$analysis, item = "status",
                                   value = ifelse(st$errors == "", st$status, paste0(st$status, ": ", st$errors)))),
                   lapply(names(rev_sheets), function(id) {
                     k <- rev_res[[id]]$key
                     if (is.data.frame(k) && nrow(k)) cbind(analysis = id, k)
                   })))
  out(kn, "key_numbers_revision.csv")
  print(kn, right = FALSE)
  TRUE
}), error = rev_fail("outputs"))

rev_status <- rev_status_table()
cat("\nRevision analyses that ran:", paste(rev_status$analysis[rev_status$status != "failed"], collapse = ", "), "\n")
cat("Revision analyses that failed:",
    if (any(rev_status$status == "failed")) paste(rev_status$analysis[rev_status$status == "failed"], collapse = ", ") else "none",
    "\n")
print(rev_status, right = FALSE)

rev_key_file <- file.path("results", "key_numbers.csv")
rev_key_ref_file <- file.path("reference", "key_numbers.csv")
rev_key_read <- function(f) read.csv(f, colClasses = "character", check.names = FALSE, na.strings = character(0))
rev_key_now <- rev_key_read(rev_key_file)
if (!file.exists(rev_key_ref_file)) {
  dir.create(dirname(rev_key_ref_file), showWarnings = FALSE)
  if (!file.copy(rev_key_file, rev_key_ref_file)) stop("could not create ", rev_key_ref_file, call. = FALSE)
  cat("\nKey numbers: ", rev_key_ref_file, " did not exist, so nothing was compared. This run's ", nrow(rev_key_now),
      " key numbers were saved there, and later runs will be compared against them.\n", sep = "")
} else {
  rev_key_ref <- rev_key_read(rev_key_ref_file)
  if (!all(c("item", "value") %in% names(rev_key_ref)))
    stop(rev_key_ref_file, " must have the columns item and value", call. = FALSE)
  rev_key_cmp <- data.frame(item = union(rev_key_ref$item, rev_key_now$item))
  rev_key_cmp$reference <- rev_key_ref$value[match(rev_key_cmp$item, rev_key_ref$item)]
  rev_key_cmp$this_run <- rev_key_now$value[match(rev_key_cmp$item, rev_key_now$item)]
  rev_key_cmp$identical <- !is.na(rev_key_cmp$reference) & !is.na(rev_key_cmp$this_run) &
    rev_key_cmp$reference == rev_key_cmp$this_run
  if (all(rev_key_cmp$identical)) {
    cat("\nKey numbers: all ", nrow(rev_key_cmp), " identical to ", rev_key_ref_file, "\n", sep = "")
  } else {
    rev_key_diff <- rev_key_cmp[!rev_key_cmp$identical, c("item", "reference", "this_run")]
    rev_key_diff$difference <- suppressWarnings(as.numeric(rev_key_diff$this_run) - as.numeric(rev_key_diff$reference))
    rev_key_diff$reference[is.na(rev_key_diff$reference)] <- "(missing)"
    rev_key_diff$this_run[is.na(rev_key_diff$this_run)] <- "(missing)"
    cat("\nKey numbers that differ from ", rev_key_ref_file, ":\n", sep = "")
    print(rev_key_diff, right = FALSE, row.names = FALSE)
    stop(nrow(rev_key_diff), " of the ", nrow(rev_key_cmp), " key numbers differ from ", rev_key_ref_file, call. = FALSE)
  }
}
