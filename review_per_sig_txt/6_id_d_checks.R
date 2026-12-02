## ID_D vs InsDel_D (item 6 of the per-signature review, 2026-12-01).
u <- "~/github/unified_indels_data/"
a83 <- as.matrix(read.delim(paste0(u, "liu_et_al_83_assignment.tsv"), check.names = FALSE))
a89 <- as.matrix(read.delim(paste0(u, "liu_et_al_89_assignment.tsv"), check.names = FALSE))
sp <- read.delim(paste0(u, "liu_et_al_83_spectra.tsv"), check.names = FALSE, row.names = 1)
si <- read.delim(paste0(u, "sample_info.tsv")); msi <- setNames(si$MSIseq_MSI.H, si$Patient)
stopifnot(identical(colnames(a83), colnames(a89)))
tot <- colSums(sp)[colnames(a83)]
D <- a89["InsDel_D", ]; has <- D > 0
cat("Tumors with InsDel_D:", sum(has), " with ID_D:", sum(a83["ID_D", ] > 0),
    " both:", sum(has & a83["ID_D", ] > 0), "\n")
cat("ID_D in tumors without InsDel_D: n =", sum(!has & a83["ID_D", ] > 0),
    ", exposure", sum(a83["ID_D", !has]), "of", sum(a83["ID_D", ]), "\n")
## Totals over tumors with InsDel_D
cat("\nSum over tumors with InsDel_D (indels):\n")
cat("InsDel_D", sum(D[has]), "\n")
s83 <- sort(rowSums(a83[, has]), decreasing = TRUE); print(head(s83, 6))
s89 <- sort(rowSums(a89[, has]), decreasing = TRUE); print(head(s89, 6))
## Tumors dominated by InsDel_D (>= 50% of indels)
dom <- has & D / tot >= 0.5
cat("\nTumors with InsDel_D >= 50% of indels:", sum(dom), " MSI-H:", sum(msi[names(D)[dom]]), "\n")
fr <- sweep(a83[, dom, drop = FALSE], 2, tot[dom], "/")
print(round(sort(rowMeans(fr), decreasing = TRUE)[1:5], 3))
cat("Mean InsDel_D fraction:", round(mean(D[dom] / tot[dom]), 3), "\n")
## Per tumor: ratio ID_D / InsDel_D and C_ID1 / InsDel_D
r <- a83["ID_D", has] / D[has]
cat("\nPer tumor ID_D/InsDel_D: median", round(median(r), 3), " IQR", round(quantile(r, c(.25, .75)), 3), "\n")
## MSI-H vs not
for (g in c(TRUE, FALSE)) { k <- has & msi[colnames(a83)] == g
  cat(if (g) "MSI-H" else "not MSI-H", "n =", sum(k), " InsDel_D", sum(D[k]), " ID_D", sum(a83["ID_D", k]),
      " C_ID1", sum(a83["C_ID1", k]), " InsDel1a+b+c", sum(a89[c("InsDel1a","InsDel1b","InsDel1c"), k]), "\n") }

## Check 2: tract-length distributions of single-T indels
x <- readRDS("~/github/0Liu2024/review_per_sig_txt/sigs.rds"); s476 <- x$s476; r476 <- rownames(s476)
rr <- function(sig, op) { v <- s476[, sig]; i <- grepl(paste0("[", op, "(T):R"), r476, fixed = TRUE)
  R <- sub(".*:R([^]]*)\\].*", "\\1", r476[i]); tapply(v[i], factor(R, levels = unique(R)), sum) }
for (op in c("Ins", "Del")) {
  m <- sapply(c("InsDel_D", "InsDel1a", "InsDel1b", "InsDel1c", "InsDel2a"), function(s) rr(s, op))
  cat("\n476-type single-T", op, "by tract length, % of signature:\n"); print(round(100 * m, 1))
  cat("as % of that signature's single-T", op, ":\n"); print(round(100 * sweep(m, 2, colSums(m), "/"), 0))
}

u <- "~/github/unified_indels_data/"
a89 <- as.matrix(read.delim(paste0(u, "liu_et_al_89_assignment.tsv"), check.names = FALSE))
sp <- as.matrix(read.delim(paste0(u, "liu_et_al_83_spectra.tsv"), check.names = FALSE, row.names = 1))
si <- read.delim(paste0(u, "sample_info.tsv")); msi <- setNames(si$MSIseq_MSI.H, si$Patient)
x <- readRDS("~/github/0Liu2024/review_per_sig_txt/sigs.rds")
stopifnot(identical(rownames(sp), rownames(x$m83)))
tot <- colSums(sp)[colnames(a89)]
fD <- a89["InsDel_D", ] / tot
cs <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
singleT <- grepl("^(INS|DEL):T:1:", rownames(sp))
for (th in c(0.5, 0.8)) {
  k <- names(fD)[fD >= th]
  p <- sp[, k, drop = FALSE]
  fT <- colSums(p[singleT, , drop = FALSE]) / colSums(p)
  cID <- apply(p, 2, cs, x$s83[, "ID_D"]); cM <- apply(p, 2, cs, x$m83[, "InsDel_D_converted"])
  cat("InsDel_D >=", th, ": n =", length(k), " MSI-H", sum(msi[k]), " median indels", median(tot[k]),
      "\n  single-T fraction of spectrum: median", round(median(fT), 2), " IQR", round(quantile(fT, c(.25,.75)), 2),
      "\n  cosine to ID_D: median", round(median(cID), 2), "  to mapped InsDel_D: median", round(median(cM), 2), "\n")
  pooled <- rowSums(p)
  cat("  pooled spectrum: single-T", round(sum(pooled[singleT]) / sum(pooled), 2),
      " cos ID_D", round(cs(pooled, x$s83[, "ID_D"]), 2), " cos mapped InsDel_D", round(cs(pooled, x$m83[, "InsDel_D_converted"]), 2), "\n")
}
