############################################################
# OS-induced Differential Acetylation Analysis (OS vs Con)
# Bioinformatics coursework
# Run from the repository root in RStudio or with Rscript.
############################################################

## ----install packages------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
if (!requireNamespace("limma", quietly = TRUE))
  BiocManager::install("limma", ask = FALSE, update = FALSE)
for (pkg in c("readxl", "gplots")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, repos = "https://cloud.r-project.org")
}
library(readxl)
library(limma)
library(gplots)
options(digits = 4)

## ----read data-------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else
  file.path("data", "20260326_DYL-Acetyl_peptides OS 更新版.xlsx")
if (!file.exists(input)) {
  if (interactive()) input <- file.choose()
  else stop("Input workbook not found: ", input)
}
data <- read_excel(input, sheet = "Acetyl (K)Sites",
                   na = c("", "NaN", "NA"), .name_repair = "minimal")
print(dim(data))
print(head(data))

## ----group-----------------------------------------------
group <- factor(c("Con", "OS", "Con", "OS"), levels = c("Con", "OS"))
pair <- factor(c("5", "5", "6", "6"))
targets <- data.frame(
  Sample = c("Con-5", "OS-5", "Con-6", "OS-6"), Group = group, Pair = pair
)
print(targets)
print(table(group))

## ----read intensity--------------------------------------
# Use the four original columns, not the duplicate columns at the end.
stopifnot(identical(names(data)[51:54],
                    c("Intensity 5_DYL-Con", "Intensity 5_DYL-OS",
                      "Intensity 6_DYL-Con", "Intensity 6_DYL-OS")))
intensity <- as.matrix(data[, 51:54])
storage.mode(intensity) <- "numeric"
colnames(intensity) <- targets$Sample
rownames(intensity) <- make.unique(paste(data$`Gene names`, data$Position, sep = "_K"))

## ----gene information------------------------------------
genes <- data.frame(
  Site = rownames(intensity), Symbol = data$`Gene names`,
  Protein = data$`Protein names`, Position = data$Position,
  Localization = data$`Localization prob`, PEP = data$PEP
)
rownames(genes) <- rownames(intensity)

## ----missing values--------------------------------------
# Zero means not quantified here, not proof of absent acetylation.
intensity[intensity <= 0] <- NA
print(colSums(is.na(intensity)))
print(colSums(!is.na(intensity)))
print(sum(is.na(intensity)) / length(intensity))

# Save regenerated figures separately so the submitted PNGs are untouched.
outdir <- "Acetylation_results"
plotdir <- file.path(outdir, "figures")
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
colors <- c("steelblue", "tomato")
sample.colors <- colors[group]
save_plot <- function(name, expr, width = 1000, height = 750) {
  png(file.path(plotdir, name), width = width, height = height, res = 120)
  on.exit(dev.off())
  force(expr)
}

## ----missing value plot----------------------------------
save_plot("fig1.png", {
  barplot(colSums(!is.na(intensity)), col = sample.colors,
          main = "Detected Acetylation Sites",
          ylab = "Number of detected sites", ylim = c(0, nrow(intensity)), las = 1)
})

## ----log2 transformation---------------------------------
logIntensity <- log2(intensity)

## ----quality control-------------------------------------
keep.loc <- !is.na(genes$Localization) & genes$Localization >= 0.75
print(table(keep.loc))

## ----fold change-----------------------------------------
# Paired descriptive fold changes for experiments 5 and 6.
logFC5 <- logIntensity[, "OS-5"] - logIntensity[, "Con-5"]
logFC6 <- logIntensity[, "OS-6"] - logIntensity[, "Con-6"]
pairedFC <- cbind(logFC5, logFC6)
nPairs <- rowSums(!is.na(pairedFC))
meanLogFC <- rowMeans(pairedFC, na.rm = TRUE)
meanLogFC[nPairs == 0] <- NA
foldChange <- 2^meanLogFC
FCresult <- data.frame(genes, intensity, PassLocalization = keep.loc,
                       FC_5 = 2^logFC5, FC_6 = 2^logFC6, ValidPairs = nPairs,
                       log2FC = meanLogFC, FoldChange = foldChange)
FCresult$Regulation <- ifelse(
  is.na(meanLogFC), "Not_quantifiable",
  ifelse(meanLogFC >= log2(1.5), "Up",
         ifelse(meanLogFC <= -log2(1.5), "Down", "Unchanged"))
)
print(table(FCresult$Regulation))

## ----filter----------------------------------------------
# Statistical analysis: localization >= 0.75 and complete 4-sample quantification.
# No imputation or forced between-sample intensity normalization.
keep <- keep.loc & complete.cases(logIntensity)
print(table(keep))
y <- logIntensity[keep, , drop = FALSE]
genes.filtered <- genes[keep, , drop = FALSE]
if (nrow(y) < 2) stop("Too few complete acetylation sites for statistical analysis.")

## ----boxplot---------------------------------------------
save_plot("fig2.png", {
  boxplot(y, col = sample.colors, main = "Distribution of Acetylation Intensity",
          ylab = "log2 Intensity", las = 1)
})

## ----mdsplot---------------------------------------------
pch <- c(16, 17)
save_plot("fig3.png", {
  plotMDS(y, top = min(30, nrow(y)), col = sample.colors,
          pch = pch[group], main = "MDS Plot")
  legend("topright", legend = levels(group), col = colors, pch = pch, cex = 0.8)
})

## ----design----------------------------------------------
# TRUE assumes matched Control/OS biological samples in runs 5 and 6.
# Set FALSE only if the four samples are independent biological replicates.
paired <- TRUE
if (paired) {
  design <- model.matrix(~0 + group + pair)
} else {
  design <- model.matrix(~0 + group)
}
colnames(design)[1:2] <- levels(group)
rownames(design) <- colnames(y)
print(design)

## ----lmFit-----------------------------------------------
fit <- lmFit(y, design)
OSvsCon <- makeContrasts(OS - Con, levels = design)
fit.contrast <- contrasts.fit(fit, contrasts = OSvsCon)
fit2 <- eBayes(fit.contrast)

## ----topTable--------------------------------------------
res <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH", sort.by = "P")
res <- cbind(genes.filtered[rownames(res), , drop = FALSE], res)
res$FoldChange <- 2^res$logFC
print(res)
is.de <- decideTests(fit2, adjust.method = "BH", p.value = 0.05)
print(summary(is.de))

## ----plotMD----------------------------------------------
save_plot("fig4.png", {
  plotMD(fit2, column = 1, status = is.de[, 1],
         main = "MD Plot: OS vs Control", xlab = "Average log2 Intensity",
         ylab = "log2 Fold Change",
         ylim = range(c(res$logFC, -log2(1.5), log2(1.5))))
  abline(h = 0, col = "black", lty = 2)
  abline(h = c(-log2(1.5), log2(1.5)), col = "grey", lty = 2)
})

## ----treat-----------------------------------------------
# Test whether the true absolute change exceeds 1.5-fold.
tr <- treat(fit.contrast, lfc = log2(1.5))
tr.result <- topTreat(tr, coef = 1, number = Inf, adjust.method = "BH")
tr.result <- cbind(genes.filtered[rownames(tr.result), , drop = FALSE], tr.result)
tr.result$FoldChange <- 2^tr.result$logFC
print(tr.result)
is.de.treat <- decideTests(tr, adjust.method = "BH", p.value = 0.05)
print(summary(is.de.treat))

## ----significant sites-----------------------------------
# eBayes zero-change test with a separate observed effect-size cutoff.
# See TREAT_results.csv for the formal minimum-effect test.
res$Regulation <- "Not significant"
res$Regulation[res$adj.P.Val < 0.05 & res$logFC >= log2(1.5)] <- "Up"
res$Regulation[res$adj.P.Val < 0.05 & res$logFC <= -log2(1.5)] <- "Down"
print(table(res$Regulation))
up <- subset(res, Regulation == "Up")
down <- subset(res, Regulation == "Down")

## ----volcano plot----------------------------------------
volcano.colors <- ifelse(res$Regulation == "Up", "red",
                     ifelse(res$Regulation == "Down", "blue", "grey60"))
v.y <- -log10(pmax(res$adj.P.Val, .Machine$double.xmin))
v.x <- range(c(res$logFC, -log2(1.5), log2(1.5)))
pad <- 0.18 * diff(v.x)
save_plot("fig5.png", {
  plot(res$logFC, v.y, pch = 16, col = volcano.colors, cex = 1.5,
       main = "Volcano Plot: OS vs Control", xlab = "log2 Fold Change",
       ylab = "-log10 Adjusted P-value",
       xlim = v.x + c(-pad, pad), ylim = c(0, 1.15 * max(v.y, -log10(0.05))))
  abline(v = c(-log2(1.5), log2(1.5)), lty = 2)
  abline(h = -log10(0.05), lty = 2)
  text(res$logFC, v.y, labels = res$Site, pos = 3, cex = 0.65)
  legend("topright", legend = c("Up", "Down", "Not significant"),
         col = c("red", "blue", "grey60"), pch = 16, cex = 0.8)
})

## ----heatmap data----------------------------------------
o <- order(tr.result$P.Value)
topN <- min(30, nrow(tr.result))
topSites <- rownames(tr.result)[o[seq_len(topN)]]
heatData <- y[topSites, , drop = FALSE]
heatData <- heatData[apply(heatData, 1, sd) > 0, , drop = FALSE]
heatData <- t(scale(t(heatData)))

## ----heatmap---------------------------------------------
col.pan <- colorpanel(100, "blue", "white", "red")
if (nrow(heatData) >= 2) {
  save_plot("fig6.png", {
    heatmap.2(heatData, col = col.pan, Rowv = TRUE, Colv = TRUE,
              scale = "none", trace = "none", dendrogram = "both",
              cexRow = 1.1, cexCol = 1.1, density.info = "none",
              ColSideColors = sample.colors, margin = c(10, 14),
              lhei = c(2, 10), lwid = c(2, 6),
              main = "Acetylation: OS vs Con")
  }, width = 1200, height = 900)
}

## ----MBD3 K68 analysis-----------------------------------
MBD3.result <- FCresult[which(FCresult$Symbol == "MBD3" & FCresult$Position == 68),
                       , drop = FALSE]
print(MBD3.result)
MBD3.site <- MBD3.result$Site
if (length(MBD3.site) == 1) {
  MBD3.matrix <- matrix(intensity[MBD3.site, ], nrow = 2, byrow = FALSE,
                        dimnames = list(c("Control", "OS"),
                                        c("Experiment 5", "Experiment 6")))
  save_plot("fig7.png", {
    barplot(MBD3.matrix, beside = TRUE, col = colors,
            main = "MBD3 K68 Acetylation", ylab = "Intensity",
            ylim = c(0, max(MBD3.matrix, na.rm = TRUE) * 1.3),
            legend.text = TRUE, args.legend = list(x = "topright", bty = "n"))
  })
}
MBD3.stats <- res[which(res$Symbol == "MBD3" & res$Position == 68), , drop = FALSE]
print(MBD3.stats)

## ----export results--------------------------------------
write.csv(FCresult, file.path(outdir, "All_FoldChange.csv"), row.names = FALSE)
write.csv(res, file.path(outdir, "OS_vs_Control.csv"), row.names = FALSE)
write.csv(tr.result, file.path(outdir, "TREAT_results.csv"), row.names = FALSE)
write.csv(up, file.path(outdir, "OS_UP.csv"), row.names = FALSE)
write.csv(down, file.path(outdir, "OS_DOWN.csv"), row.names = FALSE)
write.csv(heatData, file.path(outdir, "Heatmap_data.csv"))
write.csv(MBD3.result, file.path(outdir, "MBD3_K68.csv"), row.names = FALSE)
save(data, targets, genes, intensity, logIntensity, group, pair, y, design,
     fit, fit2, tr, res, FCresult, heatData,
     file = file.path(outdir, "Acetylation_analysis.RData"))
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
message("Analysis completed. Output: ", normalizePath(outdir))
