#1.Loading packages 
library(DESeq2)
library(pheatmap)
#2. Loading the data
counts_raw <- read.csv("GSE312828_Counts_siCTL_sic10.csv", row.names = 1, check.names = FALSE)
head(counts_raw)
counts <- round(as.matrix(counts_raw))
storage.mode(counts) <- "integer"
#3. Creating metadata
samples <- colnames(counts)

#4. Extract SS/AA prefix and condition (siCtrl -> control, otherwise -> treatment)

sub_group <- character(length(samples))
condition <- character(length(samples))


for (i in seq_along(samples)) {
  pieces <- strsplit(samples[i], "\\s+")[[1]]
  sub_group[i] <- pieces[1]
  condition[i] <- ifelse(pieces[2] == "siCtrl", "control", "treatment")
}

coldata <- data.frame(
  row.names = samples,
  sub_group = factor(sub_group),
  condition = factor(condition, levels = c("control", "treatment"))
)


print(head(samples))
print(class(samples))
print(coldata)


#5. View table
table(coldata$condition)
colnames(coldata)
str(coldata)
#6, Filter low-count genes and check alignment
keep <- rowSums(counts >= 10) >= 4
counts_filt <- counts[keep, ]
identical(colnames(counts_filt), rownames(coldata))

#7. Load the dataset

dds <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData = coldata,
  design = ~ sub_group + condition
  )

#8. EstimateSizeFactors (to compare the variability of counts)
dds <- estimateSizeFactors(dds)
#9. Estimating dispersions
dds <- estimateDispersions(dds)
#10. Visualizing the effect of shrinkage
plotDispEsts(dds)
#11. Running analysis (note: DESeq runs estimateSizeFactors and estimateDispersions, the above steps are redundant)
dds <- DESeq(dds)
res <- results(dds)
#12. Getting results table
res <- res[order(res$pvalue),]
head(res)
#13. Filter significant genes
sig <- res[which(res$padj < 0.05),]

#14. Adding PCA plots
vsd <- vst(dds)
plotPCA(vsd, intgroup = c("condition", "sub_group"))
#15. Adding volcano plot
plot(res$log2FoldChange, -log10(res$padj))
#16. Validating results
res <- results(dds)
res <- res[order(res$padj), ]
resultsNames(dds)
sizeFactors(dds)
summary(res)
#17. Save output
write.csv(as.data.frame(res), "DE_results_all.csv")
write.csv(as.data.frame(sig), "DE_results_significant.csv")
#18. Generating a heat map
mat <- assay(vsd)

top <- order(apply(mat, 1, var), decreasing = TRUE)[1:50]

library(pheatmap)
pheatmap(mat[top,], scale = "row", annotation_col = coldata, show_rownames = FALSE)
