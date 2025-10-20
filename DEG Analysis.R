
# Load required libraries
library(AnnotationDbi)
library(hgu133plus2.db)   
library(limma)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(Biobase)

# Set working directory 
setwd("D:/My Files/AI and Bioinfo/R_Bioinformatics_Class/Microray Analysis")

# Load normalized data
load("Results/normalized_data.RData")

# Extract expression matrix
expr_matrix <- exprs(norm_data)

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("AnnotationDbi")
BiocManager::install("hgu133plus2.db")

# Install Bioconductor packages if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Make a personal library if it doesn’t exist
.libPaths("C:/Users/ADMIN/R/win-library/4.5")

# Reinstall packages forcibly to user library
BiocManager::install(c("AnnotationDbi", "hgu133plus2.db", "Biobase"), force = TRUE)

library(Biobase)        # required for exprs() and pData()
expr_matrix <- exprs(norm_data)
dim(expr_matrix)        # e.g. 54675 x 20
colnames(expr_matrix)   # sample names

expr_matrix <- exprs(norm_data)
pData(norm_data)

library(Biobase)          # for ExpressionSet
library(AnnotationDbi)    # for select()
library(hgu133plus2.db)   # platform annotation


# expr_matrix must exist
expr_matrix <- exprs(norm_data)

# Map probes to gene symbols
probe_to_gene <- select(hgu133plus2.db,
                        keys = rownames(expr_matrix),
                        columns = "SYMBOL",
                        keytype = "PROBEID")
library(dplyr)

# Add gene symbol to expression matrix
expr_df <- as.data.frame(expr_matrix)
expr_df$PROBEID <- rownames(expr_df)
expr_df <- left_join(expr_df, probe_to_gene, by = "PROBEID")

# Average expression for duplicate genes
expr_gene <- expr_df %>%
  group_by(SYMBOL) %>%
  summarise(across(-PROBEID, mean, na.rm = TRUE))

# Set gene symbols as rownames
expr_gene_mat <- as.matrix(expr_gene[,-1])
rownames(expr_gene_mat) <- expr_gene$SYMBOL
# Example: assign groups
group <- factor(c(rep("normal", 10), rep("disease", 10)))
colnames(expr_gene_mat) == names(group)  # check order

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

library(limma)
fit <- lmFit(expr_gene_mat, design)
contrast_matrix <- makeContrasts(disease - normal, levels=design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Remove rows with NA rownames
expr_gene_mat <- expr_gene_mat[!is.na(rownames(expr_gene_mat)), ]

rownames(expr_gene_mat) <- make.unique(rownames(expr_gene_mat))

# Assuming 'group' and 'design' are already defined
fit <- lmFit(expr_gene_mat, design)
contrast_matrix <- makeContrasts(disease - normal, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

deg_results <- topTable(fit2, adjust="BH", number=Inf)

# Upregulated genes (logFC > 0, adj p-value < 0.05)
deg_up <- deg_results[deg_results$logFC > 0 & deg_results$adj.P.Val < 0.05, ]

# Downregulated genes (logFC < 0, adj p-value < 0.05)
deg_down <- deg_results[deg_results$logFC < 0 & deg_results$adj.P.Val < 0.05, ]

# Number of DEGs
cat("Upregulated:", nrow(deg_up), "\n")
cat("Downregulated:", nrow(deg_down), "\n")


if (!dir.exists("Results")) dir.create("Results")

write.csv(deg_results, "Results/DEG_all.csv", row.names = TRUE)
write.csv(deg_up, "Results/DEG_upregulated.csv", row.names = TRUE)
write.csv(deg_down, "Results/DEG_downregulated.csv", row.names = TRUE)


VOLCANO plot

deg_results$Gene <- rownames(deg_results)
deg_results$Regulation <- ifelse(deg_results$logFC > 0 & deg_results$adj.P.Val < 0.05, "Up",
                                 ifelse(deg_results$logFC < 0 & deg_results$adj.P.Val < 0.05, "Down", "NS"))

library(ggplot2)
ggplot(deg_results, aes(x=logFC, y=-log10(adj.P.Val), color=Regulation)) +
  geom_point(alpha=0.6) +
  scale_color_manual(values=c("Up"="red", "Down"="blue", "NS"="grey")) +
  theme_minimal() +
  xlab("log2 Fold Change") +
  ylab("-log10(adj.P.Val)") +
  ggtitle("Volcano Plot of DEGs")

ggsave("Results/Volcano_DEGs.png", width=8, height=6)

HEATMAP

top25_genes <- head(rownames(deg_results[order(deg_results$adj.P.Val), ]), 25)
top25_matrix <- expr_gene_mat[top25_genes, ]

library(pheatmap)
pheatmap(top25_matrix, scale="row", show_rownames=TRUE, show_colnames=TRUE,
         main="Top 25 DEGs Heatmap", filename="Results/Top25_DEGs_Heatmap.png")

cat("Total DEGs:", nrow(deg_results), "\n")
cat("Upregulated genes:", nrow(deg_up), "\n")
cat("Downregulated genes:", nrow(deg_down), "\n")
cat("Multiple probes mapping handled by averaging expression values for same gene.\n")
cat("Contrast performed: disease vs normal.\n")
