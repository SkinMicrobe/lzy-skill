library(ggplot2)
library(ggpubr)

data <- read.csv("E:/E download/demo1/gene-viz-generator/evals/scRNA_counts.csv")

p1 <- ggplot(data, aes(x = PC1, y = PC2, color = factor(cluster))) +
  geom_point(size = 3, alpha = 0.7) +
  labs(title = "PCA: PC1 vs PC2", x = "PC1", y = "PC2", color = "Cluster") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p2 <- ggplot(data, aes(x = PC1, y = PC3, color = factor(cluster))) +
  geom_point(size = 3, alpha = 0.7) +
  labs(title = "PCA: PC1 vs PC3", x = "PC1", y = "PC3", color = "Cluster") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p3 <- ggplot(data, aes(x = PC2, y = PC3, color = factor(cluster))) +
  geom_point(size = 3, alpha = 0.7) +
  labs(title = "PCA: PC2 vs PC3", x = "PC2", y = "PC3", color = "Cluster") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

ggsave("E:/E download/demo1/gene-viz-generator/evals/scRNA_pca_plots.pdf",
       ggarrange(p1, p2, p3, ncol = 2, nrow = 2, common.legend = TRUE, legend = "right"),
       width = 12, height = 10)

cat("PCA visualization saved to scRNA_pca_plots.pdf\n")

if (requireNamespace("Rtsne", quietly = TRUE)) {
  library(Rtsne)
  set.seed(42)
  pca_data <- data[, c("PC1", "PC2", "PC3")]
  tsne_result <- Rtsne(pca_data, dims = 2, perplexity = min(30, nrow(data) - 1))
  tsne_df <- data.frame(tSNE_1 = tsne_result$Y[, 1], tSNE_2 = tsne_result$Y[, 2], cluster = data$cluster)

  p_tsne <- ggplot(tsne_df, aes(x = tSNE_1, y = tSNE_2, color = factor(cluster))) +
    geom_point(size = 3, alpha = 0.7) +
    labs(title = "t-SNE Visualization", x = "t-SNE 1", y = "t-SNE 2", color = "Cluster") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

  ggsave("E:/E download/demo1/gene-viz-generator/evals/scRNA_tsne.pdf", p_tsne, width = 8, height = 6)
  cat("t-SNE visualization saved to scRNA_tsne.pdf\n")
} else {
  cat("Rtsne package not installed. Run: install.packages('Rtsne')\n")
}

if (requireNamespace("uwot", quietly = TRUE)) {
  library(uwot)
  set.seed(42)
  pca_data <- data[, c("PC1", "PC2", "PC3")]
  umap_result <- umap(pca_data, n_neighbors = 15, min_dist = 0.1)
  umap_df <- data.frame(UMAP_1 = umap_result[, 1], UMAP_2 = umap_result[, 2], cluster = data$cluster)

  p_umap <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = factor(cluster))) +
    geom_point(size = 3, alpha = 0.7) +
    labs(title = "UMAP Visualization", x = "UMAP 1", y = "UMAP 2", color = "Cluster") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

  ggsave("E:/E download/demo1/gene-viz-generator/evals/scRNA_umap.pdf", p_umap, width = 8, height = 6)
  cat("UMAP visualization saved to scRNA_umap.pdf\n")
} else {
  cat("uwot package not installed. Run: install.packages('uwot')\n")
}

cat("Visualization complete!\n")