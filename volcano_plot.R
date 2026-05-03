library(ggplot2)
library(ggrepel)

data <- read.csv("evals/DE_results.csv", stringsAsFactors = FALSE)

data$neg_log10_pval <- -log10(data$pvalue)

data$significant <- "Not Significant"
data$significant[data$padj < 0.05 & data$log2FC > 1] <- "Up-regulated"
data$significant[data$padj < 0.05 & data$log2FC < -1] <- "Down-regulated"

up_genes <- data[data$significant == "Up-regulated", ]
down_genes <- data[data$significant == "Down-regulated", ]

top_genes <- data[order(data$padj), ][1:10, ]

ggplot(data, aes(x = log2FC, y = neg_log10_pval)) +
  geom_point(aes(color = significant), alpha = 0.7, size = 3) +
  scale_color_manual(values = c("Up-regulated" = "#E74C3C", 
                                 "Down-regulated" = "#3498DB", 
                                 "Not Significant" = "#95A5A6")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray40") +
  geom_text_repel(data = top_genes, aes(label = gene), 
                  max.overlaps = 20, size = 3) +
  labs(title = "Volcano Plot", 
       x = "log2(Fold Change)", 
       y = "-log10(p-value)") +
  theme_minimal() +
  theme(legend.position = "top")

ggsave("volcano_plot.png", width = 10, height = 8, dpi = 300)