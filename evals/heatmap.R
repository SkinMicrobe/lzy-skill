library(pheatmap)

data <- read.csv("E:/E download/demo1/gene-viz-generator/evals/expression_matrix.csv", row.names = 1)
data <- as.matrix(data)

pheatmap(data,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         scale = "row",
         main = "Gene Expression Heatmap",
         fontsize_row = 10,
         fontsize_col = 12,
         color = colorRampPalette(c("blue", "white", "red"))(100))