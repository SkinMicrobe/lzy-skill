---
name: gene-viz-generator
description: |
  生成基因簇可视化的R代码。用于用户上传基因表达数据、聚类结果、基因簇文件(GBK)时，自动分析数据结构并生成可运行的R脚本来可视化绘图。包括热图、火山图、PCA/UMAP降维图、韦恩图、基因簇结构图等。务必生成R脚本（而非Python），根据数据结构自动推荐可视化类型，不需要询问用户。
---

# Skill: 基因可视化R代码生成器

## 重要提醒

**必须生成R脚本。用户要的是R代码，不是Python代码。永远不要生成Python脚本。**

## 核心功能

**必须生成R脚本，不是Python。** 用户要求的是R代码。

当用户上传基因相关数据文件（CSV、TSV、文本文件等）或请求生成基因可视化代码时，此技能将：
1. 读取并分析用户上传的文件结构
2. 根据数据结构**自动**推荐合适的可视化类型（不询问用户）
3. 生成**R脚本**
4. 确保脚本包含完整的数据加载、可视化、保存流程

## 工作流程

### 1. 读取并分析文件

用户上传文件后，首先读取文件并分析其结构：
- 检查文件格式（CSV、TSV、TXT、GBK等）
- 识别列名和列类型
- 检测是否包含基因名、表达值、聚类标签等信息
- 确定数据维度（基因数 x 样本数）

### 2. 自动推荐可视化方案

**根据数据结构自动决定可视化类型，用户不问就不需要询问。**

规则如下：
- 包含log2FC和pvalue/adjusted pvalue列 → 火山图（volcano plot）
- 包含PC1,PC2,PC3或t-SNE坐标列 → PCA/UMAP降维图
- 包含cluster分组列 → 聚类可视化
- 基因x样本表达矩阵 → 热图（heatmap）
- 多组基因集比较 → 韦恩图（Venn diagram）
- 时间序列数据 → 线图
- **GenBank(.gbk)文件** → **基因簇结构图（gene cluster map）**

### 2.1 GenBank文件识别

识别GenBank文件特征：
- 文件扩展名为 .gbk 或 .gb
- 文件内容包含 "LOCUS" 行
- 包含 "FEATURES" 部分
- 包含 CDS 特征

处理流程：
1. 使用 readLines() 读取文件（不要用scan或其他方式）
2. 用 grep("     CDS", lines) 查找所有CDS行（注意6个空格缩进）
3. 用 regexpr("[0-9]+\\.\\.[0-9]+", loc_str) 提取位置
4. 检查 strand（+ 或 -）判断互补链
5. 可选：提取 /gene= 和 /gene_kind= 属性

### 3. 生成R脚本

**必须生成R脚本，不是Python脚本。**

使用的R包推荐（按优先级）：
- pheatmap 或 ComplexHeatmap（热图）
- ggplot2（通用绘图）
- ggrepel（标签）
- RColorBrewer（配色）

### 3.1 GenBank文件可视化模板

解析GenBank文件的R脚本模板（带防重叠标签和箭头连线）：

```r
setwd("工作目录")

# 安装并加载必要包
if (!require("ggplot2")) install.packages("ggplot2")
library(ggplot2)
if (!require("ggrepel")) install.packages("ggrepel")
library(ggrepel)

# 读取文件 - 必须使用readLines
gbk_file <- "文件名.gbk"
lines <- readLines(gbk_file)
cat("File loaded, total lines:", length(lines), "\n")

# 查找CDS行 - 注意6个空格
cds_idx <- grep("     CDS", lines)
cat("CDS lines found:", length(cds_idx), "\n")

gene_data <- data.frame(
  start = numeric(),
  end = numeric(),
  strand = character(),
  gene = character(),
  gene_kind = character()
)

for (i in cds_idx) {
  line <- lines[i]

  location_line <- sub(".*CDS", "", line)
  location_line <- trimws(location_line)

  if (grepl("[0-9]+\\.\\.[0-9]+", location_line)) {
    loc <- regmatches(location_line, regexpr("[0-9]+\\.\\.[0-9]+", location_line))
    pos <- regexpr("\\.\\.", loc)
    st <- as.integer(substr(loc, 1, pos - 1))
    en <- as.integer(substr(loc, pos + 2, nchar(loc)))

    strand <- "+"
    if (grepl("complement", line)) {
      strand <- "-"
    }

    gene_name <- ""
    gene_kind <- ""

    for (j in (i+1):min(i+10, length(lines))) {
      if (grepl("/gene=", lines[j])) {
        gene_name <- sub(".*/gene=\"", "", lines[j])
        gene_name <- sub("\".*", "", gene_name)
      }
      if (grepl("/gene_kind=", lines[j])) {
        gene_kind <- sub(".*/gene_kind=\"", "", lines[j])
        gene_kind <- sub("\".*", "", gene_kind)
      }
    }

    if (!is.na(st) && !is.na(en)) {
      gene_data <- rbind(gene_data, data.frame(
        start = st,
        end = en,
        strand = strand,
        gene = gene_name,
        gene_kind = gene_kind
      ))
    }
  }
}

cat("Genes parsed:", nrow(gene_data), "\n")

if (nrow(gene_data) == 0) {
  cat("ERROR: No genes parsed!\n")
  q()
}

gene_data$gene_kind[gene_data$gene_kind == ""] <- "other"

# 颜色映射
kind_colors <- c(
  "biosynthetic" = "#E74C3C",
  "biosynthetic-additional" = "#3498DB",
  "regulatory" = "#2ECC71",
  "transport" = "#F39C12",
  "other" = "#95A5A6"
)

gene_data$color <- sapply(gene_data$gene_kind, function(x) {
  for (k in names(kind_colors)) {
    if (grepl(k, x, ignore.case = TRUE)) return(kind_colors[k])
  }
  kind_colors["other"]
})

# ===== 防重叠标签处理 =====
gene_data$y_pos <- ifelse(gene_data$strand == "+", 1, 0)
gene_data$mid <- (gene_data$start + gene_data$end) / 2

num_genes <- nrow(gene_data)
layer_assign <- rep(1:3, length.out = num_genes)
y_offset_vec <- ifelse(layer_assign == 1, 0.6, ifelse(layer_assign == 2, 0.9, 1.2))

gene_data$label_y <- ifelse(gene_data$strand == "+", gene_data$y_pos + y_offset_vec, gene_data$y_pos - y_offset_vec)
gene_data$y_start <- ifelse(gene_data$strand == "+", gene_data$y_pos + 0.3, gene_data$y_pos - 0.3)

# 为箭头单独创建数据框
arrow_data <- data.frame(
  x = gene_data$mid,
  xend = gene_data$mid,
  y = gene_data$y_start,
  yend = gene_data$label_y
)

# ===== 绘图（重要：每个图层都要指定data参数避免美学属性找不到） =====
p <- ggplot() +
  geom_rect(data = gene_data, aes(xmin = start, xmax = end, ymin = y_pos - 0.3, ymax = y_pos + 0.3),
            fill = gene_data$color, color = "black", alpha = 0.8, linewidth = 0.5, show.legend = FALSE) +
  scale_fill_identity() +
  geom_segment(data = arrow_data,
              aes(x = x, xend = xend, y = y, yend = yend),
              arrow = arrow(length = unit(0.15, "cm"), ends = "last"),
              color = "#333333", linewidth = 0.3, alpha = 0.6, show.legend = FALSE) +
  geom_text_repel(data = gene_data, aes(x = mid, y = label_y, label = gene),
                size = 2, angle = 45, hjust = 0,
                direction = "y", force = 0.5,
                segment.color = NA) +
  labs(
    title = "Gene Cluster Structure (基因簇结构图)",
    subtitle = paste("Total genes:", nrow(gene_data), "| Source:", gbk_file),
    x = "Position (bp)",
    y = ""
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ) +
  scale_y_continuous(expand = c(0, 0), limits = c(-0.5, 2.0)) +
  xlim(0, max(gene_data$end) * 1.1)

ggsave("gene_cluster_map.png", p, width = 16, height = 8, dpi = 300)
cat("Saved: gene_cluster_map.png\n")

# 生成图例
kind_labels <- c(
  "biosynthetic" = "Biosynthetic (核心合成酶)",
  "biosynthetic-additional" = "Biosynthetic-additional (辅助合成)",
  "regulatory" = "Regulatory (调控蛋白)",
  "transport" = "Transport (转运蛋白)",
  "other" = "Other (其他)"
)

legend_df <- data.frame(
  category = unname(kind_labels),
  color = unname(kind_colors),
  x = 1:5,
  y = 1:5
)

p_legend <- ggplot(legend_df, aes(x = x, y = y, fill = color, label = category)) +
  geom_tile() +
  geom_text(x = legend_df$x + 0.5, y = legend_df$y, label = legend_df$category, hjust = 0, size = 4) +
  scale_fill_identity() +
  labs(
    title = "图例 (Legend)",
    subtitle = "基因功能分类颜色说明"
  ) +
  theme_bw() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  ) +
  xlim(0, 6) +
  ylim(0, 6)

ggsave("gene_cluster_legend.png", p_legend, width = 8, height = 6, dpi = 300)
cat("Saved: gene_cluster_legend.png\n")

cat("\n=== 图注说明 (Figure Legend) ===\n")
cat("1. 基因簇结构图展示了一个生物合成基因簇中所有预测的CDS（编码序列）\n")
cat("2. X轴表示基因在簇中的位置（单位：bp）\n")
cat("3. 颜色说明：\n")
for (i in 1:length(kind_labels)) {
  cat(sprintf("   - %s: %s\n", names(kind_labels)[i], kind_labels[i]))
}
cat("4. 正义链(+)基因位于上方，反义链(-)基因位于下方\n")
cat("5. 基因名称通过箭头引出标注在基因上方/下方，避免重叠\n")

cat("Done!\n")
```

### 3.2 常见错误及处理

**错误1: "替换数据里有1行，但数据有0"**
原因：数据框为空（0行），无法添加列
解决：先确保数据不为空再添加列，或创建初始数据框

**错误2: "Cannot read clipboard"**
原因：代码引用了系统剪贴板
解决：移除所有涉及clipboard的代码

**错误3: "geom_rect() requires two of the following aesthetics: ymin, ymax, y, or height"**
原因：geom_rect() 在 aes() 中只指定了 y，但没有指定 ymin 和 ymax
解决：使用 `aes(xmin = start, xmax = end, ymin = 0.7, ymax = 1.3)` 而非 `aes(xmin = start, xmax = end, y = 1)`

**错误4: GenBank解析返回0个基因**
原因：
1. 正则表达式不正确
2. CDS行缩进不匹配（需要6个空格 + "CDS"）
3. 文件读取方式错误

解决：
- 使用 grep("     CDS", lines) 而非 grep("CDS", lines)
- 先用 cat() 打印调试信息确认找到CDS行
- 检查文件格式

**错误5: "Problem while computing aesthetics: 找不到对象 'y_pos'"**
原因：在ggplot中使用了不同数据源的图层，但没有正确传递数据
解决：
1. 每个geom_xxx()都要显式指定data参数
2. 不能在ggplot()的aes()中引用其他数据框的列
3. 为不同数据源的图层分别创建独立的数据框

示例（正确写法）：
```r
# 先计算所有需要的列到gene_data
gene_data$y_pos <- ...
gene_data$mid <- ...
gene_data$label_y <- ...

# 为箭头单独创建数据框
arrow_data <- data.frame(
  x = gene_data$mid,
  xend = gene_data$mid,
  y = gene_data$y_start,
  yend = gene_data$label_y
)

# 绘图时每个图层都要指定data
p <- ggplot() +
  geom_rect(data = gene_data, aes(xmin = start, xmax = end, ymin = y_pos - 0.3, ymax = y_pos + 0.3),
            fill = gene_data$color, ...) +
  geom_segment(data = arrow_data, aes(x = x, xend = xend, y = y, yend = yend), ...) +
  geom_text_repel(data = gene_data, aes(x = mid, y = label_y, label = gene), ...)
```

**错误6: 标签文字重叠**
原因：多个基因位置相近，标签挤在一起
解决：使用ggrepel包自动防重叠，或手动分配多层y_offset

### 3.3 图注要求

生成的基因簇可视化脚本必须包含：
1. **独立的图例图片** - 保存为单独的 `*_legend.png` 文件，展示颜色对应的功能分类
2. **控制台图注输出** - 运行时打印图注说明，包含：
   - 图表标题和描述
   - X轴含义（位置 bp）
   - 颜色对应的功能分类（中英文）
   - 正负链表示方式
   - 基因名称标注位置

脚本结构：

```r
# 加载必要的包（如果没有则安装后再加载）
# 读取数据文件
# 数据预处理（如果有需要）
# 可视化绘图
# 保存图片到文件
```

## 输出格式

**必须使用R脚本格式，不是Python。**

生成的R脚本必须：
- 使用UTF-8编码
- 包含中文注释
- 使用文件路径变量，方便用户替换输入文件路径
- **必须包含数据验证步骤（检查是否成功解析到数据）**
- 生成高清图片（至少300 DPI）
- 运行前先打印调试信息确认文件读取成功

## 脚本保存位置

生成的R脚本保存到用户指定目录或当前工作目录，文件名格式：
- `gene_visualization_[可视化类型].R`

示例文件名：
- `gene_visualization_heatmap.R`
- `gene_visualization_volcano.R`
- `gene_visualization_pca.R`

## 自动决策规则（重要）

**不要询问用户想要哪种可视化。根据数据列名自动决定：**
- 如果数据有 log2FC + pvalue/adjust_p → 火山图
- 如果数据有 PC1/PC2/PC3 列 → PCA图
- 如果数据有 cluster 列 → 聚类可视化
- 如果是基因x样本矩阵 → 热图

## 示例

### 示例输入
用户上传 `expression_matrix.csv`，包含基因名和样本表达值。

### 生成的脚本流程
1. 读取CSV文件
2. 检查数据结构（基因x样本矩阵）
3. 生成热图可视化代码
4. 保存为 `gene_visualization_heatmap.R`