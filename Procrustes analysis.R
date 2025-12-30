# ===== 加载必要包 =====
library(vegan)
library(ggplot2)
library(ggrepel)
library(dplyr)

# ===== 读取数据 =====
# 请将工作目录设置到包含两个文件的路径
setwd("D:/盐湖/写作/室内/DOM/质谱/普氏分析")  # ← 修改为你的实际路径

# ===== 2. 数据读取 =====
dom <- read.csv("DOM.csv", row.names = 1)
bac <- read.csv("细菌.csv", row.names = 1)

# 确保顺序一致
dom <- dom[order(rownames(dom)), ]
bac <- bac[order(rownames(bac)), ]

# 分别提取前两轴
dom_mat <- as.matrix(dom[, 1:2])
bac_mat <- as.matrix(bac[, 1:2])

# 分组信息
group_df <- data.frame(Sample = rownames(dom), Group = dom$Group)

# ===== 3. Procrustes & PROTEST =====
pro <- procrustes(bac_mat, dom_mat, symmetric = TRUE)
prot <- protest(bac_mat, dom_mat, permutations = 9999)

# M² 和 p 值（保留3位小数）
m2 <- round(prot$ss, 3)
pval <- round(prot$signif, 3)

# ===== 4. 准备绘图数据 =====
p <- data.frame(pro$Yrot)
q <- data.frame(pro$X)

colnames(p) <- c("X1", "X2")
colnames(q) <- c("X1", "X2")
p$Sample <- rownames(p)
q$Sample <- rownames(q)

# 合并分组信息
p <- merge(p, group_df, by = "Sample")
q <- merge(q, group_df, by = "Sample")

# ===== 5. 自定义颜色和形状 =====
group_colors <- c("#F2A2AF", "#9384B4", "#83B9BB", "#BCB5D0", "#B4E1F1", "#9B4234")
group_shapes <- c(15, 16, 17, 18, 15, 16)

# ===== 6. 绘图 =====
# ===== 最终版绘图代码（修复 segment + 主题美化） =====
# 先构建连接线的数据框
segments_df <- data.frame(
  x = q$X1,
  y = q$X2,
  xend = p$X1,
  yend = p$X2,
  Group = p$Group
)

# ===== 标注数据来源 =====
p$Type <- "DOM"
q$Type <- "Bacteria"

plot_data <- rbind(p, q)

# 连接线（仍然来自 segments_df，不变）
segments_df$Type <- "Link"

# ===== 绘图 =====

ggplot() +
  # 连线：细菌 → DOM
  geom_segment(data = segments_df,
               aes(x = x, y = y, xend = xend, yend = yend, color = Group),
               arrow = arrow(length = unit(0.15, "cm")),
               linewidth = 0.8, alpha = 0.7) +
  
  # 点图（细菌 & DOM 合并后统一绘制）
  geom_point(data = plot_data,
             aes(x = X1, y = X2, color = Group, shape = Type),
             size = 5, fill = "white") +
  
  # 辅助线
  geom_hline(yintercept = 0, color = "#BEBEBE", linetype = "dashed") +
  geom_vline(xintercept = 0, color = "#BEBEBE", linetype = "dashed") +
  
  # 显著性注释
  annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -1.2,
           label = paste0("M² = ", m2, ", p = ", pval),
           size = 5, family = "serif", fontface = "bold") +
  
  # 设置颜色和形状
  scale_colour_manual(values = group_colors) +
  scale_shape_manual(values = c("Bacteria" = 16, "DOM" = 17)) +  # 圆形 vs 三角形
  
  # 图例与主题
  labs(x = "PCoA1", y = "PCoA2") +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 20, family = "serif", face = "bold"),      # 图例文字变大加粗
    legend.key.size = unit(1.2, "lines"),                                         # 图例符号变大
    text = element_text(family = "serif", face = "bold"),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),            # 标题变大
    panel.background = element_rect(color = 'black', fill = 'transparent'),
    axis.text = element_text(color = "black", size = 20, face = "bold"),         # 坐标轴刻度变大加粗
    axis.title = element_text(face = "bold", size = 20)                          # 坐标轴标题变大
  )
geom_point(data = plot_data,
           aes(x = X1, y = X2, color = Group, shape = Type, fill = Group),
           size = 5, stroke = 2) +
  scale_shape_manual(values = c("Bacteria" = 21, "DOM" = 24)) +
  scale_fill_manual(values = rep("white", length(group_colors))) +

ggsave("Procrustes Analysis.pdf", width = 8, height = 6, dpi = 600)
ggsave("Procrustes Analysis.tiff", width = 8, height = 6, dpi = 600)