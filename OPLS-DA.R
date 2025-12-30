install.packages("pacman")

library(pacman)

pacman::p_load(c("impute", "pcaMethods", "globaltest", "GlobalAncova", "Rgraphviz", "preprocessCore", "genefilter", "sva", "limma", "KEGGgraph", "siggenes","BiocParallel", "MSnbase", "multtest","RBGL","edgeR","fgsea","httr","qs"))


# Step 1: Install devtools
install.packages("devtools")
library(devtools)

# Step 2: Install MetaboAnalystR without documentation
devtools::install_github("xia-lab/MetaboAnalystR", build = TRUE, build_vignettes = FALSE)

# ========================
# 📦 安装和加载必要包
# ========================
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("ropls")

library(ropls)
library(ggplot2)

# ========================
# 📂 读取数据
# ========================
# 设置工作目录为数据所在路径
setwd("D:/盐湖/写作/室内/代谢/OPLS-DA") # 请替换为本地路径

# 读取代谢物数据和分组信息
metabo <- read.csv("数据.csv", row.names = 1, check.names = FALSE)
group <- read.csv("group.csv")

metabo <- t(metabo)

# 确保样本顺序一致
group <- group[match(rownames(metabo), group$SampleID), ]
Y <- as.factor(group$Group)

# ========================
# 🚀 构建 OPLS-DA 模型
# ========================
set.seed(123)
opls_model <- opls(metabo, Y, predI = 1, orthoI = 1)  # 删除 plotL 参数

summary(opls_model)  # 查看模型整体信息
R2X <- getSummaryDF(opls_model)$`R2X(cum)`  # 预测主成分解释率
R2Y <- getSummaryDF(opls_model)$`R2Y(cum)`  # 响应变量解释率

# ========================
# 📊 绘制 OPLS-DA 得分图
# ========================
# 提取得分值
score_df <- data.frame(
  Sample = rownames(metabo),
  x = getScoreMN(opls_model)[, 1],
  y = getScoreMN(opls_model, orthoL = TRUE)[, 1],
  Group = Y
)

p <- ggplot(score_df, aes(x = x, y = y, color = Group, shape = Group)) +
  geom_point(size = 5) +
  stat_ellipse(geom = "polygon", level = 0.9, linetype = 2,
               linewidth = 0.9, aes(color = Group), fill = NA, alpha = 1) +
  labs(
    x = "OPLS-DA 1 (38.5%)",
    y = "Orthogonal 1 (21.7%)"
  ) +
  scale_colour_manual(values = c("#F2A2AF", "#B4E1F1", "#9384B4", "#BCB5D0", "#83B9BB", "#9B4234")) +
  scale_shape_manual(values = c(16, 17, 18, 15, 17, 16)) +
  theme(
    text = element_text(family = "serif", face = "bold"),
    legend.position.inside = c(0.9, 0.8),  # ✅ 用新版写法
    legend.title = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = 'transparent', color = NA),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
    axis.title = element_text(face = "bold", size = 16),
    axis.text = element_text(color = "black", size = 14)
  ) +
  geom_hline(yintercept = 0, colour = "#BEBEBE", linetype = "dashed") +
  geom_vline(xintercept = 0, colour = "#BEBEBE", linetype = "dashed")

p
# 保存为 PDF（矢量图，适合出版）
ggsave("OPLS-DA_score_plot.tiff", p, width = 6, height = 4.5, dpi = 600, device = cairo_pdf)

library(eoffice)
topptx(p, file = "OPLS-DA_score_plot.pptx", width = 6, height = 4.5)