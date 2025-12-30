# ===== 1. 加载 R 包 =====
library(vegan)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(eoffice)

setwd("D:/盐湖/写作/RDA")

# ===== 2. 设置字体（Windows）=====
windowsFonts(A = windowsFont("Times New Roman"))

# ===== 3. 读取数据 =====
otu <- read.csv("OTU总.csv", row.names = 1, check.names = FALSE)
env <- read.csv("env总.csv", row.names = 1, check.names = FALSE)
dom <- read.csv("DOM总.csv", row.names = 1, check.names = FALSE)
group <- read.csv("Group总.csv", row.names = 1, check.names = FALSE)

# ===== 4. 数据预处理 =====
otu <- t(otu)
otu_hel <- decostand(otu, method = "hellinger")

env <- as.data.frame(scale(t(env)))
dom <- as.data.frame(scale(t(dom)))

# 合并解释变量（环境 + DOM）
all_exp <- cbind(env, dom)

# 检查样本是否一致
stopifnot(identical(rownames(otu_hel), rownames(all_exp)),
          identical(rownames(otu_hel), rownames(group)))

# 合并分组信息
group$Sample <- rownames(group)
otu_df <- as.data.frame(otu_hel)
otu_df$Sample <- rownames(otu_df)
plot_group <- merge(otu_df, group, by = "Sample")

# ===== 5. RDA分析 =====
rda <- rda(otu_hel ~ ., data = all_exp)

# 样本坐标
rda_sites <- as.data.frame(scores(rda, display = "sites", choices = 1:2, scaling = 2))
rda_sites$Sample <- rownames(rda_sites)
rda_sites <- merge(rda_sites, group, by = "Sample")

# 环境+DOM显著变量筛选（envfit）
fit <- envfit(rda, all_exp, permutations = 999)
fit_vec <- scores(fit, display = "vectors")
fit_pvals <- fit$vectors$pvals
fit_df <- as.data.frame(fit_vec)
fit_df$pval <- fit_pvals
fit_df <- subset(fit_df, pval < 0.01)
fit_df$Variable <- rownames(fit_df)

# 解释比例
rda1 <- round(summary(rda)$cont$importance[2, 1] * 100, 2)
rda2 <- round(summary(rda)$cont$importance[2, 2] * 100, 2)

# ===== 6. 绘图美化版（ggplot） =====
col_palette <- c("#F2A2AF", "#9384B4", "#83B9BB", "#BCB5D0", "#B4E1F1", "#9B4234")

# ========== 设置4种不同图形（pch）显示四个组 ==========
shape_vals <- c(21, 22, 23, 24, 25, 21)  # 圆、方、上三角、菱形
names(shape_vals) <- unique(rda_sites$group)

# ===== 给箭头添加分组（来源：env / dom） =====
fit_df$Source <- ifelse(fit_df$Variable %in% colnames(env), "Environment", "DOM")

# ===== 更新绘图代码 =====
gg_rda <- ggplot(rda_sites, aes(x = RDA1, y = RDA2)) +
  # 样本点（四色形状+黑边）
  geom_point(aes(shape = group, fill = group), size = 4, stroke = 1, color = "black") +
  # 每组的凸包区域
  stat_chull(aes(group = group, fill = group), geom = "polygon", alpha = 0.4, color = NA) +
  # X=0 Y=0 两条参考网格线
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5, color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "gray50") +
  # 显著箭头（颜色按来源）
  geom_segment(data = fit_df, 
               aes(x = 0, y = 0, xend = RDA1, yend = RDA2, color = Source),
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"), #箭头大小
               linewidth = 0.6, inherit.aes = FALSE) + #箭头线大小
  # 显著变量名称
  geom_text_repel(data = fit_df, 
                  aes(x = RDA1, y = RDA2, label = Variable, color = Source),
                  size = 4.5, fontface = "bold", family = "A", show.legend = FALSE, max.overlaps = 100) +#箭头字体大小
  # 标签轴
  xlab(paste0("RDA1 (", rda1, "%)")) +
  ylab(paste0("RDA2 (", rda2, "%)")) +
  # 图形、颜色控制
  scale_shape_manual(values = shape_vals) +
  scale_fill_manual(values = col_palette) +
  scale_color_manual(values = c("Environment" = "#0072B2", "DOM" = "#D55E00",  # 箭头颜色
                                setNames(col_palette, names(shape_vals)))) +    # 样本颜色
  # 主题风格
  theme_bw(base_family = "A") +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 16, face = "bold", color = "black"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14, face = "bold"),
    legend.key = element_rect(fill = "transparent"),
    plot.title = element_text(size = 18, hjust = 0.5, face = "bold")
  )

# 显示图
print(gg_rda)

# ===== 7. 导出图为 PPT =====
topptx(gg_rda, filename = "RDA_环境_DOM_融合图（总）.pptx", width = 8, height = 6)

