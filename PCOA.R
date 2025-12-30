# 清空环境变量
rm(list=ls())

# 加载所需的包
library(ggplot2)
library(ggExtra)
library(vegan)
library(ggthemes)
library(ggforce)

# 设置工作路径
setwd("D:/小赵")

# 加载种水平物种丰度表（CSV格式）
data <- read.csv("PCoA.csv", header = TRUE, sep = ",", row.names = 1)

# 计算所有物种相对丰度
data <- data / apply(data, 2, sum)
data <- t(data)  # 转置

# 加载分组表（CSV格式）
group <- read.csv("Group.csv", sep = ',', stringsAsFactors = TRUE)


# 计算 Bray-Curtis 距离矩阵
bray <- vegdist(data, method = 'bray')
bray <- as.matrix(bray)
write.csv(bray, "bray-crutis.csv")  

# 进行 PCoA 分析，提取前三个维度
pcoa <- cmdscale(bray, k = 3, eig = TRUE)

# 提取样本点坐标
pcoa_data <- data.frame(pcoa$points)
pcoa_data$Sample_ID <- rownames(pcoa_data)
names(pcoa_data)[1:3] <- paste0("PCoA", 1:3)

# 计算解释量
eig <- pcoa$eig
eig_percent <- round(eig / sum(eig) * 100, 1)

# 结合分组信息
pcoa_result <- cbind(pcoa_data, group)

# 👉 添加这一行：
write.csv(pcoa_result, "PCoA_coordinates.csv", row.names = FALSE)
write.csv(pcoa_data, "PCoA_coordinates_no_group.csv", row.names = FALSE)

# 进行 PERMANOVA 分析
dune.div <- adonis2(data ~ group, data = group, permutations = 999, method = "bray")
dune_adonis <- paste0("adonis R2: ", round(dune.div$R2, 2), "; P-value: ", dune.div$`Pr(>F)`)

# **绘制 PCoA 基础图**
## ========= 画基础 PCoA 点图 ========= ##
p <- ggplot(pcoa_result, aes(x = PCoA1, y = PCoA2)) +
  # 点：颜色 & 形状按分组
  geom_point(aes(color = group, shape = group), size = 5) +
  
  # 轴标题 + adonis 结果
  labs(
    x = paste("PCoA 1 (", eig_percent[1], "%)", sep = ""),
    y = paste("PCoA 2 (", eig_percent[2], "%)", sep = ""),
    caption = dune_adonis
  ) +
  
  # 颜色 & 形状沿用你原来的
  scale_colour_manual(values = c("#F2A2AF", "#9384B4", "#83B9BB", 
                                 "#BCB5D0", "#B4E1F1", "#9B4234")) +
  scale_shape_manual(values = c(15, 16, 17, 18, 15, 16)) +
  
  # 主题设置
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    text = element_text(family = "serif", face = "bold"),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(color = 'black', fill = 'transparent'),
    axis.text = element_text(color = "black", size = 13)
  ) +
  
  # 0 线
  geom_hline(aes(yintercept = 0), colour = "#BEBEBE", linetype = "dashed") +
  geom_vline(aes(xintercept = 0), colour = "#BEBEBE", linetype = "dashed")

## ========= 用 ggforce 画“透明虚线椭圆” ========= ##
p <- p +
  ggforce::geom_mark_ellipse(
    aes(
      x = PCoA1,
      y = PCoA2,
      group = group,
      colour = group   # 椭圆边框颜色 = 分组颜色
    ),
    fill = NA,              # 不填充，内部透明
    linetype = 2,           # 虚线
    linewidth = 0.8,        # 线宽
    alpha = 0.8,              # 线条完全可见
    expand = unit(3, "mm"),
    show.legend = FALSE     # 不单独给椭圆加图例，颜色跟点共用
  )

# 预留一点 y 轴空间（可留可不留）
p <- p + expand_limits(
  y = c(
    min(pcoa_result$PCoA2) - 0.35,
    max(pcoa_result$PCoA2) + 0.35
  )
)

print(p)

## ========= 加边缘密度图（不变） ========= ##
p_marginal <- ggMarginal(
  p,
  type = 'density',
  margins = 'both',
  size = 2.5,
  groupColour = FALSE,
  groupFill = TRUE
)

print(p_marginal)

## ========= 保存图 ========= ##
ggsave("bray_pcoa_main.tiff", plot = p, width = 8, height = 6, dpi = 600)
ggsave("bray_pcoa_marginal.tiff", plot = p_marginal, width = 8, height = 6, dpi = 600)
