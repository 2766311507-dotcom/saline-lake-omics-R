rm(list=ls())

# 加载所需的包
library(ggplot2)
library(ggExtra)
library(vegan)
library(ggthemes)

# 设置工作路径
setwd("D:/盐湖/写作/室内/细菌/β多样性/NMDS/高盐")

# 加载种水平物种丰度表（CSV 格式）
data <- read.csv("otu_table.csv", header = TRUE, sep = ",", row.names = 1)

# 计算所有物种相对丰度
data <- data / apply(data, 2, sum)
data <- t(data)

# 加载分组表 group（CSV 格式）
group <- read.csv("Group.csv", sep = ",", stringsAsFactors = FALSE)

# 计算 Bray-Curtis 距离
bray <- vegdist(data, method = 'bray')
bray <- as.matrix(bray)
write.csv(bray, "bray-crutis.csv", row.names = TRUE)

# 进行 PCoA 分析
pcoa <- cmdscale(bray, k = 3, eig = TRUE)

# 进行 NMDS 分析
nmds <- metaMDS(bray, k = 3)

# 计算 NMDS 应力值
stress <- round(nmds$stress, 3)
print(stress)

# 提取 NMDS 轴得分
nmds_dis <- data.frame(nmds$points)

# 评估 NMDS 结果
stressplot(nmds)

# 添加样本 ID
nmds_dis$Sample_ID <- rownames(nmds_dis)

# PCoA 结果和物种表合并
nmds_result <- cbind(nmds_dis, group)

# ---------------------------- 绘制 NMDS 结果 ----------------------------

# 使用 ggplot2 绘制 NMDS 散点图
p1 <- ggplot(data = nmds_result, aes(x = MDS1, y = MDS2, color = group)) +  
  # 添加散点，形状和颜色均根据 group 分组
  geom_point(aes(color = group, shape = group), size = 5) +  
  # 添加坐标轴标签和图例说明（Stress 值）
  labs(x = "NMDS 1",
       y = "NMDS 2",
       caption = paste('Stress =', stress)) +  
  # 手动设定不同组别的颜色（可修改为其他颜色）
  scale_colour_manual(values = c("#F2A2AF", "#B4E1F1", "#9384B4", "#BCB5D0", "#83B9BB", "#9B4234")) + 
  scale_shape_manual(values = c(16, 17, 18, 15, 17, 16)) +  # 手动设置散点形状
  # 设置主题样式（调整图例位置、隐藏图例标题、去除背景网格）
  theme(
    text = element_text(family = "serif", face = "bold"),  # **全局字体设置**
    legend.position.inside = c(0.9, 0.8),  # 设定图例位置
    legend.title = element_blank(),  # 移除图例标题
    panel.grid = element_blank(),  # 去除背景网格线
    plot.title = element_text(hjust = 0),  # 设置标题左对齐
    panel.grid.major = element_blank(),  # 去除主要网格线
    panel.grid.minor = element_blank(),  # 去除次要网格线
    panel.background = element_rect(fill = 'transparent', color = NA),  # 背景透明，无边框
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),  # ✅ 设置黑色边框粗细
    axis.title = element_text(face = "bold", size = 16), # 轴标题大小
    axis.text = element_text(color = "black", size = 14)  # 轴文本颜色及大小
  ) +
  # 添加水平和垂直虚线（代表原点，便于观察数据分布）
  geom_hline(aes(yintercept = 0), colour = "#BEBEBE", linetype = "dashed") +
  geom_vline(aes(xintercept = 0), colour = "#BEBEBE", linetype = "dashed")

# -------------------------- 添加置信椭圆 --------------------------

# 置信椭圆用于展示组内数据的分布趋势
p2 <- p1 + stat_ellipse(data = nmds_result, 
                        geom = "polygon",  # **以多边形方式绘制置信椭圆**
                        level = 0.9,  # **设置置信区间为 90%**
                        linetype = 2,  # **设置椭圆边界为虚线**
                        linewidth = 0.9,  # **调整椭圆边界线宽，使其更明显**
                        aes(color = group),  # **边界线颜色与 group 变量匹配**
                        fill = NA,  # **不填充颜色，使椭圆内部透明**
                        alpha = 1,  # **确保边框完全可见**
                        show.legend = TRUE)  # **在图例中显示边界颜色** 

# 显示带置信椭圆的 NMDS 图
print(p2)

# ------------------------ 保存 NMDS 置信椭圆图 ------------------------

# 以高分辨率保存为 PNG 格式（600 dpi 确保高清）
ggsave('NMDS(高盐).tiff', p2, width = 6, height = 4.5, dpi = 600)

# -------------------- 添加边缘箱线图以展示数据分布 --------------------

p2 <- p2 + theme(
  legend.position = "bottom",  # 图例放在底部
  legend.direction = "horizontal",  # 图例水平排列
  legend.text = element_text(size = 13)  # 设置图例文本字体大小
)

# 重新绘制带边缘箱线图的 NMDS 结果
ggMarginal(
  p2,
  type = 'boxplot',  # 可选 "density", "histogram", "violin", "densigram"
  margins = 'both',  # 在 X 和 Y 轴两侧都添加边缘分布
  size = 3.5,  # 边缘箱线图大小
  groupColour = FALSE,  # 不绘制分组边框颜色
  groupFill = TRUE  # 让填充颜色与 group 变量对应
)

ggsave('NMDS_with_marginal.tiff', last_plot(), width = 8, height = 6, dpi = 600)