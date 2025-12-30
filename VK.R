setwd("D:/盐湖/写作/室内/VK")
# 加载必要的R包
library(ggplot2)
library(readr)
library(dplyr)
library(Cairo)

# 读取数据
data <- read_csv("HSS_D0.csv")

# 查看列名
print(names(data))

# 如果列名中有 /，则进行重命名
colnames(data) <- gsub("/", "_", colnames(data))

# 检查修正后的列名
print(names(data))

# 重新绘制 Van Krevelen 图
ggplot(data, aes(x = O_C, y = H_C, fill = category)) +  # **用 fill 控制颜色**
  geom_point(size = 1.6, alpha = 1, stroke = 0.3, color = "black", shape = 21) +  # size控制图上点的大小
  
  # **设置填充颜色**
  scale_fill_manual(values = c("CHO" = "#f4a45f", "CHNO" = "#6AB957", "CHSNO" = "#ff69b4", 
                               "CHSO" = "#82C0FF")) +
  
  # **移除 scale_color_manual()，避免和 fill 冲突**
  # **外边框（四条边线）**
  geom_segment(aes(x = 0, xend = 0.3, y = 2.0, yend = 2.0), color = "black", linetype = "dashed", linewidth = 0.3) +  # 顶部外边框
  geom_segment(aes(x = 1.2, xend = 1.2, y = 0.5, yend = 2.2), color = "black", linetype = "dashed", linewidth = 0.3) +  # 右侧外边框
  geom_segment(aes(x = 0, xend = 0, y = 0.2, yend = 2.0), color = "black", linetype = "dashed", linewidth = 0.3) +  # 左侧外边框
  geom_segment(aes(x = 0.3, xend = 1.2, y = 2.2, yend = 2.2), color = "black", linetype = "dashed", linewidth = 0.3) +  # 左侧外边框
  # **内部分割线**
  geom_segment(aes(x = 0, xend = 1.2, y = 1.5, yend = 1.5), color = "black", linetype = "dashed", linewidth = 0.3) +  # 分割 Lipids & Carbohydrates
  geom_segment(aes(x = 0, xend = 0.67, y = 0.7, yend = 0.7), color = "black", linetype = "dashed", linewidth = 0.3) +  # Condensed Aromatics 上边界
  geom_segment(aes(x = 0.67, xend = 1.2, y = 0.5, yend = 0.5), color = "black", linetype = "dashed", linewidth = 0.3) +  # Tannin 上边界
  geom_segment(aes(x = 0, xend = 0.67, y = 0.2, yend = 0.2), color = "black", linetype = "dashed", linewidth = 0.3) +  # Condensed Aromatics 底部
  geom_segment(aes(x = 0.3, xend = 0.3, y = 1.5, yend = 2.2), color = "black", linetype = "dashed", linewidth = 0.3) +  # Lipids & Proteins
  geom_segment(aes(x = 0.55, xend = 0.55, y = 1.5, yend = 2.2), color = "black", linetype = "dashed", linewidth = 0.3) +  # Proteins & Amino Sugars
  geom_segment(aes(x = 0.67, xend = 0.67, y = 0.2, yend = 2.2), color = "black", linetype = "dashed", linewidth = 0.3) +  # Amino Sugars & Carbohydrates
  geom_segment(aes(x = 0.1, xend = 0.1, y = 0.7, yend = 1.5), color = "black", linetype = "dashed", linewidth = 0.3) +  # Unsaturated Hydrocarbons & Lignin-like
  geom_segment(aes(x = 0.67, xend = 0.67, y = 0, yend = 0), color = "black", linetype = "dashed", linewidth = 0.3) +  # Condensed Aromatics & Tannin
  
  # 主题
  
  # **添加文本标签**
  annotate("text", x = 0.15, y = 1.75, label = "I", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.4, y = 1.75, label = "II", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.6, y = 1.75, label = "III", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.8, y = 1.75, label = "IV", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.35, y = 1.2, label = "VI", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.8, y = 1.2, label = "VII", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.05, y = 1.2, label = "V", size = 5, fontface = "bold", family = "serif") +
  annotate("text", x = 0.3, y = 0.4, label = "VIII", size = 5, fontface = "bold", family = "serif") +

  # **修改 X 轴和 Y 轴标题**
  labs(x = "O/C ",  # 修改 X 轴标题
       y = "H/C",  # 修改 Y 轴标题
       fill = "Category") +       # 修改图例标题
  
  # **单独调整图例中的点大小**
  guides(fill = guide_legend(override.aes = list(size = 4))) +  # 让图例的点比图上点大
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),  # **彻底去掉所有网格线**
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),  # **保持黑色边框**
    text = element_text(family = "serif", face = "bold", size = 14),  
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),  
    legend.position = "right",  
    legend.text = element_text(size = 16),  
    axis.text = element_text(size = 16),
    axis.title = element_text(face = "bold", size = 16)  
  ) 
ggsave("HSS_D0.tiff", width = 6, height = 4, dpi = 600)  # PDF 格式 
ggsave("HSS_D0.pdf", width = 6, height = 4, dpi = 600)  # PDF 格式 

# 按区域划分类别（基于 O/C 和 H/C）
data$Compound_Class <- with(data, case_when(
  O_C > 0   & O_C < 0.3  & H_C > 1.5 & H_C < 2.0  ~ "Lipid",
  O_C > 0.3 & O_C < 0.55 & H_C > 1.5 & H_C < 2.2  ~ "Protein",
  O_C > 0.55& O_C < 0.67 & H_C > 1.5 & H_C < 2.2  ~ "Amino Sugars",
  O_C > 0.67& O_C < 1.2  & H_C > 1.5 & H_C < 2.0  ~ "Carbohydrates",
  O_C > 0   & O_C < 0.1  & H_C > 0.7 & H_C < 1.5  ~ "Unsaturated Hydrocarbons",
  O_C > 0.1 & O_C < 0.67 & H_C > 0.7 & H_C < 1.5  ~ "Lignin-like",
  O_C > 0   & O_C < 0.67 & H_C > 0.2 & H_C < 0.7  ~ "Condensed Aromatics",
  O_C > 0.67& O_C < 1.2  & H_C > 0.5 & H_C < 1.5  ~ "Tannin",
  TRUE ~ "Unclassified"
))

# 统计各类所占比例
class_prop <- data %>%
  group_by(Compound_Class) %>%
  summarise(Count = n()) %>%
  mutate(Proportion = Count / sum(Count))

# 查看结果
print(class_prop)

# 如需保存
write.csv(class_prop, "化合物比例HSS_D0.csv", row.names = FALSE)