#清理环境并加载包 
rm(list=ls()) 
# 设置工作目录
setwd("D:/盐湖/写作/代谢/火山图")
library(ggplot2) 
library(dplyr) 
library(RColorBrewer) 
library(grid) 
library(scales) 
library(ggrepel)
#读取数据 
df <- read.csv("作图数据.csv", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

# 查看列名
colnames(df)

#数据预处理 
df$group <- factor(df$group, levels = c("LSW_HSW", "LSI_HSI", "LSS_HSS")) 
#设置高级配色方案 
elegant_colors <- list( 
  up = "#2C3E50",   #深青灰色 
  down = "#E74C3C", #深红色 
  ns = "#95A5A6",   #优雅的灰色 
  LSW_HSW = "#34495E",  #深蓝灰色 
  LSI_HSI = "#2980B9",  #深蓝色 
  LSS_HSS = "#16A085",  #深青色 
  LPBAT_EW = "#CD9B9B",  #粉棕色
  HPBAT_EW = "#CD853F",
  HPE_LPE = "#EEC591",
  HPBAT_LPBAT = "#CDC8B1"
) 
#显著性分组 
df$group2 <- as.factor(ifelse(df$p_value < 0.05 & abs(df$log2FC) >= 2, 
                              ifelse(df$log2FC >= 2, 'up', 'down'), 'NS')) 
df$group2 <- factor(df$group2, levels = c("up", "down", "NS")) 
df_filtered <- df %>% filter(p_value < 0.05 & abs(log2FC) >= 2)

#添加标签 
df$label <- ifelse(df$p_value < 0.001 & abs(df$log2FC) >= 4, 
                   as.character(df$Compounds), '') 
#计算背景框范围 
df_bg <- df %>% 
  group_by(group) %>% 
  summarize(max_log2FC = max(log2FC), 
            min_log2FC = min(log2FC)) 
#-----------------
#主图绘制 
p <- ggplot() + 
  # 背景柱 
  geom_col(data = df_bg, 
           aes(x = group, y = max_log2FC), 
           fill = "#F5F5F5", 
           width = 0.62, 
           alpha = 0.7) + 
  geom_col(data = df_bg, 
           aes(x = group, y = min_log2FC), 
           fill = "#F5F5F5", 
           width = 0.62, 
           alpha = 0.7) + 
  # 数据点 
  geom_jitter(data = df_filtered, 
              aes(x = group, y = log2FC, color = group2), 
              size = 2, 
              width = 0.29, 
              alpha = 0.8) +
  # 分组标记 调整y值改条形的高度
  geom_col(data = df_bg, 
           aes(x = group, y = 0.8, fill = group), 
           width = 0.62) + 
  geom_col(data = df_bg, 
           aes(x = group, y = -0.8, fill = group), 
           width = 0.62) + 
  # 分组文字 
  # 分组文字 
  geom_text(
    data = df_bg, 
    aes(x = group, y = 0, label = group), 
    size = 6, 
    color = "white", 
    fontface = "bold",
    family = "serif"       # ← 加这一行即可
  ) +
  
  # 颜色设置 (保证图例出现)
  scale_color_manual(values = c("up" = "#E74C3C", "down" = "#2C3E50", "NS" = "#95A5A6"), 
                     name = "Significance") +  
  scale_fill_manual(values = c(
    "LSW_HSW" = "#34495E",   
    "LSI_HSI" = "#2980B9",  
    "HPE_EW" = "#16A085",  
    "LSS_HSS" = "#CD9B9B",
    "HPBAT_EW" = "#CD853F",
    "HPE_LPE" = "#EEC591",
    "HPBAT_LPBAT" = "#CDC8B1"
  ), name = "Group") +  
  
  # 确保图例显示
  guides(
    color = guide_legend(override.aes = list(size = 6, alpha = 1)),  
    fill = guide_legend(override.aes = list(size = 6))
  ) +  
  
  # 主题设置 (保留 X 轴刻度和标签)
  theme_bw() + 
  theme( 
    text = element_text(family = "serif", face = "bold", size = 18),
    axis.line.x = element_line(linewidth = 0.8, color = "black"),  # 保留 X 轴
    axis.text.x = element_text(size = 18, color = "black", face = "bold"),  # 保留 X 轴文本
    axis.ticks.x = element_line(linewidth = 0.8, color = "black"),  # 保留 X 轴刻度
    axis.line.y = element_line(linewidth = 0.8, color = "black"), 
    axis.text.y = element_text(size = 18, color = "black", face = "bold"), 
    axis.title = element_text(size = 14, color = "black", face = "bold"), 
    axis.ticks.y = element_line(linewidth = 0.8)
  ) 

print(p)
#-----------------导出------------------

ggsave("火山差异.pdf", 
       plot = p, 
       device = "pdf", 
       width = 10, 
       height = 6, 
       units = "in",
       dpi = 300)  # dpi仅影响栅格元素（如geom_point的形状）
#----------------导出表格------------------
# 查看对象类型
class(df_filtered)
# 查看前几行数据
head(df_filtered)
# 安装包
#install.packages("openxlsx")
# 加载包
library(openxlsx)
# 导出Excel（可自定义样式）
write.xlsx(df_filtered, 
           file = "output.xlsx",
           sheetName = "Data",  # 工作表名称
           colNames = TRUE,     # 保留列名
           rowNames = FALSE)    # 不保留行名

library(officer)
library(rvg)

# 1）新建一个 PPT 文件
ppt <- read_pptx()

# 2）添加一页空白页（布局可按自己模板调整）
ppt <- add_slide(ppt, layout = "Title and Content", master = "Office Theme")

# 3）把 ggplot 图以矢量图形式插入这一页（适合放大、不糊）
ppt <- ph_with(
  ppt,
  dml(ggobj = p),                         # 这里用的是你上面画好的火山图对象 p
  location = ph_location_fullsize()       # 全页铺满
)

# 4）保存 PPT 文件
print(ppt, target = "火山图_导出.pptx")