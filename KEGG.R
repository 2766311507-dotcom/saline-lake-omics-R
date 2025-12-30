# 清理环境
rm(list = ls())

#================= 0. 基础设置 =================
setwd("D:/盐湖/写作/代谢/KEGG")

# 加载必要包
library(readr)
library(dplyr)
library(forcats)
library(ggplot2)
library(cowplot)   # 用于 align_plots / plot_grid

#----------------- 自定义超几何检验函数 -----------------
hyper_pvalue <- function(N, M, n, m) {
  prob <- 0
  for (i in 0:(m - 1)) {
    prob <- prob + (choose(M, i) * choose(N - M, n - i)) / choose(N, n)
  }
  return(1 - prob)
}

#================= 1. 封装一个统一的 KEGG 处理 + 作图函数 =================

# 1) 读入原始 CSV，计算 p 值 + 取前 20 个 + 画气泡图
make_kegg_plot <- function(file, main_title) {
  # 读取原始数据（N, M, n, m 已经在表中）
  df <- read.csv(file, stringsAsFactors = FALSE)
  
  # 计算超几何检验 p 值
  df$p_value <- mapply(hyper_pvalue, df$N, df$M, df$n, df$m)
  
  # 取前 20 个 pathway
  df_top <- df %>%
    arrange(p_value) %>%
    slice(1:20) %>%
    mutate(
      Kegg_pathway = fct_reorder(Kegg_pathway, p_value),
      Rich.factor = m / M
    )
  
  # 画图（和你之前风格相同，只是封装成函数）
  p <- ggplot(df_top, aes(x = Rich.factor, 
                          y = Kegg_pathway, 
                          size = m, 
                          color = p_value)) +
    geom_point(alpha = 0.8) +
    scale_size_continuous(name = "Count", range = c(3, 10)) +
    scale_color_gradient(low = "#E65164", high = "#4575B4", name = "p-value") +
    labs(
      x = "Rich Factor", 
      y = "KEGG Pathway", 
      title = main_title
    ) +
    theme_bw(base_size = 14) +
    theme(
      text = element_text(family = "serif", color = "black", face = "bold"),
      axis.text.y  = element_text(size = 15, family = "serif", face = "bold", color = "black"),
      axis.text.x  = element_text(size = 15, family = "serif", face = "bold", color = "black"),
      axis.title   = element_text(size = 15, family = "serif", face = "bold", color = "black"),
      plot.title   = element_text(size = 16, family = "serif", face = "bold", color = "black", hjust = 0.5),
      legend.title = element_text(size = 15, family = "serif", face = "bold", color = "black"),
      legend.text  = element_text(size = 14, family = "serif", face = "bold", color = "black")
    )
  
  return(p)
}

#================= 2. 分别生成三个单图 =================

p1 <- make_kegg_plot("LSW_HSW.csv", "LSW vs HSW")
p2 <- make_kegg_plot("LSI_HSI.csv", "LSI vs HSI")
p3 <- make_kegg_plot("LSS_HSS.csv", "LSS vs HSS")

# 你也可以把标题改成更正式一点，比如：
# "KEGG enrichment of differential metabolites (LSW vs HSW)" 等

#================= 3. 用 cowplot 对齐 panel 大小 =================

# align = "hv" 表示水平 + 垂直都对齐，axis = "l" 用左轴对齐
aligned_list <- align_plots(p1, p2, p3, align = "hv", axis = "l")

# 组合成一个三联图（竖着排，也可以 ncol = 3 横着排）
combined <- plot_grid(
  aligned_list[[1]],
  aligned_list[[2]],
  aligned_list[[3]],
  ncol = 1,          # 一列三行
  labels = c("a", "b", "c"),          # 小图标记
  label_fontfamily = "serif",
  label_fontface   = "bold",
  label_size       = 16,
  rel_heights      = c(1, 1, 1)      # 三个子图高度比例一样
)

#================= 4. 导出：此时三张图的主图 panel 大小完全一致 =================

ggsave("KEGG_3panel_combined.tiff",
       plot = combined,
       width = 10,
       height = 18,   # 三张叠起来，高度适当调大一点
       dpi = 600)

ggsave("KEGG_3panel_combined.pdf",
       plot = combined,
       width = 10.5,
       height = 18)

# 提取图例
legend_btm <- cowplot::get_legend(
  p1 + theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal"
  )
)

# 拼图 + 图例
final <- plot_grid(
  plot_grid(aligned_list[[1]], aligned_list[[2]], aligned_list[[3]], 
            ncol = 1, rel_heights = c(1, 1, 1)),
  legend_btm,
  ncol = 1,
  rel_heights = c(1, 0.12)   # 图例高度可微调
)

ggsave("KEGG_all_with_legend.tiff", final, width=10, height=19, dpi=600)