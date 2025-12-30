setwd("D:/盐湖/写作/DDR")

library(vegan)
library(ggplot2)
library(dplyr)
library(purrr)   # 为了bind_rows更顺手
library(broom)   # 为了提取R2等回归统计量，可选

### =============== 1. 读取并处理【细菌】 =====================

bc_bac  <- read.csv("bray-crutis细菌.csv", row.names = 1, check.names = FALSE)
sal_bac <- read.csv("salinity细菌.csv", row.names = 1, check.names = FALSE)
# 确保行列顺序一致
bc_bac  <- bc_bac[rownames(sal_bac), rownames(sal_bac)]

# 计算盐度差异矩阵
sal_dist_bac <- dist(sal_bac$salinity, method = "euclidean")

# 展开成向量
bc_vec_bac  <- as.vector(as.dist(bc_bac))
sal_vec_bac <- as.vector(sal_dist_bac)

df_bac <- data.frame(
  BrayCurtis    = bc_vec_bac,
  SalinityDiff  = sal_vec_bac,
  Group         = "Bacteria"
)

### =============== 2. 读取并处理【DOM】 =====================

bc_dom  <- read.csv("bray-crutisDOM.csv", row.names = 1, check.names = FALSE)
sal_dom <- read.csv("salinityDOM.csv", row.names = 1, check.names = FALSE)

# 同样对齐顺序（重要！）
bc_dom  <- bc_dom[rownames(sal_dom), rownames(sal_dom)]

# 盐度差异矩阵
sal_dist_dom <- dist(sal_dom$salinity, method = "euclidean")

# 展开
bc_vec_dom  <- as.vector(as.dist(bc_dom))
sal_vec_dom <- as.vector(sal_dist_dom)

df_dom <- data.frame(
  BrayCurtis    = bc_vec_dom,
  SalinityDiff  = sal_vec_dom,
  Group         = "DOM"
)

### =============== 3. 合并到同一个长数据框 =====================

df_all <- bind_rows(df_bac, df_dom)

# 去掉可能的 NA
df_all <- df_all %>% filter(!is.na(BrayCurtis), !is.na(SalinityDiff))

### 4. 分别拟合线性模型并输出摘要 ----

lm_bac <- lm(BrayCurtis ~ SalinityDiff, data = df_bac)
lm_dom <- lm(BrayCurtis ~ SalinityDiff, data = df_dom)

cat("Linear model - Bacteria:\n")
print(summary(lm_bac))

cat("\nLinear model - DOM:\n")
print(summary(lm_dom))

### Mantel 测试分别做
mantel_bac <- mantel(as.dist(bc_bac), sal_dist_bac, method = "pearson", permutations = 999)
mantel_dom <- mantel(as.dist(bc_dom), sal_dist_dom, method = "pearson", permutations = 999)

cat("\nMantel test - Bacteria:\n")
print(mantel_bac)

cat("\nMantel test - DOM:\n")
print(mantel_dom)

### =============== 5. 画图 =====================

### =============== 5. 画图 =====================

# 自定义颜色/线型/形状
my_colors  <- c("Bacteria" = "#B4E1F1",  # 浅蓝
                "DOM"      = "#F2A2AF")  # 粉红
my_lines   <- c("Bacteria" = "solid",
                "DOM"      = "solid")
my_shapes  <- c("Bacteria" = 16,  # 圆形
                "DOM"      = 17)  # 三角形

# 绘图
p <- ggplot(df_all, aes(x = SalinityDiff, y = BrayCurtis,
                        color = Group, shape = Group)) +
  geom_point(alpha = 0.9, size = 3) +
  geom_smooth(method = "lm",
              se = TRUE,
              aes(linetype = Group),
              linewidth = 1.2,
              alpha = 0.25) +
  scale_color_manual(values = my_colors) +
  scale_shape_manual(values = my_shapes) +
  scale_linetype_manual(values = my_lines) +
  labs(
    x = "Salinity difference",
    y = "Bray-Curtis dissimilarity",
    color = "",
    shape = "",
    linetype = ""
  ) +
  theme_bw(base_size = 14) +
  theme(
    text = element_text(family = "serif", face = "bold"),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 16),
    axis.text = element_text(size = 14, family = "serif"),
    legend.position = "top",
    legend.box = "horizontal",
    legend.text = element_text(size = 13, family = "serif"),
    panel.grid.major = element_line(color = "gray85"),
    panel.grid.minor = element_blank(),
    plot.margin = margin(5, 5, 5, 5, "pt")
  )

print(p)

ggsave("DDR_salt_Bac_DOM.png", plot = p, width = 6, height = 5, dpi = 300)


### =============== 6. 导出线性回归结果 =====================

# 定义函数提取线性模型统计结果
get_stats <- function(fit, group_name){
  s <- summary(fit)
  data.frame(
    Group = group_name,
    Slope = round(s$coefficients["SalinityDiff", "Estimate"], 4),
    Intercept = round(s$coefficients["(Intercept)", "Estimate"], 4),
    R2 = round(s$r.squared, 4),
    Adj_R2 = round(s$adj.r.squared, 4),
    P_value = signif(s$coefficients["SalinityDiff", "Pr(>|t|)"], 3)
  )
}

# 拟合模型并导出结果
lm_bac <- lm(BrayCurtis ~ SalinityDiff, data = df_bac)
lm_dom <- lm(BrayCurtis ~ SalinityDiff, data = df_dom)

results <- rbind(
  get_stats(lm_bac, "Bacteria"),
  get_stats(lm_dom, "DOM")
)

# 打印结果
print(results)

# 导出 CSV 文件
write.csv(results, "DDR_salt_Bac_DOM_results.csv", row.names = FALSE)