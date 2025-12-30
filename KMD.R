## ============ 0. 环境 ============
setwd("D:/盐湖/写作/质谱/KMD")
library(dplyr)
library(tidyr)
library(psych)
library(ggplot2)

## ============ 1. 读取数据 ============
lsw <- read.csv("LSW.csv", header = TRUE)
lsi <- read.csv("LSI.csv", header = TRUE)
lss <- read.csv("LSS.csv", header = TRUE)
hsw <- read.csv("HSW.csv", header = TRUE)
hsi <- read.csv("HSI.csv", header = TRUE)
hss <- read.csv("HSS.csv", header = TRUE)
sal <- read.csv("盐度.csv", header = TRUE)   # 列名应包括 sample, salinity

# 添加样本标签
lsw$Sample <- "LSW"; lsi$Sample <- "LSI"; lss$Sample <- "LSS"
hsw$Sample <- "HSW"; hsi$Sample <- "HSI"; hss$Sample <- "HSS"

# 合并所有数据
raw_all <- bind_rows(lsw, lsi, lss, hsw, hsi, hss)

## ============ 2. 计算 KMD-CH2 与 KMD-CO2 ============
# 若已有 KMD_CH2/KM_CH2 等列，可跳过此步
kendrick_transform <- function(mz, exact_base, nominal_base = round(exact_base)) {
  KM  <- mz * (nominal_base / exact_base)
  KMD <- KM - floor(KM)
  data.frame(KM = KM, KMD = KMD)
}
exact_CH2 <- 14.01565
exact_CO2 <- 43.98983
kt_ch2 <- kendrick_transform(raw_all$m.z, exact_base = exact_CH2, nominal_base = 14)
kt_co2 <- kendrick_transform(raw_all$m.z, exact_base = exact_CO2, nominal_base = 44)
raw_all$KM_CH2  <- kt_ch2$KM;  raw_all$KMD_CH2 <- kt_ch2$KMD
raw_all$KM_CO2  <- kt_co2$KM;  raw_all$KMD_CO2 <- kt_co2$KMD

## ============ 3. 聚合为样本 × Formula 矩阵 ============
kmd_by_formula <- raw_all %>%
  group_by(Sample, Formula) %>%
  summarise(
    KMD_CH2 = mean(KMD_CH2, na.rm = TRUE),
    KMD_CO2 = mean(KMD_CO2, na.rm = TRUE),
    .groups = "drop"
  )

## ============ 4. 生成矩阵并计算相关 ============
# CH2
mat_ch2 <- kmd_by_formula %>%
  select(Sample, Formula, KMD_CH2) %>%
  pivot_wider(names_from = Formula, values_from = KMD_CH2, values_fill = 0) %>%
  as.data.frame()
rownames(mat_ch2) <- mat_ch2$Sample; mat_ch2 <- mat_ch2[, -1]

# CO2
mat_co2 <- kmd_by_formula %>%
  select(Sample, Formula, KMD_CO2) %>%
  pivot_wider(names_from = Formula, values_from = KMD_CO2, values_fill = 0) %>%
  as.data.frame()
rownames(mat_co2) <- mat_co2$Sample; mat_co2 <- mat_co2[, -1]

# 去除标准差为0的列
mat_ch2 <- mat_ch2[, apply(mat_ch2, 2, sd) != 0, drop = FALSE]
mat_co2 <- mat_co2[, apply(mat_co2, 2, sd) != 0, drop = FALSE]

# 匹配盐度向量
sal_vec <- sal$salinity[match(rownames(mat_ch2), sal$sample)]

# Spearman 相关
cor_ch2 <- corr.test(mat_ch2, sal_vec, method = "spearman", ci = FALSE)
cor_co2 <- corr.test(mat_co2, sal_vec, method = "spearman", ci = FALSE)

corr_tbl_ch2 <- data.frame(
  Formula = rownames(cor_ch2$r),
  Spearman_R = as.vector(cor_ch2$r),
  p_value = as.vector(cor_ch2$p)
)
corr_tbl_co2 <- data.frame(
  Formula = rownames(cor_co2$r),
  Spearman_R = as.vector(cor_co2$r),
  p_value = as.vector(cor_co2$p)
)

# 仅保留显著分子 (p < 0.05)
corr_tbl_ch2 <- corr_tbl_ch2 %>% filter(p_value < 0.05)
corr_tbl_co2 <- corr_tbl_co2 %>% filter(p_value < 0.05)

# 添加相关方向标签
corr_tbl_ch2$Sign <- ifelse(corr_tbl_ch2$Spearman_R > 0, "Positive", "Negative")
corr_tbl_co2$Sign <- ifelse(corr_tbl_co2$Spearman_R > 0, "Positive", "Negative")

## ============ 5. 关联回原始坐标 ============
plot_df <- raw_all %>%
  select(Sample, Formula, KM_CH2, KMD_CH2, KM_CO2, KMD_CO2) %>%
  distinct()

plot_df_ch2 <- plot_df %>% left_join(corr_tbl_ch2, by = "Formula")
plot_df_co2 <- plot_df %>% left_join(corr_tbl_co2, by = "Formula")

# 分组标识
plot_df_ch2$Group <- ifelse(grepl("^L", plot_df_ch2$Sample), "LS", "HS")
plot_df_co2$Group <- ifelse(grepl("^L", plot_df_co2$Sample), "LS", "HS")

## ============ 6. 作图统一样式 ============
cols_sign <- c(Positive = "#FE92B9", Negative = "#69C460")
base_theme <- theme_bw(base_size = 13, base_family = "serif") +
  theme(
    panel.grid = element_blank(),
    text = element_text(family = "serif", face = "bold"),
    axis.title.x = element_text(family = "serif", face = "bold", size = 18),
    axis.title.y = element_text(family = "serif", face = "bold", size = 18),
    axis.text.x  = element_text(family = "serif", face = "bold", color = "black", size = 16),
    axis.text.y  = element_text(family = "serif", face = "bold", color = "black", size = 16),
    legend.title = element_text(family = "serif", face = "bold", size = 18),
    legend.text  = element_text(family = "serif", face = "bold", size = 16),
    strip.text = element_text(family = "serif", face = "bold", size = 13),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )
## ============ 7. 绘图：CH2 ============
p_CH2_LS <- ggplot(filter(plot_df_ch2, Group == "LS" & !is.na(Sign)),
                   aes(x = KM_CH2, y = KMD_CH2, color = Sign)) +
  geom_point(alpha = 0.9, size = 2, shape = 16) +
  scale_color_manual(values = cols_sign) +
  labs(x = "Nominal Kendrick Mass", y = "Kendrick Mass Defect [CH\u2082]", color = "Association") +
  base_theme

p_CH2_HS <- ggplot(filter(plot_df_ch2, Group == "HS" & !is.na(Sign)),
                   aes(x = KM_CH2, y = KMD_CH2, color = Sign)) +
  geom_point(alpha = 0.9, size = 2, shape = 16) +
  scale_color_manual(values = cols_sign) +
  labs(x = "Nominal Kendrick Mass", y = "Kendrick Mass Defect [CH\u2082]", color = "Association") +
  base_theme

## ============ 8. 绘图：CO2 ============
p_CO2_LS <- ggplot(filter(plot_df_co2, Group == "LS" & !is.na(Sign)),
                   aes(x = KM_CO2, y = KMD_CO2, color = Sign)) +
  geom_point(alpha = 0.9, size = 2, shape = 16) +
  scale_color_manual(values = cols_sign) +
  labs(x = "Nominal Kendrick Mass", y = "Kendrick Mass Defect [CO\u2082]", color = "Association") +
  base_theme

p_CO2_HS <- ggplot(filter(plot_df_co2, Group == "HS" & !is.na(Sign)),
                   aes(x = KM_CO2, y = KMD_CO2, color = Sign)) +
  geom_point(alpha = 0.9, size = 2, shape = 16) +
  scale_color_manual(values = cols_sign) +
  labs(x = "Nominal Kendrick Mass", y = "Kendrick Mass Defect [CO\u2082]", color = "Association") +
  base_theme

## ============ 9. 保存与输出 ============
ggsave("KMD_CH2_LS_sig.tiff", p_CH2_LS, width = 7, height = 5, dpi = 300)
ggsave("KMD_CH2_HS_sig.tiff", p_CH2_HS, width = 7, height = 5, dpi = 300)
ggsave("KMD_CO2_LS_sig.tiff", p_CO2_LS, width = 7, height = 5, dpi = 300)
ggsave("KMD_CO2_HS_sig.tiff", p_CO2_HS, width = 7, height = 5, dpi = 300)

ggsave("KMD_CH2_LS_sig.pdf", p_CH2_LS, width = 7, height = 5, dpi = 300)
ggsave("KMD_CH2_HS_sig.pdf", p_CH2_HS, width = 7, height = 5, dpi = 300)
ggsave("KMD_CO2_LS_sig.pdf", p_CO2_LS, width = 7, height = 5, dpi = 300)
ggsave("KMD_CO2_HS_sig.pdf", p_CO2_HS, width = 7, height = 5, dpi = 300)

# 查看图像
print(p_CH2_LS); print(p_CH2_HS)
print(p_CO2_LS); print(p_CO2_HS)