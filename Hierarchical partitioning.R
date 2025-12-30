# =============================================================
# 0. 加载 R 包
# =============================================================
library(vegan)
library(ggplot2)
library(ggrepel)
library(rdacca.hp)
library(corrplot)
library(dplyr)

# =============================================================
# 1. 读取数据
# =============================================================
otu  <- read.csv("OTU总.csv", row.names = 1, check.names = FALSE)
env  <- read.csv("env总.csv", row.names = 1, check.names = FALSE)
dom  <- read.csv("DOM总.csv", row.names = 1, check.names = FALSE)

# 统一转置为样本在行
otu <- t(otu)
env <- as.data.frame(scale(t(env)))
dom <- as.data.frame(scale(t(dom)))

# Hellinger 转换 OTU
otu_hel <- decostand(otu, method = "hellinger")

# =============================================================
# 2. 合并环境 + DOM，并先剔除强共线变量(|r| > 0.9)
# =============================================================
exp_raw <- cbind(env, dom)

cat("▶ 正在执行相关性矩阵计算...\n")
cor_mat <- cor(exp_raw)
corrplot(cor_mat, method = "color", tl.cex = 0.7)

high_corr <- which(abs(cor_mat) > 0.9 & abs(cor_mat) < 1, arr.ind = TRUE)
remove_vars_r <- unique(rownames(cor_mat)[high_corr[,1]])

exp_step1 <- exp_raw[, !(colnames(exp_raw) %in% remove_vars_r)]

cat("⭕ Step1 剔除共线变量：\n")
print(remove_vars_r)
cat("剩余变量：", ncol(exp_step1), "\n")


# =============================================================
# 3. 使用 VIF > 10 再筛一次
# =============================================================
cat("▶ 正在计算 VIF...\n")

dummy_y <- matrix(rnorm(nrow(exp_step1) * 2), ncol = 2)
tmp_rda <- rda(dummy_y ~ ., data = exp_step1)
vif_val <- vif.cca(tmp_rda)

remove_vars_vif <- names(vif_val[vif_val > 10])
remove_vars_vif <- remove_vars_vif[!is.na(remove_vars_vif)]

exp_final <- exp_step1[, !(colnames(exp_step1) %in% remove_vars_vif)]

cat("⭕ Step2 剔除 VIF>10 的变量：\n")
print(remove_vars_vif)
cat("最终变量：", ncol(exp_final), "\n")

write.csv(remove_vars_r,   "Step1_removed_by_corr.csv")
write.csv(remove_vars_vif, "Step2_removed_by_vif.csv")
write.csv(colnames(exp_final), "Final_variables_kept.csv")

# =============================================================
# 4. 运行 RDA
# =============================================================
cat("▶ 正在运行 RDA...\n")
rda_model <- rda(otu_hel ~ ., data = exp_final)
summary(rda_model)

# 提取样本点
rda_sites <- as.data.frame(scores(rda_model, display = "sites", choices = 1:2, scaling = 2))
rda_axes <- summary(rda_model)$cont$importance[2,1:2]

RDA1 <- round(rda_axes[1] * 100, 2)
RDA2 <- round(rda_axes[2] * 100, 2)

write.csv(rda_sites, "RDA_sample_scores.csv")

# =============================================================
# 5. 变量显著性检验（envfit）
# =============================================================
cat("▶ 正在运行 envfit 显著性检验...\n")

fit <- envfit(rda_model, exp_final, permutations = 999)
vec <- scores(fit, display = "vectors")
pvals <- fit$vectors$pvals

KK <- data.frame(
  variable = rownames(vec),
  RDA1     = vec[,1],
  RDA2     = vec[,2],
  p_value  = pvals
)

write.csv(KK, "Envfit_significance_results.csv", row.names = FALSE)

# =============================================================
# 6. 层次分割 rdacca.hp（不建议开 999 permutations）
# =============================================================

cat("▶ 正在运行 rdacca.hp 层次分割...\n")
rda_hp <- rdacca.hp(
  dv     = otu_hel,     # 响应变量（微生物群落）
  iv     = exp_final,   # 解释变量（环境 + DOM，已经筛完共线了）
  method = "RDA",
  type   = "adjR2",
  scale  = FALSE
)


write.csv(rda_hp$Hier.part, "RDA_Hierarchical_Partitioning.csv")

# 如需显著性检验：
RUN_PERMU <- FALSE
if(RUN_PERMU){
  cat("⚠️ permu.hp 会非常耗时，开始运行...\n")
  permu_result <- permu.hp(
    dv = otu_hel,
    iv = exp_final,
    method = "RDA",
    type = "adjR2",
    permutations = 99
  )
  write.csv(permu_result, "HP_permutation_significance_99.csv")
}

# =============================================================
# 输出提示
# =============================================================
cat("\n=================================\n")
cat("🎉 RDA + 层次分割 + envfit 全部完成！\n")
cat("输出文件包括：\n")
cat("✔ Step1_removed_by_corr.csv\n")
cat("✔ Step2_removed_by_vif.csv\n")
cat("✔ Final_variables_kept.csv\n")
cat("✔ RDA_sample_scores.csv\n")
cat("✔ Envfit_significance_results.csv\n")
cat("✔ RDA_Hierarchical_Partitioning.csv\n")
cat("=================================\n")


library(ggplot2)
library(dplyr)

## 1. 整理数据 ----

# rdacca.hp 输出的每个变量解释度（I.perc%）
rda_hp_data <- data.frame(
  variable   = rownames(rda_hp$Hier.part),
  percentage = rda_hp$Hier.part[, "I.perc(%)"]
)

# envfit 或你循环 envfit 得到的 KK（注意列名是 variable 和 p_value）
kk_data <- data.frame(
  variable = KK$variable,
  p_value  = KK$p_value
)

# 合并两个数据框（只保留两边都有的变量）
data_plot <- merge(rda_hp_data, kk_data, by = "variable")

# 显著性信息
data_plot$significance <- ifelse(data_plot$p_value < 0.05,
                                 "Significant", "Not Significant")

# 保持变量顺序（按当前顺序排）
data_plot$variable <- factor(data_plot$variable, levels = data_plot$variable)

# 计算一个 y 轴上限，给文字留点空间
max_pct <- max(data_plot$percentage, na.rm = TRUE)
y_max  <- max_pct * 1.15   # 上限比最大值高 15%
y_min  <- -0.05 * max_pct  # 稍微往下留一点空隙

## 2. 绘制玫瑰图 ----

rose_plot <- ggplot(data_plot,
                    aes(x = variable, y = percentage, fill = significance)) +
  # 柱子
  geom_bar(stat = "identity", width = 0.9, color = NA) +
  
  # 顶端的贡献度数字（百分比形式）
  geom_text(
    aes(label = paste0(round(percentage, 1), "%")),
    position = position_stack(vjust = 1.05),   # 稍微顶出一点
    size = 4.5,
    fontface = "bold",
    family = "serif",
    color = "black"
  ) +
  
  # 极坐标 + 不裁剪超出的文字
  coord_polar(start = 0, clip = "off") +
  ylim(y_min, y_max) +
  
  # 颜色（显著 / 不显著）
  scale_fill_manual(values = c("Significant" = "#F39B7FFF",
                               "Not Significant" = "#8491B4FF")) +
  
  # 主题美化
  theme_minimal(base_family = "serif") +
  theme(
    # 全局字体：serif + 加粗 + 黑色
    text = element_text(family = "serif", face = "bold", color = "black"),
    
    # 外圈参数名（SAL、TP 等）
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    
    # 环形刻度数字（0,5,10,15…），如果不想要可以改成 element_blank()
    axis.text.y = element_text(size = 10, color = "black"),
    
    axis.ticks   = element_blank(),
    
    # 雷达一圈一圈的线：实线 + 稍微浅一点的灰
    panel.grid.major = element_line(color = "gray70", linetype = "solid"),
    panel.grid.minor = element_blank(),
    
    panel.background = element_rect(fill = "white", color = NA),
    
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5,
                              color = "black"),
    
    legend.title = element_blank(),
    legend.text  = element_text(size = 12, color = "black"),
    
    # 加大四周边距，避免标签贴边被裁掉
    plot.margin = margin(t = 50, r = 50, b = 50, l = 50)
  ) +
  
  labs(
    title = "Relative contribution of explanatory variables",
    x = "",
    y = "% Explained variation",
    fill = "Significance"
  )

# 显示图
print(rose_plot)

## 3. 如需导出为图片或 PPT（可选） ----
# 导出为高分辨率 PNG
# ggsave("RDA_rose_plot.png", rose_plot, width = 8, height = 8, dpi = 300, bg = "white")

# 如果你装了 eoffice，可以导出为 PPT：
# library(eoffice)
# topptx(rose_plot, filename = "RDA_rose_plot.pptx", width = 8, height = 8)
