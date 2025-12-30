# ===== 加载必要包 =====
library(vegan)
library(corrplot)

setwd("D:/盐湖/写作/RDA")

# ===== Step 1: 读取并标准化数据 =====
otu <- read.csv("OTU总.csv", row.names = 1, check.names = FALSE)
env <- read.csv("env总.csv", row.names = 1, check.names = FALSE)
dom <- read.csv("DOM总.csv", row.names = 1, check.names = FALSE)

otu <- t(otu)
env <- as.data.frame(scale(t(env)))
dom <- as.data.frame(scale(t(dom)))

# ===== Step 2: Hellinger 转换 OTU 表 =====
otu_hel <- decostand(otu, method = "hellinger")

# ===== Step 3: 合并解释变量 + 检查共线性（|r| > 0.9） =====
X_all <- cbind(env, dom)
cor_matrix <- cor(X_all)
corrplot(cor_matrix, method = "color", tl.cex = 0.7)

# 找出强共线变量对
high_corr <- which(abs(cor_matrix) > 0.9 & abs(cor_matrix) < 1, arr.ind = TRUE)
redundant_vars <- unique(rownames(cor_matrix)[high_corr[, 1]])

# 删除冗余变量（保留非共线变量）
X_all_reduced <- X_all[, !(colnames(X_all) %in% redundant_vars)]

# ===== Step 3b: 剔除 VIF > 10 的变量 =====
# 构建临时 RDA 模型用于计算 VIF
dummy_response <- matrix(rnorm(nrow(X_all_reduced) * 2), ncol = 2)
rda_temp <- rda(dummy_response ~ ., data = X_all_reduced)

# 计算 VIF
vif_vals <- vif.cca(rda_temp)
cat("===== 各变量的 VIF 值 =====\n")
print(round(vif_vals, 2))

# 找出 VIF > 10 的变量
vif_high <- names(vif_vals[vif_vals > 10])
vif_high <- na.omit(vif_high)  # 清除 NA（防止列数过多时某些无法估计）

cat("===== 以下变量因 VIF > 10 被剔除 =====\n")
print(vif_high)

# 从 X_all_reduced 中删除高 VIF 变量
X_all_final <- X_all_reduced[, !(colnames(X_all_reduced) %in% vif_high)]

# ===== Step 4: 从原始 env/dom 中提取最终保留变量 =====
X_env_reduced <- env[, colnames(env) %in% colnames(X_all_final)]
X_dom_reduced <- dom[, colnames(dom) %in% colnames(X_all_final)]

cat("✅ 共线性 + VIF 筛选完成\n")
cat("最终保留环境变量个数：", ncol(X_env_reduced), "\n")
cat("最终保留 DOM 参数个数：", ncol(X_dom_reduced), "\n")

# ===== Step 5: 构建 VPA 分析 =====
vpa_result <- varpart(otu_hel, X_env_reduced, X_dom_reduced)

# 可视化 VPA 图
plot(vpa_result,
     bg = c("#B4E1F1", "#F2A2AF"),
     Xnames = c("Environment", "DOM"),
     id.size = 1.2)

# 输出结果（解释比例）
print(vpa_result)

# ===== 显著性检验函数，提取 F 值和 P 值 =====
extract_anova_result <- function(model, name) {
  result <- anova.cca(model)
  Fval <- result$F[1]
  pval <- result$`Pr(>F)`[1]
  return(data.frame(Test = name, F_value = round(Fval, 3), P_value = round(pval, 4)))
}

# ===== 分别构建模型并提取结果 =====
res1 <- extract_anova_result(rda(otu_hel, X_env_reduced), "环境因子整体")
res2 <- extract_anova_result(rda(otu_hel, X_dom_reduced), "DOM指标整体")
res3 <- extract_anova_result(rda(otu_hel, cbind(X_env_reduced, X_dom_reduced)), "环境+DOM联合模型")
res4 <- extract_anova_result(rda(otu_hel, X_env_reduced, X_dom_reduced), "控制DOM后环境独立贡献")
res5 <- extract_anova_result(rda(otu_hel, X_dom_reduced, X_env_reduced), "控制环境后DOM独立贡献")

# ===== 合并结果并保存 =====
anova_results <- rbind(res1, res2, res3, res4, res5)

# 保存为 CSV 文件
write.csv(anova_results, "VPA_显著性检验结果.csv", row.names = FALSE)

# 同时打印输出
print(anova_results)

# === 新增：导出图为 PPT ===
library(eoffice)
topptx(filename = "VPA图输出.pptx", width = 6, height = 6)