rm(list=ls())
library(vegan)
library(randomForest)
library(ggplot2)
library(rfPermute)
library(A3)
library(RColorBrewer)
setwd("D:/盐湖/写作/代谢/20种关键代谢物/随机森林")

# 读取数据
dom <- read.csv("水土.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("代谢水土.csv", row.names = 1, check.names = FALSE)

# 2. 保证行为样本名、列为变量；如不是请手动 t(dom) 或 t(meta)
if (!all(rownames(dom) %in% rownames(meta))) dom <- t(dom)
if (!all(rownames(meta) %in% rownames(dom))) meta <- t(meta)

samples <- intersect(rownames(dom), rownames(meta))
dom <- dom[samples, ]
meta <- meta[samples, ]

# 3. DOM丰度表标准化（如已做过presence/absence或归一化，可直接用；否则建议归一化）
dom_rel <- dom / rowSums(dom)
# Hellinger转换（适合高维组学表）
dom_hel <- vegan::decostand(dom_rel, method = "hellinger")

# 4. DOM分子PCoA1（Bray-Curtis距离）
dom_dist <- vegdist(dom_hel, method = "bray")
dom_pcoa <- cmdscale(dom_dist, k = 2, eig = TRUE)
PCoA1 <- dom_pcoa$points[, 1]

# 5. 代谢物log10+z-score标准化
meta_logz <- scale(log10(meta + 1))

# 6. 组合成建模表
data_rf <- data.frame(PCoA1 = PCoA1, meta_logz)

# 7. 训练/测试集分组
set.seed(123)
sample_indices <- sample(1:nrow(data_rf), nrow(data_rf) * 0.3)
test_data <- data_rf[sample_indices, ]
train_data <- data_rf[-sample_indices, ]

# 8. 随机森林模型
rf_model <- randomForest(PCoA1 ~ ., ntree = 500, data = train_data, importance = TRUE, nrep = 1000)
predictions <- predict(rf_model, newdata = test_data)
mse <- mean((predictions - test_data$PCoA1)^2)
r_squared <- 1 - mse / var(test_data$PCoA1)
cat("MSE: ", mse, "\n")
cat("R-squared: ", r_squared, "\n")

# 9. 变量重要性置换检验
set.seed(123)
rfp <- rfPermute(PCoA1 ~ ., data = data_rf, importance = TRUE, ntree = 500, nrep = 1000, num.cores = 4)
importance_scale <- data.frame(importance(rfp, scale = TRUE), check.names = FALSE)
importance_pval <- (rfp$pval)[ , , 2]
importance_scale <- importance_scale[order(importance_scale$'%IncMSE', decreasing = TRUE), ]

# 10. 绘制重要性图（带星号）
importance_scale$Metabolite <- rownames(importance_scale)
importance_scale$Metabolite <- factor(importance_scale$Metabolite, levels = importance_scale$Metabolite)
importance_scale$'%IncMSE.pval' <- importance_pval[importance_scale$Metabolite, '%IncMSE']
importance_scale$'%IncMSE.sig' <- ''
importance_scale$'%IncMSE.sig'[importance_scale$'%IncMSE.pval' < 0.05 & importance_scale$'%IncMSE.pval' >= 0.01] <- '*'
importance_scale$'%IncMSE.sig'[importance_scale$'%IncMSE.pval' < 0.01 & importance_scale$'%IncMSE.pval' >= 0.001] <- '**'
importance_scale$'%IncMSE.sig'[importance_scale$'%IncMSE.pval' < 0.001] <- '***'

minval <- min(importance_scale$`%IncMSE`)
maxval <- max(importance_scale$`%IncMSE`)
ymin <- ifelse(minval < 0, minval * 2, 0)  # 负值时留空间
ymax <- maxval + 1.9                       # 最大值留空间

p <- ggplot() +
  geom_col(data = importance_scale, aes(x = reorder(Metabolite, `%IncMSE`), y = `%IncMSE`, fill = `%IncMSE`),
           colour = 'black', width = 0.8) +
  coord_flip() +
  scale_y_continuous(expand = c(0, 0), limits = c(ymin, ymax)) +
  scale_fill_gradientn(colors = c(brewer.pal(5, "Blues")[2],
                                  brewer.pal(5, "YlGnBu")[1],
                                  brewer.pal(6, "OrRd")[4]),
                       values = scales::rescale(c(0, 15, 50)),
                       guide = FALSE,
                       aesthetics = "fill") +
  labs(title = NULL, x = NULL, y = 'Increase in MSE (%)', fill = NULL) +
  theme_test() +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = 'black')) +
  theme(axis.text.x = element_text(face = "bold", family = "serif", colour = 'black', size = 14),
        axis.text.y = element_text(face = "bold", family = "serif", colour = 'black', size = 14)) 

# 添加星号和数值
p <- p +
  annotate("text", 
           x = importance_scale$Metabolite, 
           y = importance_scale$`%IncMSE`, 
           label = sprintf("%.2f%% %s", importance_scale$`%IncMSE`, importance_scale$`%IncMSE.sig`),  
           hjust = -0.2, size = 5, fontface = "bold", family = "serif")
print(p)

# 保存PDF和PPT
ggsave(p, file = "水土_重要性柱状图.pdf", width = 10, height = 6)
if (!require("eoffice")) install.packages("eoffice"); library(eoffice)
topptx(p, file = "水土_重要性柱状图.pptx", width = 10, height = 6)

# 按变量重要性降序排序表格（方便导出）
importance_scale <- importance_scale[order(importance_scale$'%IncMSE', decreasing = TRUE), ]

# 12. A3整体模型P值
set.seed(123)
factor_forest.pval <- a3(PCoA1 ~ ., data = data_rf, model.fn = randomForest, 
                         p.acc = 0.001, model.args = list(importance = TRUE, ntree = 500))
model.out <- as.data.frame(factor_forest.pval$table)
model_pval <- as.numeric(gsub("<", "", model.out[1, "p value"]))
# 导出模型性能
result_summary <- data.frame(
  Metric = c("Train_R2", "Test_R2", "P_value"),
  Value = c(round(mean(rf_model$rsq), 4), round(r_squared, 4), model_pval)
)
write.csv(result_summary, "水土_整体R2与P值.csv", row.names = FALSE)