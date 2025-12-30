# ==== 1. 加载R包 ====
library(tidyverse)
library(Hmisc)
library(igraph)

setwd("D:/盐湖/写作/DOM-微生物共线网络/高盐试") # 替换为你自己的路径

# ==== 2. 读取数据 ====
otu <- read.csv("otu高盐.csv", header = TRUE, row.names = 1, check.names = FALSE)
dom <- read.csv("DOM_Matrix高盐最终.csv", header = TRUE, row.names = 1, check.names = FALSE)

# ==== 3. 转置并对齐样本 ====
otu_t <- t(otu)
dom_t <- t(dom)

common_samples <- intersect(rownames(otu_t), rownames(dom_t))
otu_sub <- otu_t[common_samples, ]
dom_sub <- dom_t[common_samples, ]

# ==== 4. OTU 转相对丰度 ====
otu_rel <- sweep(otu_sub, 1, rowSums(otu_sub), FUN = "/")

# ==== 5. 特征筛选 ====
otu_filt <- otu_rel[, colSums(otu_rel > 0.001) >= 6 & colMeans(otu_rel) > 0.001]
dom_filt <- dom_sub[, colSums(dom_sub > 0) >= 6 & colMeans(dom_sub) > 1e6]

# ==== 6. log1p 标准化 ====
otu_log <- log1p(otu_filt)
dom_log <- log1p(dom_filt)

# ==== 7. Spearman 相关性分析 ====
combined <- cbind(otu_log, dom_log)
cor_res <- rcorr(as.matrix(combined), type = "spearman")

otu_names <- colnames(otu_log)
dom_names <- colnames(dom_log)

r_matrix <- cor_res$r[otu_names, dom_names]
p_matrix <- cor_res$P[otu_names, dom_names]

# ==== 8. FDR 校正 + 筛选 ====
p_adj <- p.adjust(as.vector(p_matrix), method = "BH")
p_adj_matrix <- matrix(p_adj, nrow = nrow(p_matrix), dimnames = dimnames(p_matrix))

sel_idx <- which(abs(r_matrix) > 0.9 & p_adj_matrix < 0.05, arr.ind = TRUE)

edge_df <- data.frame(
  from = rownames(r_matrix)[sel_idx[,1]],
  to = colnames(r_matrix)[sel_idx[,2]],
  correlation = round(r_matrix[sel_idx], 3),
  p_raw = signif(pmin(p_matrix[sel_idx], 1e-10), 3),
  p_adj = signif(pmin(p_adj_matrix[sel_idx], 1e-10), 3)
)

# 添加相关性正负分类
edge_df$cor_sign <- ifelse(edge_df$correlation > 0, "positive", "negative")

# ==== 9. 构建网络图对象 ====
g <- graph_from_data_frame(edge_df, directed = FALSE)

# ==== 10. 添加节点属性 ====
V(g)$type <- ifelse(V(g)$name %in% colnames(otu_log), "OTU", "DOM")

# ==== 11. 添加 DOM 分类信息 ====
dom_class <- read.csv("DOM_Merged_Classified_WithElement.csv", header = TRUE, check.names = FALSE)
dom_info <- dom_class[, c("Formula", "Class", "ElementClass")]
colnames(dom_info) <- c("id", "Class", "ElementClass")

node_df <- data.frame(id = V(g)$name, stringsAsFactors = FALSE)
node_df <- left_join(node_df, dom_info, by = "id")

V(g)$Class <- node_df$Class
V(g)$ElementClass <- node_df$ElementClass

# ==== 12. 添加边属性 ====
E(g)$weight <- abs(edge_df$correlation)
E(g)$correlation <- edge_df$correlation
E(g)$cor_sign <- edge_df$cor_sign

# ==== 13. Louvain 模块识别 ====
comm <- cluster_louvain(g)
V(g)$module <- membership(comm)

# ==== 14. 导出边/节点属性表 ====
write.csv(edge_df, "network_edges高盐.csv", row.names = FALSE)

node_attr_df <- data.frame(
  id = V(g)$name,
  type = V(g)$type,
  Class = V(g)$Class,
  ElementClass = V(g)$ElementClass,
  degree = degree(g),
  module = V(g)$module
)
write.csv(node_attr_df, "network_nodes高盐.csv", row.names = FALSE)

# ==== 15. 导出 graphml 文件 ====
write_graph(g, file = "高盐DOM_OTU_network.graphml", format = "graphml")

# ==== 输出 OTU–DOM 显著相关总表（带分类） ====

# 加载 DOM 分类表（如果之前没加载过）
dom_class <- read.csv("DOM_Merged_Classified_WithElement.csv", header = TRUE, check.names = FALSE)

# 只保留必要字段
dom_info <- dom_class[, c("Formula", "Class", "ElementClass")]
colnames(dom_info)[1] <- "to"

# 合并 edge_df 和 dom_info，添加相关性类型
otu_dom_corr_table <- edge_df %>%
  left_join(dom_info, by = "to") %>%
  mutate(
    cor_type = ifelse(correlation > 0, "positive", "negative")
  ) %>%
  select(
    OTU = from,
    DOM = to,
    correlation,
    cor_type,
    Class,
    ElementClass
  )

# 导出
write.csv(otu_dom_corr_table, "OTU_DOM_correlation_table.csv", row.names = FALSE)

cat("✅ OTU–DOM 显著相关性总表已导出（OTU_DOM_correlation_table.csv），可用于后续分析！\n")

# ==== 16. 拓扑结构指标计算 ====
# 节点和边数
nodes_num <- length(V(g))
edges_num <- length(E(g))

# 正负相关边数量
positive_cor_num <- sum(E(g)$correlation > 0)
negative_cor_num <- sum(E(g)$correlation < 0)

# 平均度、平均路径长度、网络密度等
average_degree <- mean(degree(g))
average_path_length <- mean_distance(g, directed = FALSE)
network_diameter <- diameter(g, directed = FALSE)
network_density <- edge_density(g)
clustering_coefficient <- transitivity(g)

# ==== 中心性指标 ====
degree_centrality <- degree(g)
betweenness_centrality <- betweenness(g, directed = FALSE)
closeness_centrality <- closeness(g)
eigen_centrality <- eigen_centrality(g)$vector

# 平均中心性
average_degree_centrality <- mean(degree_centrality)
average_betweenness_centrality <- mean(betweenness_centrality)
average_closeness_centrality <- mean(closeness_centrality)
average_eigen_centrality <- mean(eigen_centrality)

# ==== 节点中心性表导出 ====
node_centrality <- data.frame(
  id = names(V(g)),
  degree_centrality = degree_centrality,
  betweenness_centrality = betweenness_centrality,
  closeness_centrality = closeness_centrality,
  eigen_centrality = eigen_centrality
)
write.csv(node_centrality, "高盐node_centrality.csv", row.names = FALSE)

# ==== 网络全局参数表导出 ====
network_parameter <- data.frame(
  nodes_num = nodes_num,
  edges_num = edges_num,
  positive_cor_num = positive_cor_num,
  negative_cor_num = negative_cor_num,
  average_degree = average_degree,
  average_path_length = average_path_length,
  network_diameter = network_diameter,
  network_density = network_density,
  clustering_coefficient = clustering_coefficient,
  average_degree_centrality = average_degree_centrality,
  average_betweenness_centrality = average_betweenness_centrality,
  average_closeness_centrality = average_closeness_centrality,
  average_eigen_centrality = average_eigen_centrality
)
write.csv(network_parameter, "高盐network_parameter.csv", row.names = FALSE)

# ==== 17. 按模块节点数筛选 Top 5 模块并导出 ====

# 统计每个模块的节点数
module_sizes <- table(V(g)$module)
module_sizes <- sort(module_sizes, decreasing = TRUE)

# 选择节点数最多的前 5 个模块
top_modules <- names(module_sizes)[1:5]

# 新建文件夹用于存放筛选后的模块
dir.create("modules_graphml_top5", showWarnings = FALSE)

# 导出 Top 5 模块的子图为 graphml 文件
for (m in top_modules) {
  sub_g <- induced_subgraph(g, vids = V(g)[module == m])
  filename <- paste0("modules_graphml_top5/module_", m, ".graphml")
  write_graph(sub_g, file = filename, format = "graphml")
}

# ==== 18. 输出模块信息表 ====
library(dplyr)

module_summary <- data.frame(
  module = as.numeric(names(module_sizes)),
  size = as.vector(module_sizes),
  selected_top5 = names(module_sizes) %in% top_modules
) %>%
  arrange(desc(size))

write.csv(module_summary, "module_summary_table.csv", row.names = FALSE)

cat("✅ 已成功导出 Top 5 节点数最多的模块子网络至 modules_graphml_top5 文件夹\n")

write.csv(module_summary, "module_summary_table.csv", row.names = FALSE)

# ==== 19. 为 Top 5 模块计算拓扑参数 ====

top5_summary <- data.frame()

for (m in top_modules) {
  sub_g <- induced_subgraph(g, vids = V(g)[module == m])
  
  # 计算拓扑参数
  nodes_num <- gorder(sub_g)
  edges_num <- gsize(sub_g)
  avg_degree <- mean(degree(sub_g))
  avg_path_length <- mean_distance(sub_g, directed = FALSE)
  net_diameter <- diameter(sub_g, directed = FALSE)
  net_density <- edge_density(sub_g)
  clustering_coef <- transitivity(sub_g)
  
  # 整合结果
  top5_summary <- rbind(top5_summary, data.frame(
    module = as.numeric(m),
    nodes = nodes_num,
    edges = edges_num,
    avg_degree = round(avg_degree, 3),
    avg_path_length = round(avg_path_length, 3),
    diameter = net_diameter,
    density = round(net_density, 3),
    clustering = round(clustering_coef, 3)
  ))
}

# 导出
write.csv(top5_summary, "module_top5_parameters.csv", row.names = FALSE)
cat("✅ 已成功计算 Top 5 模块的网络拓扑参数，结果保存为 module_top5_parameters.csv\n")

# ==== 20. 为 Top 5 模块计算拓扑参数 + 节点中心性 + OTU/DOM 占比 ====

# 创建文件夹保存中心性文件
dir.create("module_node_centrality", showWarnings = FALSE)

top5_summary <- data.frame()

for (m in top_modules) {
  sub_g <- induced_subgraph(g, vids = V(g)[module == m])
  
  # 基本网络参数
  nodes_num <- gorder(sub_g)
  edges_num <- gsize(sub_g)
  avg_degree <- mean(degree(sub_g))
  avg_path_length <- mean_distance(sub_g, directed = FALSE)
  net_diameter <- diameter(sub_g, directed = FALSE)
  net_density <- edge_density(sub_g)
  clustering_coef <- transitivity(sub_g)
  
  # OTU/DOM 数量
  types <- table(V(sub_g)$type)
  otu_num <- ifelse("OTU" %in% names(types), types["OTU"], 0)
  dom_num <- ifelse("DOM" %in% names(types), types["DOM"], 0)
  otu_ratio <- round(otu_num / nodes_num, 3)
  dom_ratio <- round(dom_num / nodes_num, 3)
  
  # 中心性指标
  deg_cent <- degree(sub_g)
  btw_cent <- betweenness(sub_g)
  clo_cent <- closeness(sub_g)
  eig_cent <- eigen_centrality(sub_g)$vector
  
  centrality_df <- data.frame(
    node = names(V(sub_g)),
    type = V(sub_g)$type,
    degree_centrality = deg_cent,
    betweenness_centrality = btw_cent,
    closeness_centrality = clo_cent,
    eigen_centrality = eig_cent
  )
  
  # 导出该模块节点中心性表
  write.csv(centrality_df,
            file = paste0("module_node_centrality/module_", m, "_node_centrality.csv"),
            row.names = FALSE)
  
  # 汇总结果表
  top5_summary <- rbind(top5_summary, data.frame(
    module = as.numeric(m),
    nodes = nodes_num,
    edges = edges_num,
    OTU_nodes = otu_num,
    DOM_nodes = dom_num,
    OTU_ratio = otu_ratio,
    DOM_ratio = dom_ratio,
    avg_degree = round(avg_degree, 3),
    avg_path_length = round(avg_path_length, 3),
    diameter = net_diameter,
    density = round(net_density, 3),
    clustering = round(clustering_coef, 3)
  ))
}

# 导出综合拓扑指标表
write.csv(top5_summary, "module_top5_parameters.csv", row.names = FALSE)

cat("✅ 已为 Top 5 模块计算拓扑结构参数、OTU/DOM 占比和节点中心性，文件已保存。\n")


# ==== 21. 计算 Zi-Pi 指标并进行角色分类 ====

library(igraph)
source("D:/盐湖/R/zi pi计算/zi_pi.r")  # 修改为你的本地路径

# 获取邻接矩阵（只保留权重大于0的边，构建0-1邻接矩阵）
adj <- as_adjacency_matrix(g, attr = "weight", sparse = FALSE)
adj_binary <- adj
adj_binary[adj_binary > 0] <- 1
diag(adj_binary) <- 0

# 构建节点属性表（包含 degree 和 module）
nodes_list <- data.frame(
  row.names = V(g)$name,
  degree = degree(g),
  modularity = V(g)$module
)

# 按顺序匹配节点
nodes_list <- nodes_list[rownames(adj_binary), ]

# 计算 Zi 和 Pi
zi_pi <- zi.pi(nodes_list, adj_binary, degree = 'degree', modularity_class = 'modularity')
zi_pi <- na.omit(zi_pi)

# 节点角色划分
zi_pi$type <- NA
zi_pi[zi_pi$within_module_connectivities < 2.5 & zi_pi$among_module_connectivities < 0.62, 'type'] <- "Peripherals"
zi_pi[zi_pi$within_module_connectivities < 2.5 & zi_pi$among_module_connectivities >= 0.62, 'type'] <- "Connectors"
zi_pi[zi_pi$within_module_connectivities >= 2.5 & zi_pi$among_module_connectivities < 0.62, 'type'] <- "Module hubs"
zi_pi[zi_pi$within_module_connectivities >= 2.5 & zi_pi$among_module_connectivities >= 0.62, 'type'] <- "Network hubs"

# 添加到网络属性
V(g)$Zi <- zi_pi$within_module_connectivities[match(V(g)$name, zi_pi$node)]
V(g)$Pi <- zi_pi$among_module_connectivities[match(V(g)$name, zi_pi$node)]
V(g)$role <- zi_pi$type[match(V(g)$name, zi_pi$node)]

# 输出表格
write.csv(zi_pi, "低盐zi_pi_result.csv", row.names = FALSE)
cat("✅ Zi-Pi 计算完成，结果已写入 'zi_pi_result.csv'\n")

# ==== 22. 绘制 Zi–Pi 模块角色散点图 ====

# ==== 22. 绘制 Zi–Pi 模块角色散点图（自动适应坐标轴范围） ====

library(ggplot2)

# 读取结果
zi_pi <- read.csv("低盐zi_pi_result.csv")
zi_pi <- na.omit(zi_pi)

# 分类因子顺序
zi_pi$type <- factor(zi_pi$type, levels = c("Peripherals", "Connectors", "Module hubs", "Network hubs"))

# 绘图
zi_pi_plot <- ggplot(zi_pi, aes(x = among_module_connectivities, y = within_module_connectivities)) +
  geom_point(aes(color = type), alpha = 0.8, size = 3.5, shape = 17) +
  scale_y_continuous(limits = c(-2, 7))+ #有超出坐标轴范围的点的话就把这行代码删除了
  scale_color_manual(
    values = c("Peripherals" = "#9384B4",
               "Connectors" = "#83B9BB",
               "Module hubs" = "#F2A2AF",
               "Network hubs" = "#B4E1F1")
  ) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(colour = 'black'),
        panel.background = element_blank(),
        legend.key = element_blank()) +
  labs(x = "Among-module connectivities (Pi)",
       y = "Within-module connectivities (Zi)",
       color = "Node type") +
  geom_vline(xintercept = 0.62, linetype = 2, linewidth = 1) +
  geom_hline(yintercept = 2.5, linetype = 2, linewidth = 1) +
  theme_bw() +
  theme(
    text = element_text(family = "serif", face = "bold"),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 15, face = "bold"),
    legend.title = element_text(size = 17, face = "bold"),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.key = element_blank(),
    axis.ticks.length = unit(-0.25, "cm"),
    axis.text.x = element_text(margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")),
    axis.text.y = element_text(margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))
  )

# 显示图
print(zi_pi_plot)

# 保存
ggsave("zi_pi_plot.pdf", zi_pi_plot, width = 7, height = 6)
ggsave("高盐zi_pi_plot.png", zi_pi_plot, width = 7, height = 6, dpi = 300)

library(eoffice)
topptx( zi_pi_plot, filename = "低盐zi_pi_plot.pptx", width = 8, height = 4)



# ==== 23. 计算 DOM–OTU 网络正负凝聚力（cohesion） ====

cat("开始计算 DOM–OTU 网络的正负凝聚力...\n")

# ==== 1. 使用 edge_df 构建 OTU–DOM 相关性矩阵 ====
otu_vars <- unique(edge_df$from)
dom_vars <- unique(edge_df$to)

cor_matrix <- matrix(0, nrow = length(otu_vars), ncol = length(dom_vars),
                     dimnames = list(otu_vars, dom_vars))

for (i in 1:nrow(edge_df)) {
  cor_matrix[edge_df$from[i], edge_df$to[i]] <- edge_df$correlation[i]
}

# ==== 2. 提取并对齐 OTU 和 DOM 数据 ====
otu_mat <- otu_sub[, otu_vars, drop = FALSE]
dom_mat <- dom_sub[, dom_vars, drop = FALSE]

# 替换缺失值为 0（若有）
otu_mat[is.na(otu_mat)] <- 0
dom_mat[is.na(dom_mat)] <- 0

# ==== 3. 函数：计算一个样本的正负凝聚力 ====
weighted_correlation <- function(otu_row, dom_row, cor_mat) {
  pos_mat <- cor_mat
  neg_mat <- cor_mat
  pos_mat[pos_mat <= 0] <- 0
  neg_mat[neg_mat >= 0] <- 0
  
  cohesion_pos <- sum(as.numeric(otu_row) %*% pos_mat * as.numeric(dom_row))
  cohesion_neg <- sum(as.numeric(otu_row) %*% neg_mat * as.numeric(dom_row))
  
  return(c(pos = cohesion_pos, neg = cohesion_neg))
}

# ==== 4. 批量计算样本凝聚力 ====
cohesion_results <- data.frame()
for (sample in intersect(rownames(otu_mat), rownames(dom_mat))) {
  otu_vec <- otu_mat[sample, , drop = FALSE]
  dom_vec <- dom_mat[sample, , drop = FALSE]
  
  res <- weighted_correlation(otu_vec, dom_vec, cor_matrix)
  pos <- res["pos"]
  neg <- res["neg"]
  ratio <- ifelse(abs(pos) == 0, NA, abs(neg) / abs(pos))
  total <- abs(pos) + abs(neg)
  
  cohesion_results <- rbind(cohesion_results, data.frame(
    Sample = sample,
    Positive_Cohesion = pos,
    Negative_Cohesion = neg,
    Cohesion_Ratio = ratio,
    Total_Cohesion = total
  ))
}

# ==== 5. 导出结果 ====
write.csv(cohesion_results, "dom_otu_sample_cohesion.csv", row.names = FALSE)
cat("✅ DOM–OTU 网络正负凝聚力计算完成，结果已保存至 dom_otu_sample_cohesion.csv\n")

