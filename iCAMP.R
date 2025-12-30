# =========================================
# iCAMP 全流程脚本（基于“方案A”），适配你的数据
# 输入文件：otu_table.csv、otu.taxonomy.csv、Group.csv、env.csv、otus.tre
# 输出路径：./iCAMP_output
# =========================================

# 1. 设置工作目录与文件名
wd <- "D:/盐湖/写作/零模型" 
setwd(wd)

# 输入文件
com.file   <- "otu_table.csv"         # OTU丰度表（CSV，行：样本，列：OTU）
tree.file  <- "otus1.tre"              # 系统发育树（.tre / Newick格式）
clas.file  <- "otu.taxonomy.csv"      # OTU分类注释（CSV，行：OTU，列：taxonomy等）
group.file <- "Group.csv"             # 分组信息（CSV，行：样本，列：Group）
env.file   <- "env.csv"               # 环境因子（CSV，行：样本，列：各环境变量）

# 输出文件夹
save.wd <- file.path(wd, "iCAMP新6_output")
if(!dir.exists(save.wd)) dir.create(save.wd)

# 2. 关键参数
prefix    <- "MyProject"  # 输出文件前缀
rand.time <- 1000         # 随机化次数（建议1000）
nworker   <- 12            # 并行线程数
ds         <- 1.6        # 系统发育分箱阈值
bin.size.limit <- 42      # 每个bin最小OTU数 24最优
abund.cut  <- 3           # 最低OTU总丰度阈值，用于筛除稀有OTU
sig.index  <- "Confidence" # iCAMP组装机制判别指标

# 3. 加载R包
if(!require(iCAMP))    install.packages("iCAMP")
if(!require(ape))      install.packages("ape")
if(!require(bigmemory))install.packages("bigmemory")
library(iCAMP)
library(ape)
library(bigmemory)

# 4. 生成 treat2col.txt（兼容 iCAMP 的“处理信息表”）
treat_df <- read.csv(group.file, header=TRUE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
# 假设只有一列“Group”，无需修改即可
write.table(treat_df, file="treat2col.txt", sep="\t", quote=FALSE, col.names=NA)

# 5. 读取数据
comm  <- t(read.csv(com.file, header=TRUE, row.names=1, check.names=FALSE))      # 转置：行=样本，列=OTU
tree  <- read.tree(tree.file)
clas  <- read.csv(clas.file, header=TRUE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
treat <- read.table("treat2col.txt", header=TRUE, sep="\t", row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
env   <- read.csv(env.file, header=TRUE, row.names=1, check.names=FALSE)

# 6. 匹配样本ID
sampid.check <- match.name(
  rn.list = list(comm=comm, treat=treat, env=env)
)
comm  <- sampid.check$comm
treat <- sampid.check$treat
env   <- sampid.check$env
# 去除全0样本
comm <- comm[ , colSums(comm) > 0, drop=FALSE]

# 7. 匹配OTU/分类/树ID
spid.check <- match.name(
  cn.list   = list(comm=comm),
  rn.list   = list(clas=clas),
  tree.list = list(tree=tree)
)
comm <- spid.check$comm
clas <- spid.check$clas
tree <- spid.check$tree

# 8. 计算系统发育距离矩阵（bigmemory格式）
setwd(save.wd)
if(!file.exists("pd.desc")) {
  pd.big <- pdist.big(tree=tree, wd=save.wd, nworker=nworker)
} else {
  tip.labels <- read.csv("pd.taxon.name.csv", row.names=1, stringsAsFactors=FALSE)[,1]
  pd.big <- list(
    tip.label = tip.labels,
    pd.file   = "pd.desc",
    pd.wd     = save.wd
  )
}

# 9. 评估生态位偏好差异（需要env）
niche.dif <- dniche(
  env      = env, 
  comm     = comm, 
  method   = "niche.value", 
  nworker  = nworker, 
  out.dist = FALSE, 
  bigmemo  = TRUE, 
  nd.wd    = save.wd
)

# 10. 分箱 & 系统发育信号检测
# 10.1 确保树有根
if(!is.rooted(tree)) {
  rt <- midpoint.root.big(
    tree   = tree,
    pd.desc= pd.big$pd.file,
    pd.spname = pd.big$tip.label,
    pd.wd  = pd.big$pd.wd,
    nworker= nworker
  )
  tree  <- rt$tree
}

# 10.2 分箱
phylobin <- taxa.binphy.big(
  tree          = tree, 
  pd.desc       = pd.big$pd.file, 
  pd.spname     = pd.big$tip.label,
  pd.wd         = pd.big$pd.wd, 
  ds            = ds, 
  bin.size.limit= bin.size.limit,
  nworker       = nworker
)

# 10.3 信号检测
sp.bin    <- phylobin$sp.bin[,3,drop=FALSE]
sp.ra     <- colMeans(comm / rowSums(comm))
commc     <- comm[, colSums(comm) >= abund.cut, drop=FALSE]
spname.use<- colnames(commc)

binps <- ps.bin(
  sp.bin     = sp.bin,
  sp.ra      = sp.ra,
  spname.use = spname.use,
  pd.desc    = pd.big$pd.file,
  pd.spname  = pd.big$tip.label,
  pd.wd      = pd.big$pd.wd,
  nd.list    = niche.dif$nd,
  nd.spname  = niche.dif$names,
  ndbig.wd   = niche.dif$nd.wd,
  cor.method = "pearson",
  r.cut      = 0.1,
  p.cut      = 0.05,
  min.spn    = 5
)

# 保存信号检测结果
write.csv(
  data.frame(ds=ds, n.min=bin.size.limit, binps$Index),
  file=file.path(save.wd, paste0(prefix, ".PhyloSignalSummary.csv")),
  row.names=FALSE
)
detail.df <- cbind(BinID=rownames(binps$detail), binps$detail)
write.csv(
  detail.df,
  file=file.path(save.wd, paste0(prefix, ".PhyloSignalDetail.csv")),
  row.names=FALSE
)

# 11. iCAMP 主分析（组装机制划分）
icres <- icamp.big(
  comm            = comm,
  pd.desc         = pd.big$pd.file,
  pd.spname       = pd.big$tip.label,
  pd.wd           = pd.big$pd.wd,
  rand            = rand.time,
  tree            = tree,
  prefix          = prefix,
  ds              = ds,
  pd.cut          = NA,
  sp.check        = TRUE,
  phylo.rand.scale= "within.bin",
  taxa.rand.scale = "across.all",
  phylo.metric    = "bMPD",
  sig.index       = sig.index,
  bin.size.limit  = bin.size.limit,
  nworker         = nworker,
  rtree.save      = FALSE,
  detail.save     = TRUE,
  qp.save         = FALSE,
  detail.null     = FALSE,
  ignore.zero     = TRUE,
  output.wd       = save.wd,
  correct.special = TRUE,
  unit.sum        = rowSums(comm),
  special.method  = "depend",
  ses.cut         = 1.96,
  rc.cut          = 0.95,
  conf.cut        = 0.975,
  omit.option     = "no",
  meta.ab         = NULL
)

# 12. bin水平统计 & 导出
icbin <- icamp.bins(
  icamp.detail  = icres$detail,
  treat         = treat,
  clas          = clas,
  silent        = FALSE,
  boot          = TRUE,
  rand.time     = rand.time,
  between.group = TRUE
)
save(icbin, file=file.path(save.wd, paste0(prefix, ".iCAMP.Summary.rda")))
write.csv(icbin$Pt,   file=file.path(save.wd, paste0(prefix, ".ProcessImportance_EachGroup.csv")), row.names=FALSE)
write.csv(icbin$Ptk,  file=file.path(save.wd, paste0(prefix, ".ProcessImportance_EachBin_EachGroup.csv")), row.names=FALSE)
write.csv(icbin$Ptuv, file=file.path(save.wd, paste0(prefix, ".ProcessImportance_EachTurnover.csv")), row.names=FALSE)
write.csv(icbin$BPtk, file=file.path(save.wd, paste0(prefix, ".BinContributeToProcess_EachGroup.csv")), row.names=FALSE)
write.csv(
  data.frame(ID=rownames(icbin$Class.Bin), icbin$Class.Bin, stringsAsFactors=FALSE),
  file=file.path(save.wd, paste0(prefix, ".Taxon_Bin.csv")),
  row.names=FALSE
)
write.csv(icbin$Bin.TopClass, file=file.path(save.wd, paste0(prefix, ".Bin_TopTaxon.csv")), row.names=FALSE)

# 13. Bootstrapping 测试
i <- 1
treat.use    <- treat[, i, drop=FALSE]
icamp.result <- icres$CbMPDiCBraya
icboot <- icamp.boot(
  icamp.result = icamp.result,
  treat        = treat.use,
  rand.time    = rand.time,
  compare      = TRUE,
  silent       = FALSE,
  between.group= TRUE,
  ST.estimation= TRUE
)
save(icboot, file=file.path(save.wd, paste0(prefix, ".iCAMP.Boot.", colnames(treat)[i], ".rda")))
write.csv(icboot$summary, file=file.path(save.wd, paste0(prefix, ".iCAMP.BootSummary.", colnames(treat)[i], ".csv")), row.names=FALSE)
write.csv(icboot$compare, file=file.path(save.wd, paste0(prefix, ".iCAMP.Compare.", colnames(treat)[i], ".csv")), row.names=FALSE)

# ========== 完成 ==========
message("iCAMP analysis complete. All results saved under ", save.wd)

# 11.1 从iCAMP主分析结果提取βNRI和RC_bray
# 提取数据
SigbMPDi <- icres$detail$SigbMPDi
SigBCa   <- icres$detail$SigBCa
bin.weight <- icres$detail$bin.weight

# 样本对
sample1 <- SigbMPDi$name1
sample2 <- SigbMPDi$name2

# bin数量
nbin <- sum(grepl("^CbMPDi\\.bin", names(SigbMPDi)))

# 构建加权平均
get_weighted_value <- function(df_value, df_weight, prefix_value, prefix_weight) {
  # 提取所有bin值
  values  <- as.matrix(df_value[, grep(prefix_value, names(df_value)), drop=FALSE])
  weights <- as.matrix(df_weight[, grep(prefix_weight, names(df_weight)), drop=FALSE])
  # 加权平均（处理可能为0/NA的情况）
  weighted_sum <- rowSums(values * weights, na.rm=TRUE)
  sum_weights  <- rowSums(weights, na.rm=TRUE)
  res <- weighted_sum / sum_weights
  return(res)
}

# 全局βNRI/βNTI
global_betaNRI <- get_weighted_value(SigbMPDi, bin.weight, "^CbMPDi\\.bin", "^bin")
# 全局RC_bray
global_RC      <- get_weighted_value(SigBCa,   bin.weight, "^Cbraya\\.bin", "^bin")

# 结果表格
betaNRI_RC_df <- data.frame(
  Sample1 = sample1,
  Sample2 = sample2,
  betaNRI = global_betaNRI,
  RC_bray = global_RC
)

# 保存
write.csv(
  betaNRI_RC_df,
  file = file.path(save.wd, paste0(prefix, ".Global_betaNRI_RC.csv")),
  row.names = FALSE
)
message("全局加权βNRI和RC_bray已保存：", file.path(save.wd, paste0(prefix, ".Global_betaNRI_RC.csv")))


# ==== 读取分组信息 ====
group_info <- read.csv(group.file, header=TRUE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)

# 为每个样本对赋予分组标签
betaNRI_RC_df$Group1 <- group_info[betaNRI_RC_df$Sample1, "Group"]
betaNRI_RC_df$Group2 <- group_info[betaNRI_RC_df$Sample2, "Group"]

# 标注是“组内”还是“组间”
betaNRI_RC_df$GroupCompare <- ifelse(
  betaNRI_RC_df$Group1 == betaNRI_RC_df$Group2, "Within", "Between"
)

# 再合并组信息（比如 LS-LS, LS-HS, HS-HS 等）
betaNRI_RC_df$GroupPair <- apply(
  betaNRI_RC_df[, c("Group1", "Group2")], 1,
  function(x) paste(sort(x), collapse = "-")
)

# 输出完整表格
write.csv(
  betaNRI_RC_df,
  file = file.path(save.wd, paste0(prefix, ".Global_betaNRI_RC_grouped.csv")),
  row.names = FALSE
)

# 可选：输出“组间”与“组内”分别单独表格
write.csv(
  subset(betaNRI_RC_df, GroupCompare=="Within"),
  file = file.path(save.wd, paste0(prefix, ".Global_betaNRI_RC_withinGroup.csv")),
  row.names = FALSE
)
write.csv(
  subset(betaNRI_RC_df, GroupCompare=="Between"),
  file = file.path(save.wd, paste0(prefix, ".Global_betaNRI_RC_betweenGroup.csv")),
  row.names = FALSE
)

# 1. 获取bin数量和bin名
nbin <- sum(grepl("^CbMPDi\\.bin", names(SigbMPDi)))
bin_ids <- paste0("bin", 1:nbin)

# 2. 整理为长表
bin_long_list <- list()
for (i in 1:nbin) {
  betaNRI_col <- paste0("CbMPDi.bin", i)
  RC_col      <- paste0("Cbraya.bin", i)
  
  bin_df <- data.frame(
    Bin = bin_ids[i],
    Sample1 = SigbMPDi$name1,
    Sample2 = SigbMPDi$name2,
    betaNRI = SigbMPDi[[betaNRI_col]],
    RC_bray = SigBCa[[RC_col]]
  )
  bin_long_list[[i]] <- bin_df
}
bin_long <- do.call(rbind, bin_long_list)

# 3. 分组标签
bin_long$Group1 <- group_info[bin_long$Sample1, "Group"]
bin_long$Group2 <- group_info[bin_long$Sample2, "Group"]
bin_long$GroupCompare <- ifelse(bin_long$Group1 == bin_long$Group2, "Within", "Between")
bin_long$GroupPair <- apply(
  bin_long[, c("Group1", "Group2")], 1,
  function(x) paste(sort(x), collapse = "-")
)

# 4. 输出
write.csv(
  bin_long,
  file = file.path(save.wd, paste0(prefix, ".AllBin_betaNRI_RC_grouped.csv")),
  row.names = FALSE
)
cat("✅ 所有bin的betaNRI/RC已整合到一张表，并已导出：",
    file.path(save.wd, paste0(prefix, ".AllBin_betaNRI_RC_grouped.csv")), "\n")

# 全部出现过的样本名
sample_names <- sort(unique(c(SigbMPDi$name1, SigbMPDi$name2)))
nbin <- sum(grepl("^CbMPDi\\.bin", names(SigbMPDi)))
bin_ids <- paste0("bin", 1:nbin)

for (i in 1:nbin) {
  betaNRI_col <- paste0("CbMPDi.bin", i)
  beta_mat <- matrix(NA, nrow=length(sample_names), ncol=length(sample_names),
                     dimnames=list(sample_names, sample_names))
  for (row in 1:nrow(SigbMPDi)) {
    s1 <- SigbMPDi$name1[row]
    s2 <- SigbMPDi$name2[row]
    val <- SigbMPDi[[betaNRI_col]][row]
    # only fill if both s1, s2 are in sample_names
    if (!is.na(match(s1, sample_names)) && !is.na(match(s2, sample_names))) {
      beta_mat[s1, s2] <- val
      beta_mat[s2, s1] <- val
    }
  }
  write.csv(beta_mat, file=file.path(save.wd, paste0(prefix, "_", bin_ids[i], "_betaNRI_matrix.csv")), quote=FALSE)
}
cat("✅ 每个bin的betaNRI已分别输出为矩阵文件！\n")


#构建bin的系统发育树
library(data.table)
library(ape)
library(dplyr)
# === 1. 读取原始大树（tree） ===
tree <- read.tree(file.path(save.wd, "otus1.tre"))

# === 2. 读取所有 Bin 的代表 OTU 注释表 ===
bin_df <- fread(file.path(save.wd, "MyProject.Bin_TopTaxon.csv")) %>%
  mutate(
    Bin     = tolower(Bin),         # bin 名小写化（与后续统一）
    TopOTU  = TopTaxonID            # 丰度最高的 OTU
  )

# === 3. 构建 Bin ↔ Top OTU 对应表 ===
repr_otu <- bin_df$TopOTU
repr_bin <- bin_df$Bin

# === 4. 剪枝构建 Bin 系统发育树 ===
bin_tree_all <- drop.tip(tree, setdiff(tree$tip.label, repr_otu))
bin_tree_all$tip.label <- repr_bin  # 将 OTU 重命名为 Bin 名

# === 5. 输出 Newick 文件 ===
write.tree(
  bin_tree_all,
  file = file.path(save.wd, "assemblytree_all.nwk")
)

cat("✅ 所有 Bin 的系统发育树已保存：assemblytree_all.nwk\n")



library(data.table)
library(dplyr)
library(tidyr)

# 1. Top Bin 基本信息
bin_tax <- fread(file.path(save.wd, "MyProject.Bin_TopTaxon.csv")) %>%
  select(Bin, Phylum = Phylum.maxNamed)
bin_tax$Bin <- tolower(bin_tax$Bin)

# 2. Bin × Group × Process
proc_raw <- fread(file.path(save.wd, "MyProject.BinContributeToProcess_EachGroup.csv"))

proc_long <- proc_raw %>%
  pivot_longer(
    cols = starts_with("bin"),
    names_to = "Bin",
    values_to = "Val"
  ) %>%
  mutate(
    Val = as.numeric(Val),
    Group = trimws(Group),
    Proc = trimws(Process)
  ) %>%
  filter(!is.na(Val)) %>%
  select(Bin, Group, Proc, Val)

proc_sum <- proc_long %>%
  group_by(Bin, Group, Proc) %>%
  summarise(Val = mean(Val), .groups = "drop") %>%
  mutate(Col = paste(Group, Proc, sep = ".")) %>%
  select(Bin, Col, Val)

proc_wide <- proc_sum %>%
  pivot_wider(
    names_from  = Col,
    values_from = Val,
    values_fill = list(Val = 0)
  )

proc_wide$Bin <- tolower(proc_wide$Bin)

# 3. 合并 Phylum 列，仅保留 TopBin
metadata <- left_join(bin_tax, proc_wide, by = "Bin") %>%
  relocate(Bin, Phylum)

# 4. 移除 LS_vs_HS.* 这几列
metadata <- metadata %>%
  select(-matches("^LS_vs_HS\\."))

# 5. 计算并插入 LS.bar、HS.bar
ls_cols <- grep("^LS\\.", names(metadata), value = TRUE)
hs_cols <- grep("^HS\\.", names(metadata), value = TRUE)

metadata$LS.bar <- rowSums(metadata[, ..ls_cols], na.rm = TRUE)
metadata$HS.bar <- rowSums(metadata[, ..hs_cols], na.rm = TRUE)

# 插入到指定位置
# 先找到 HS.HoS 和 LS.HoS 的位置
hs_pos <- which(names(metadata) == "HS.HoS")
ls_pos <- which(names(metadata) == "LS.HoS")

# 重新排序列
new_order <- c(
  1:hs_pos,                      # 到 HS.HoS
  which(names(metadata) == "HS.bar"),
  (hs_pos+1):(ls_pos),           # HS.HoS 后到 LS.HoS
  which(names(metadata) == "LS.bar"),
  (ls_pos+1):ncol(metadata)      # 之后所有
)

metadata <- metadata[, ..new_order]

# 6. 写出
fwrite(
  metadata,
  file = file.path(save.wd, "metadata.txt"),
  sep  = "\t",
  quote= FALSE
)

cat("✅ TopBin metadata.txt 已生成：", file.path(save.wd, "metadata.txt"), "\n")











# —— 1. 读取 TopBin 注释文件 & 按 BinRA 排序取前25 ——
bin_tax_all <- fread(file.path(save.wd, "MyProject.Bin_TopTaxon.csv")) %>%
  mutate(Bin = tolower(Bin))  # 确保小写一致

top25_bin_tax <- bin_tax_all %>%
  arrange(desc(BinRA)) %>%
  slice_head(n = 25) %>%
  select(Bin, Phylum = Phylum.maxNamed)

# —— 2. 读取 Bin × Group × Process 表 ——
proc_raw <- fread(file.path(save.wd, "MyProject.BinContributeToProcess_EachGroup.csv"))

proc_long <- proc_raw %>%
  pivot_longer(
    cols      = starts_with("bin"),
    names_to  = "Bin",
    values_to = "Val"
  ) %>%
  mutate(
    Bin    = tolower(Bin),     # 统一小写
    Val    = as.numeric(Val),
    Group  = trimws(Group),
    Proc   = trimws(Process)
  ) %>%
  filter(!is.na(Val)) %>%
  select(Bin, Group, Proc, Val)

# —— 3. 保留前25个 Bin 的数据 ——
proc_top25 <- proc_long %>%
  filter(Bin %in% top25_bin_tax$Bin)

# —— 4. 汇总每个 Bin × Group × Process ——
proc_sum <- proc_top25 %>%
  group_by(Bin, Group, Proc) %>%
  summarise(Val = mean(Val), .groups="drop") %>%
  mutate(Col = paste(Group, Proc, sep = ".")) %>%
  select(Bin, Col, Val)

# —— 5. 转宽表（每 Bin 一行） ——
proc_wide <- proc_sum %>%
  pivot_wider(
    names_from  = Col,
    values_from = Val,
    values_fill = list(Val = 0)
  )

# —— 6. 合并注释并导出 metadata_top25.txt ——
metadata_top25 <- left_join(top25_bin_tax, proc_wide, by = "Bin") %>%
  relocate(Bin, Phylum)

fwrite(
  metadata_top25,
  file = file.path(save.wd, "metadata_top25.txt"),
  sep = "\t",
  quote = FALSE
)

cat("✅ metadata_top25.txt 已生成，包含前25个 Bin：", file.path(save.wd, "metadata_top25.txt"), "\n")

# === 1. 读取原始大树（tree） ===
tree <- read.tree(file.path(save.wd, "otus.tre"))

# 2. 读取 TopBin 注释表
topbin_df <- fread(file.path(save.wd, "MyProject.Bin_TopTaxon.csv")) %>%
  arrange(desc(BinRA)) %>%
  slice_head(n = 25) %>%
  mutate(
    Bin     = tolower(Bin),         # bin 名小写化
    TopOTU  = TopTaxonID            # 丰度最高的 OTU
  )

# 3. 构建 Bin ↔ Top OTU 对应表
repr_otu <- topbin_df$TopOTU
repr_bin <- topbin_df$Bin

# 4. 剪枝构建 Top25 树
bin_tree_top25 <- drop.tip(tree, setdiff(tree$tip.label, repr_otu))
bin_tree_top25$tip.label <- repr_bin  # 重命名为 bin

# 5. 输出 Newick 文件
write.tree(
  bin_tree_top25,
  file = file.path(save.wd, "assemblytree_top25.nwk")
)

cat("✅ Top25 Bin 的系统发育树已保存：assemblytree_top25.nwk\n")