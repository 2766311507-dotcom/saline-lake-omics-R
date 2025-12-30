# 加载必要的库
library(vegan)
library(dplyr)

# ========= 工作目录 =========
setwd("D:/盐湖/写作/室内/DOM/质谱/DOM多样性")

# ========= Kellerman 范围分类函数 =========
classify_compound <- function(hc, oc) {
  if (is.na(hc) || is.na(oc)) return("Unclassified")
  if (oc > 0   & oc < 0.3  & hc > 1.5 & hc < 2.0) return("Lipid")
  if (oc > 0.3 & oc < 0.55 & hc > 1.5 & hc < 2.2) return("Protein")
  if (oc > 0.55& oc < 0.67 & hc > 1.5 & hc < 2.2) return("Amino Sugar")
  if (oc > 0.67& oc < 1.2  & hc > 1.5 & hc < 2.0) return("Carbohydrate")
  if (oc > 0   & oc < 0.1  & hc > 0.7 & hc < 1.5) return("Unsaturated Hydrocarbon")
  if (oc > 0.1 & oc < 0.67 & hc > 0.7 & hc < 1.5) return("Lignin-like")
  if (oc > 0   & oc < 0.67 & hc > 0.2 & hc < 0.7) return("Condensed Aromatic")
  if (oc > 0.67& oc < 1.2  & hc > 0.5 & hc < 1.5) return("Tannin")
  return("Unclassified")
}

# ========= 样本清单（CSV） =========
samples <- c("LSW_D0", "LSW_D100", "LSI_D0", "LSI_D100", "LSS_D0", "LSS_D100",
             "HSW_D0", "HSW_D100", "HSI_D0", "HSI_D100", "HSS_D0", "HSS_D100")

result_list <- list()

for (sample in samples) {
  file <- paste0(sample, ".csv")
  message(">>> 读取: ", file)
  if (!file.exists(file)) { warning("找不到文件: ", file); next }
  
  # 读取 CSV，并保留原始列名（包含斜杠也无妨，后面统一替换）
  df <- tryCatch(read.csv(file, check.names = FALSE, stringsAsFactors = FALSE),
                 error = function(e) { warning("读入失败: ", file, " | ", e$message); return(NULL) })
  if (is.null(df) || nrow(df) == 0) { warning("数据为空: ", file); next }
  
  # 将 H/C 与 O/C 改成 H_C / O_C
  names(df) <- gsub("/", "_", names(df))
  
  # 期望最简列：category, Intensity, O_C, H_C
  needed <- c("category", "Intensity", "O_C", "H_C")
  missing_cols <- setdiff(needed, names(df))
  if (length(missing_cols) > 0) {
    warning("缺少必要列 ", paste(missing_cols, collapse=","), " ：", file)
    next
  }
  
  # 转数值
  df$Intensity <- suppressWarnings(as.numeric(df$Intensity))
  df$O_C <- suppressWarnings(as.numeric(df$O_C))
  df$H_C <- suppressWarnings(as.numeric(df$H_C))
  
  # 元素组合直接来自 category
  df$Element_Group <- as.character(df$category)
  
  # Van Krevelen 化合物类别
  df$Compound_Class <- mapply(classify_compound, df$H_C, df$O_C)
  
  # —— 计算多样性 ——
  h_mol <- diversity(df$Intensity, index = "shannon")
  
  ele_table <- df %>% group_by(Element_Group) %>% summarise(abund = sum(Intensity, na.rm = TRUE), .groups = "drop")
  h_ele <- diversity(ele_table$abund, index = "shannon")
  
  class_table <- df %>% group_by(Compound_Class) %>% summarise(abund = sum(Intensity, na.rm = TRUE), .groups = "drop")
  h_com <- diversity(class_table$abund, index = "shannon")
  
  result_list[[sample]] <- data.frame(Sample = sample, H_Mol = h_mol, H_Ele = h_ele, H_Com = h_com)
  
  message("    元素组 n=", nrow(ele_table), " | 化合物类 n=", nrow(class_table))
}

if (length(result_list) == 0) stop("没有任何样本成功计算，请检查列名与文件是否存在。")

final_result <- bind_rows(result_list)
print(final_result)
write.csv(final_result, "DOM_Diversity_Results.csv", row.names = FALSE)
message("✅ 已导出：DOM_Diversity_Results.csv")
