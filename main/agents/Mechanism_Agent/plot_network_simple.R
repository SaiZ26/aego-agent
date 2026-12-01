#!/usr/bin/env Rscript
# 网络可视化（ggplot2 版）：输入数据来自 run_Mechanism_Agent.py 的标准输出
# <output>/Mechanism_Agent（00_evidence 证据图 + 03_final 定向网络，排序感知
# 修复 + narrator 两层呈现），节点填充色逻辑与 scheme_3_top20_heatmap_bar.R
# 完全一致，输出到 plot/result/directed_network_rank_aware 相关图。
# 边分两层呈现：证据边（实线，粗细=PPI 分数）为机制推断依据；rank_boost 引导边
# （虚线浅灰，仅为维持 top 基因中心性而补、无证据支持）单独区分，不参与机制归因。

library(dplyr)
library(ggplot2)
library(jsonlite)

# 1) 读取数据：网络边表 + 证据图 + 排序表 + 主题-基因对
#    用法: Rscript plot_network_simple.R <数据集根目录> (含 Mechanism_Agent/ 与
#    GenePrioritizer_Agent/ 子目录, 即 run_pipeline.py 的 --output_name); 缺省
#    用 out/new
base_dir <- if (length(commandArgs(trailingOnly = TRUE)) >= 1) {
  commandArgs(trailingOnly = TRUE)[1]
} else {
  "out/new"
}
mech_dir <- file.path(base_dir, "Mechanism_Agent")  # run_Mechanism_Agent.py 标准输出
data_dir <- file.path(base_dir, "plot", "data")   # 读 gene_id_mapping.csv
out_dir  <- file.path(base_dir, "plot", "result")  # 输出图片

edges <- read.delim(file.path(mech_dir, "03_final/directed_network.tsv"),
                    stringsAsFactors = FALSE)
ev <- fromJSON(file.path(mech_dir, "00_evidence/evidence_graph.json"))
# 排名表：新编号布局 5_Gene_Rank 优先，旧布局 3_Gene_Rank 回退（同 agent 端 resolve_input）
rank_csv <- file.path(base_dir, "GenePrioritizer_Agent/5_Gene_Rank/stage2_final_ranking.csv")
if (!file.exists(rank_csv)) rank_csv <- file.path(base_dir, "GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv")
rank_info <- read.csv(rank_csv, stringsAsFactors = FALSE)
rank_map <- setNames(rank_info$rank, rank_info$gene_id)

# PPI 分数表：来自 evidence_graph.json 的边（gene_a/gene_b 为无序基因对，
# 同一对基因可能有多条证据边，取最大的 ppi_score）
ev_edges <- as.data.frame(ev$edges) %>%
  filter(!is.na(ppi_score)) %>%
  mutate(key = paste(pmin(gene_a, gene_b), pmax(gene_a, gene_b), sep = "|")) %>%
  group_by(key) %>%
  summarise(ppi_score = max(ppi_score), .groups = "drop")

# 2) 节点表：显示标签来自 gene_id_mapping.csv 的 display_id；文件缺失或无映射的
#    基因保留原始 gene_id（该表为绘图辅助数据, 不在 pipeline 标准输出中）
id_map_csv <- file.path(data_dir, "gene_id_mapping.csv")
label_map <- if (file.exists(id_map_csv)) {
  id_map <- read.csv(id_map_csv, stringsAsFactors = FALSE)
  setNames(id_map$display_id, id_map$gene_id)
} else {
  message("[skip] gene_id_mapping.csv 不存在, 节点标签直接用 gene_id: ", id_map_csv)
  character(0)
}
nodes <- ev$nodes %>% select(gene_id) %>% as.data.frame() %>%
  mutate(label = unname(label_map[gene_id]),
         label = ifelse(is.na(label) | !nzchar(label), gene_id, label))
deg <- bind_rows(edges %>% select(gene_id = source),
                 edges %>% select(gene_id = target)) %>%
  count(gene_id, name = "degree")
nodes <- nodes %>% left_join(deg, by = "gene_id") %>% mutate(degree = coalesce(degree, 0L))

# ---- 主题色逻辑（与 scheme_3_top20_heatmap_bar.R 完全一致）----
# 基因填充颜色逻辑:
# 1. 先找到 top-20 基因对应的所有主题;
# 2. 在这些主题中按置信度从高到低选取 top-10 主题;
# 3. top-10 主题的颜色按顺序从 THEME20 的前 10 个色选取 (置信度最高者取第 1 色);
# 4. 一个基因属于多个 top-10 主题时, 只取置信度最高的那个主题的颜色;
# 5. 未落入这 top-10 主题的基因用灰蓝 #8b93a1.
THEME20 <- c("#89CAE7", "#88D19B", "#AFBBFF", "#FFA8B9", "#ECB95F",
             "#D5B2FE", "#FFA15E", "#7CD0BE", "#FF9BC8", "#DDBB9B",
             "#BAE4F1", "#C1E6C5", "#D3DBFF", "#F6D5D9", "#F0DBA5",
             "#E6D7F8", "#FCD6BA", "#BAE6DC", "#FFCDE9", "#EBDACA")
OUT_COL <- "#8b93a1"   # 未落入 top-10 主题的基因（与 scheme_3 一致）

theme_meta <- fromJSON(file.path(base_dir, "GenePrioritizer_Agent/2_Evidence_map/theme_gene_pairs.json"),
                       simplifyDataFrame = FALSE)
theme_df <- do.call(rbind, lapply(theme_meta, function(x) data.frame(
  theme_id = x$theme_id,
  theme_name = x$theme_name,
  rank = as.integer(sub("^M", "", x$theme_id)),
  confidence = as.numeric(x$theme_confidence),
  genes = x[["Gene ID"]],
  stringsAsFactors = FALSE
)))
theme_df <- theme_df[order(-theme_df$confidence, theme_df$rank), ]  # 按置信度从高到低排序

# 全部主题 -> 基因 的展开映射
all_gene_map <- do.call(rbind, lapply(seq_len(nrow(theme_df)), function(i) {
  data.frame(
    gene_id = strsplit(theme_df$genes[i], "\\s+")[[1]],
    theme_rank = theme_df$rank[i],
    confidence = theme_df$confidence[i],
    stringsAsFactors = FALSE
  )
}))

# 1+2. 只保留 top-20 基因出现的主题, 再按置信度从高到低取 top-10
top20_genes <- rank_info$gene_id[rank_info$rank <= 20]
hit_theme_ranks <- sort(unique(all_gene_map$theme_rank[all_gene_map$gene_id %in% top20_genes]))
theme_df <- theme_df[theme_df$rank %in% hit_theme_ranks, ]          # 已是置信度降序
theme_df <- head(theme_df, 10)
# 3. top-10 主题按置信度顺序依次取 THEME20 的前 10 个颜色
theme_df$fill_col <- THEME20[seq_len(nrow(theme_df))]

theme_gene_map <- all_gene_map[all_gene_map$theme_rank %in% theme_df$rank, ]
theme_gene_map$fill_col <- theme_df$fill_col[match(theme_gene_map$theme_rank, theme_df$rank)]
# 4. 同一基因出现在多个 top-10 主题时, 保留置信度最高的主题 (并列时取主题 rank 较小者)
theme_gene_map <- theme_gene_map[order(
  theme_gene_map$gene_id,
  -theme_gene_map$confidence,
  theme_gene_map$theme_rank
), ]
theme_gene_map <- theme_gene_map[!duplicated(theme_gene_map$gene_id), ]
theme_gene_map$theme_id <- theme_df$theme_id[match(theme_gene_map$theme_rank, theme_df$rank)]
theme_gene_map$theme_name <- theme_df$theme_name[match(theme_gene_map$theme_rank, theme_df$rank)]

# 节点主题配色：命中 top-10 主题用对应色，其余统一灰蓝（与 scheme_3 的 Others 一致）
nodes <- nodes %>%
  left_join(theme_gene_map %>% select(gene_id, theme_id, theme_name, fill_col),
            by = "gene_id") %>%
  mutate(theme_fill = ifelse(is.na(fill_col), OUT_COL, fill_col),
         theme_label = ifelse(is.na(theme_id), "Others (outside top-10 themes)",
                              paste0(theme_id, ": ", theme_name)),
         theme_id = ifelse(is.na(theme_id), "(others)", theme_id))

# 排序分组（仅用于控制台统计输出，不参与画图）
nodes <- nodes %>%
  mutate(rank = unname(rank_map[gene_id]),
         rank_group = case_when(is.na(rank) ~ "Other",
                                rank <= 5 ~ "Top 5 (Core)",
                                rank <= 10 ~ "Top 6-10 (Key)",
                                rank <= 15 ~ "Top 11-15",
                                TRUE ~ "Other"))

# ---- 力导向布局（矩阵向量化斥力 + 逐边弹簧 + 向心力，同 plot_network.R）----
set.seed(42)
gene_ids <- nodes$gene_id
n <- length(gene_ids)
idx <- setNames(seq_len(n), gene_ids)
ang0 <- seq(0, 2 * pi, length.out = n + 1)[-(n + 1)]
px <- cos(ang0) * n; py <- sin(ang0) * n
e0 <- idx[edges$source]; e1 <- idx[edges$target]
k_rep <- 300; k_spring <- 0.2; rest <- 20   # 斥力/弹簧系数与边自然长度
k_grav <- 0.05                               # 向心力：把游离节点拉向网络中心
max_step <- 1.6                              # 每轮位移上限（防发散）
for (it in 1:600) {
  dx <- outer(px, px, "-"); dy <- outer(py, py, "-")
  d <- sqrt(dx * dx + dy * dy); diag(d) <- Inf
  fr <- k_rep / (d * d)
  fx <- rowSums(dx / d * fr); fy <- rowSums(dy / d * fr)
  fx <- fx - k_grav * (px - mean(px)); fy <- fy - k_grav * (py - mean(py))
  for (k in seq_along(e0)) {                 # 边弹簧
    i <- e0[k]; j <- e1[k]
    ddx <- px[i] - px[j]; ddy <- py[i] - py[j]
    dd <- sqrt(ddx * ddx + ddy * ddy) + 1e-6
    fs <- k_spring * (dd - rest)
    fx[i] <- fx[i] - fs * ddx / dd; fy[i] <- fy[i] - fs * ddy / dd
    fx[j] <- fx[j] + fs * ddx / dd; fy[j] <- fy[j] + fs * ddy / dd
  }
  sl <- sqrt(fx^2 + fy^2) + 1e-9
  sc <- ifelse(sl > max_step, max_step / sl, 1)
  px <- px + fx * sc; py <- py + fy * sc
}
pos <- data.frame(gene_id = gene_ids, x = px - mean(px), y = py - mean(py))
# 整体居中缩放：节点群压到画布中央，相对结构不变
span <- max(max(abs(pos$x)) / 1.0, max(abs(pos$y)) / 0.72)
pos$x <- pos$x / span; pos$y <- pos$y / span
# 标签径向摆放（小图全标签防压点：按相对质心方向放到节点外侧）
pos <- pos %>%
  mutate(ang = atan2(y, x),
         hjust = ifelse(cos(ang) > 0.35, -0.25, ifelse(cos(ang) < -0.35, 1.25, 0.5)),
         vjust = ifelse(abs(cos(ang)) > 0.35, 0.5, ifelse(sin(ang) > 0, -1.2, 1.8)))
nodes <- nodes %>% left_join(pos, by = "gene_id")

# 标签自适应：节点少（<=30）全标签；大图只标度数 top-12 的 hub
hub_labels <- if (n <= 30) nodes else
  nodes %>% arrange(desc(degree), gene_id) %>% slice_head(n = 12)

# 边段两端内缩 + 三类边（activate / phosphorylate / undirected）；随缩放等比调整
off <- 0.9 / span
edges_seg <- edges %>%
  left_join(pos, by = c("source" = "gene_id")) %>% rename(x0 = x, y0 = y) %>%
  left_join(pos, by = c("target" = "gene_id")) %>% rename(x1 = x, y1 = y) %>%
  mutate(len = sqrt((x1 - x0)^2 + (y1 - y0)^2),
         x0s = x0 + off * (x1 - x0) / len, y0s = y0 + off * (y1 - y0) / len,
         x1s = x1 - off * (x1 - x0) / len, y1s = y1 - off * (y1 - y0) / len,
         edge_type = case_when(relation == "activate" ~ "Directed activation",
                               relation == "phosphorylate" ~ "Directed phosphorylation",
                               TRUE ~ "Undirected association"),
         key = paste(pmin(source, target), pmax(source, target), sep = "|")) %>%
  left_join(ev_edges, by = "key") %>%   # 连线粗细映射的 PPI 分数
  select(-key) %>%
  # 边分层：rank_boost 合成边单独标记（机制推断只依据证据边）
  mutate(edge_class = ifelse(grepl("rank_boost", evidence_types, fixed = TRUE),
                             "Rank-guidance (no evidence)", "Evidence-backed"))

# 3) 画图：节点色 = 基因主题（配色逻辑同 scheme_3_top20_heatmap_bar.R），大小 = 度数，
#    连线粗细 = PPI 分数（evidence_graph.json 的 ppi_score）
theme_tab <- nodes %>% distinct(theme_id, theme_fill, theme_label) %>%
  mutate(ord = match(theme_id, theme_df$theme_id)) %>%
  arrange(is.na(ord), ord) %>%
  select(-ord)
theme_pal <- setNames(theme_tab$theme_fill, theme_tab$theme_id)
theme_labs <- setNames(theme_tab$theme_label, theme_tab$theme_id)

# PPI 分数范围，linewidth 的 limits 固定到该区间使粗细差异可见
ppi_lim <- range(edges_seg$ppi_score, na.rm = TRUE)
# 无 PPI 证据的边（仅少量 directed 边）按最低 PPI 分数画最细的线
edges_seg$ppi_score[is.na(edges_seg$ppi_score)] <- ppi_lim[1]

p <- ggplot() +
  # rank_boost 引导边画在最底层：虚线浅灰、固定细线宽（无 PPI 证据不映射粗细）
  geom_segment(data = subset(edges_seg, edge_class == "Rank-guidance (no evidence)"),
               aes(x = x0s, y = y0s, xend = x1s, yend = y1s,
                   linetype = edge_class),
               color = "#b9c0ca", linewidth = 0.35) +
  # 证据边（无向关联）：实线，粗细映射 PPI 分数
  geom_segment(data = subset(edges_seg, edge_type == "Undirected association" &
                               edge_class == "Evidence-backed"),
               aes(x = x0s, y = y0s, xend = x1s, yend = y1s,
                   linewidth = ppi_score, linetype = edge_class),
               color = "grey70") +
  geom_segment(data = subset(edges_seg, edge_type == "Directed activation"),
               aes(x = x0s, y = y0s, xend = x1s, yend = y1s,
                   linewidth = ppi_score),
               color = "#2166ac",
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_segment(data = subset(edges_seg, edge_type == "Directed phosphorylation"),
               aes(x = x0s, y = y0s, xend = x1s, yend = y1s,
                   linewidth = ppi_score),
               color = "#762a83",
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(data = nodes,
             aes(x = x, y = y, size = degree, fill = theme_id),
             shape = 21, color = "grey30", stroke = 0.4, alpha = 0.95) +
  geom_text(data = hub_labels,
            aes(x = x, y = y, label = label), size = 2.9,
            hjust = hub_labels$hjust, vjust = hub_labels$vjust,
            fontface = if (n > 30) "bold" else "plain") +
  # 基因节点颜色图例不在图中展示（guide = "none"）；
  # scale_fill_manual 仍需保留，用于 theme_id -> 主题色的映射
  scale_fill_manual(values = theme_pal, labels = theme_labs, name = "Theme",
                    guide = "none") +
  # 边类型图例：证据边（实线）vs rank 引导边（虚线，无证据支持）
  scale_linetype_manual(values = c("Evidence-backed" = "solid",
                                   "Rank-guidance (no evidence)" = "11"),
                        name = "Edge type") +
  scale_size_continuous(range = c(1.5, 7), name = "Degree") +
  # 连线粗细映射 PPI 分数；无 PPI 证据的边已填为最低分（最细）
  # 图例线条颜色覆盖为 grey70，与图中 undirected 连线颜色一致
  scale_linewidth_continuous(range = c(0.25, 1.3), limits = ppi_lim,
                             name = "PPI score",
                             guide = guide_legend(override.aes = list(color = "grey70"))) +
  coord_fixed(xlim = c(-1.15, 1.15), ylim = c(-1.15 * 10 / 14, 1.15 * 10 / 14)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        panel.border = element_blank(),   # 去掉绘图区外框
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())

# 4) 保存图片：png（位图）+ svg（矢量，svglite 可用时）+ pptx（rvg 矢量，可在 PowerPoint 中编辑）
# 输出到 plot/result/ 下 directed_network_rank_aware 相关图（数据来自 plot/data/test_mechanism）
out_png  <- file.path(out_dir, "directed_network_rank_aware.png")
out_svg  <- file.path(out_dir, "directed_network_rank_aware.svg")
out_pptx <- file.path(out_dir, "directed_network_rank_aware.pptx")
ggsave(out_png, p, width = 14, height = 10, dpi = 300, bg = "white")
message("[save] png  -> ", out_png)

# svg 矢量图（ggplot2 的 svg 设备由 svglite 提供；未安装时跳过，不联网安装）
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(out_svg, p, width = 14, height = 10, bg = "white")
  message("[save] svg  -> ", out_svg)
} else {
  message("[skip] svglite 未安装，跳过 svg 导出")
}

if (requireNamespace("rvg", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  ppt <- officer::read_pptx()
  ppt <- officer::add_slide(ppt, layout = "Title and Content", master = "Office Theme")
  ppt <- officer::ph_with(ppt, rvg::dml(ggobj = p),
                          location = officer::ph_location_fullsize())
  print(ppt, target = out_pptx)
  message("[save] pptx -> ", out_pptx)
} else {
  warning("[save] rvg/officer 不可用，跳过 pptx 导出")
}

# 5) 输出统计信息
cat("\n=== 网络统计 ===\n")
cat("节点数:", n, "  边数:", nrow(edges), "\n")
cat("边分层: 证据边", sum(edges_seg$edge_class == "Evidence-backed"),
    "| rank 引导边(无证据)", sum(edges_seg$edge_class == "Rank-guidance (no evidence)"), "\n")
cat("\ntop-10 主题（top-20 基因命中，按置信度降序配色）:\n")
print(theme_df %>% select(theme_id, theme_name, confidence, fill_col))
cat("\n节点主题分布:\n")
print(nodes %>% count(theme_id, theme_label, name = "n"))
for (grp in c("Top 5 (Core)", "Top 6-10 (Key)", "Top 11-15", "Other")) {
  sub_g <- nodes %>% filter(rank_group == grp)
  if (nrow(sub_g) > 0) {
    cat(sprintf("%-15s: 基因数=%2d, 平均度数=%.1f, 最大度数=%d\n",
                grp, nrow(sub_g), mean(sub_g$degree), max(sub_g$degree)))
  }
}
