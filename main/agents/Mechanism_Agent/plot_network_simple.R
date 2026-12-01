#!/usr/bin/env Rscript
# Network visualization (ggplot2 version): input data comes from the standard output of
# run_Mechanism_Agent.py, <output>/Mechanism_Agent (00_evidence evidence graph + 03_final
# directed network, rank-aware fix + narrator two-layer presentation). The node fill color
# logic is identical to scheme_3_top20_heatmap_bar.R; output goes to the
# plot/result/directed_network_rank_aware figures.
# Edges are rendered in two layers: evidence edges (solid, width = PPI score) are the basis
# for mechanism inference; rank_boost guidance edges (dashed light gray, added only to
# maintain top-gene centrality, unsupported by evidence) are kept separate and excluded
# from mechanism attribution.

library(dplyr)
library(ggplot2)
library(jsonlite)

# 1) Read data: network edge table + evidence graph + ranking table + theme-gene pairs
#    Usage: Rscript plot_network_simple.R <dataset root dir> (containing Mechanism_Agent/
#    and GenePrioritizer_Agent/ subdirs, i.e. the --output_name of run_pipeline.py);
#    defaults to out/new
base_dir <- if (length(commandArgs(trailingOnly = TRUE)) >= 1) {
  commandArgs(trailingOnly = TRUE)[1]
} else {
  "out/new"
}
mech_dir <- file.path(base_dir, "Mechanism_Agent")  # standard output of run_Mechanism_Agent.py
data_dir <- file.path(base_dir, "plot", "data")   # reads gene_id_mapping.csv
out_dir  <- file.path(base_dir, "plot", "result")  # output figures

edges <- read.delim(file.path(mech_dir, "03_final/directed_network.tsv"),
                    stringsAsFactors = FALSE)
ev <- fromJSON(file.path(mech_dir, "00_evidence/evidence_graph.json"))
# Ranking table: prefer the new numbered layout 5_Gene_Rank, fall back to the old 3_Gene_Rank
# (same as resolve_input on the agent side)
rank_csv <- file.path(base_dir, "GenePrioritizer_Agent/5_Gene_Rank/stage2_final_ranking.csv")
if (!file.exists(rank_csv)) rank_csv <- file.path(base_dir, "GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv")
rank_info <- read.csv(rank_csv, stringsAsFactors = FALSE)
rank_map <- setNames(rank_info$rank, rank_info$gene_id)

# PPI score table: edges from evidence_graph.json (gene_a/gene_b are unordered gene pairs;
# the same pair may have multiple evidence edges, take the max ppi_score)
ev_edges <- as.data.frame(ev$edges) %>%
  filter(!is.na(ppi_score)) %>%
  mutate(key = paste(pmin(gene_a, gene_b), pmax(gene_a, gene_b), sep = "|")) %>%
  group_by(key) %>%
  summarise(ppi_score = max(ppi_score), .groups = "drop")

# 2) Node table: display labels come from display_id in gene_id_mapping.csv; genes missing
#    from the file or without a mapping keep the raw gene_id (this table is auxiliary plotting
#    data, not part of the standard pipeline output)
id_map_csv <- file.path(data_dir, "gene_id_mapping.csv")
label_map <- if (file.exists(id_map_csv)) {
  id_map <- read.csv(id_map_csv, stringsAsFactors = FALSE)
  setNames(id_map$display_id, id_map$gene_id)
} else {
  message("[skip] gene_id_mapping.csv not found, node labels fall back to gene_id: ", id_map_csv)
  character(0)
}
nodes <- ev$nodes %>% select(gene_id) %>% as.data.frame() %>%
  mutate(label = unname(label_map[gene_id]),
         label = ifelse(is.na(label) | !nzchar(label), gene_id, label))
deg <- bind_rows(edges %>% select(gene_id = source),
                 edges %>% select(gene_id = target)) %>%
  count(gene_id, name = "degree")
nodes <- nodes %>% left_join(deg, by = "gene_id") %>% mutate(degree = coalesce(degree, 0L))

# ---- Theme color logic (identical to scheme_3_top20_heatmap_bar.R) ----
# Gene fill color logic:
# 1. First find all themes containing the top-20 genes;
# 2. Among these themes, pick the top-10 by confidence (highest first);
# 3. The top-10 themes take the first 10 colors of THEME20 in order (highest confidence gets color 1);
# 4. If a gene belongs to multiple top-10 themes, use the color of the highest-confidence theme;
# 5. Genes not in any top-10 theme use gray-blue #8b93a1.
THEME20 <- c("#89CAE7", "#88D19B", "#AFBBFF", "#FFA8B9", "#ECB95F",
             "#D5B2FE", "#FFA15E", "#7CD0BE", "#FF9BC8", "#DDBB9B",
             "#BAE4F1", "#C1E6C5", "#D3DBFF", "#F6D5D9", "#F0DBA5",
             "#E6D7F8", "#FCD6BA", "#BAE6DC", "#FFCDE9", "#EBDACA")
OUT_COL <- "#8b93a1"   # genes not in any top-10 theme (consistent with scheme_3)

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
theme_df <- theme_df[order(-theme_df$confidence, theme_df$rank), ]  # sort by confidence descending

# Expanded theme -> gene mapping
all_gene_map <- do.call(rbind, lapply(seq_len(nrow(theme_df)), function(i) {
  data.frame(
    gene_id = strsplit(theme_df$genes[i], "\\s+")[[1]],
    theme_rank = theme_df$rank[i],
    confidence = theme_df$confidence[i],
    stringsAsFactors = FALSE
  )
}))

# 1+2. Keep only themes containing top-20 genes, then take the top-10 by confidence
top20_genes <- rank_info$gene_id[rank_info$rank <= 20]
hit_theme_ranks <- sort(unique(all_gene_map$theme_rank[all_gene_map$gene_id %in% top20_genes]))
theme_df <- theme_df[theme_df$rank %in% hit_theme_ranks, ]          # already confidence-descending
theme_df <- head(theme_df, 10)
# 3. Top-10 themes take the first 10 THEME20 colors in confidence order
theme_df$fill_col <- THEME20[seq_len(nrow(theme_df))]

theme_gene_map <- all_gene_map[all_gene_map$theme_rank %in% theme_df$rank, ]
theme_gene_map$fill_col <- theme_df$fill_col[match(theme_gene_map$theme_rank, theme_df$rank)]
# 4. When a gene appears in multiple top-10 themes, keep the highest-confidence theme
# (ties broken by the smaller theme rank)
theme_gene_map <- theme_gene_map[order(
  theme_gene_map$gene_id,
  -theme_gene_map$confidence,
  theme_gene_map$theme_rank
), ]
theme_gene_map <- theme_gene_map[!duplicated(theme_gene_map$gene_id), ]
theme_gene_map$theme_id <- theme_df$theme_id[match(theme_gene_map$theme_rank, theme_df$rank)]
theme_gene_map$theme_name <- theme_df$theme_name[match(theme_gene_map$theme_rank, theme_df$rank)]

# Node theme coloring: genes hitting a top-10 theme use its color, others uniformly gray-blue
# (same as scheme_3's "Others")
nodes <- nodes %>%
  left_join(theme_gene_map %>% select(gene_id, theme_id, theme_name, fill_col),
            by = "gene_id") %>%
  mutate(theme_fill = ifelse(is.na(fill_col), OUT_COL, fill_col),
         theme_label = ifelse(is.na(theme_id), "Others (outside top-10 themes)",
                              paste0(theme_id, ": ", theme_name)),
         theme_id = ifelse(is.na(theme_id), "(others)", theme_id))

# Rank grouping (only for console statistics output, not used in plotting)
nodes <- nodes %>%
  mutate(rank = unname(rank_map[gene_id]),
         rank_group = case_when(is.na(rank) ~ "Other",
                                rank <= 5 ~ "Top 5 (Core)",
                                rank <= 10 ~ "Top 6-10 (Key)",
                                rank <= 15 ~ "Top 11-15",
                                TRUE ~ "Other"))

# ---- Force-directed layout (matrix-vectorized repulsion + per-edge springs + centripetal
# force, same as plot_network.R) ----
set.seed(42)
gene_ids <- nodes$gene_id
n <- length(gene_ids)
idx <- setNames(seq_len(n), gene_ids)
ang0 <- seq(0, 2 * pi, length.out = n + 1)[-(n + 1)]
px <- cos(ang0) * n; py <- sin(ang0) * n
e0 <- idx[edges$source]; e1 <- idx[edges$target]
k_rep <- 300; k_spring <- 0.2; rest <- 20   # repulsion/spring coefficients and edge rest length
k_grav <- 0.05                               # centripetal force: pulls free nodes toward the network center
max_step <- 1.6                              # per-iteration displacement cap (prevents divergence)
for (it in 1:600) {
  dx <- outer(px, px, "-"); dy <- outer(py, py, "-")
  d <- sqrt(dx * dx + dy * dy); diag(d) <- Inf
  fr <- k_rep / (d * d)
  fx <- rowSums(dx / d * fr); fy <- rowSums(dy / d * fr)
  fx <- fx - k_grav * (px - mean(px)); fy <- fy - k_grav * (py - mean(py))
  for (k in seq_along(e0)) {                 # edge springs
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
# Global centering and scaling: compress the node cloud to the canvas center, structure unchanged
span <- max(max(abs(pos$x)) / 1.0, max(abs(pos$y)) / 0.72)
pos$x <- pos$x / span; pos$y <- pos$y / span
# Radial label placement (small graphs label everything without overlap: place labels outside
# nodes along the direction relative to the centroid)
pos <- pos %>%
  mutate(ang = atan2(y, x),
         hjust = ifelse(cos(ang) > 0.35, -0.25, ifelse(cos(ang) < -0.35, 1.25, 0.5)),
         vjust = ifelse(abs(cos(ang)) > 0.35, 0.5, ifelse(sin(ang) > 0, -1.2, 1.8)))
nodes <- nodes %>% left_join(pos, by = "gene_id")

# Adaptive labels: with few nodes (<=30) label all; on large graphs label only the top-12 hubs by degree
hub_labels <- if (n <= 30) nodes else
  nodes %>% arrange(desc(degree), gene_id) %>% slice_head(n = 12)

# Edge segments shrunk at both ends + three edge classes (activate / phosphorylate /
# undirected); scaled proportionally with the layout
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
  left_join(ev_edges, by = "key") %>%   # PPI score mapped to line width
  select(-key) %>%
  # Edge layering: rank_boost synthetic edges tagged separately (mechanism inference relies
  # only on evidence edges)
  mutate(edge_class = ifelse(grepl("rank_boost", evidence_types, fixed = TRUE),
                             "Rank-guidance (no evidence)", "Evidence-backed"))

# 3) Plot: node color = gene theme (coloring logic same as scheme_3_top20_heatmap_bar.R),
#    size = degree, line width = PPI score (ppi_score from evidence_graph.json)
theme_tab <- nodes %>% distinct(theme_id, theme_fill, theme_label) %>%
  mutate(ord = match(theme_id, theme_df$theme_id)) %>%
  arrange(is.na(ord), ord) %>%
  select(-ord)
theme_pal <- setNames(theme_tab$theme_fill, theme_tab$theme_id)
theme_labs <- setNames(theme_tab$theme_label, theme_tab$theme_id)

# PPI score range; linewidth limits are fixed to this interval so width differences are visible
ppi_lim <- range(edges_seg$ppi_score, na.rm = TRUE)
# Edges without PPI evidence (a few directed edges only) are drawn with the thinnest width
# at the minimum PPI score
edges_seg$ppi_score[is.na(edges_seg$ppi_score)] <- ppi_lim[1]

p <- ggplot() +
  # rank_boost guidance edges drawn at the bottom layer: dashed light gray, fixed thin width
  # (no PPI evidence, not mapped to width)
  geom_segment(data = subset(edges_seg, edge_class == "Rank-guidance (no evidence)"),
               aes(x = x0s, y = y0s, xend = x1s, yend = y1s,
                   linetype = edge_class),
               color = "#b9c0ca", linewidth = 0.35) +
  # Evidence edges (undirected associations): solid, width mapped to PPI score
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
  # Gene node color legend is not shown in the plot (guide = "none");
  # scale_fill_manual is still required for the theme_id -> theme color mapping
  scale_fill_manual(values = theme_pal, labels = theme_labs, name = "Theme",
                    guide = "none") +
  # Edge-type legend: evidence edges (solid) vs rank guidance edges (dashed, no evidence)
  scale_linetype_manual(values = c("Evidence-backed" = "solid",
                                   "Rank-guidance (no evidence)" = "11"),
                        name = "Edge type") +
  scale_size_continuous(range = c(1.5, 7), name = "Degree") +
  # Line width maps to the PPI score; edges without PPI evidence are filled with the minimum
  # score (thinnest); legend line color overridden to grey70 to match the undirected edges
  scale_linewidth_continuous(range = c(0.25, 1.3), limits = ppi_lim,
                             name = "PPI score",
                             guide = guide_legend(override.aes = list(color = "grey70"))) +
  coord_fixed(xlim = c(-1.15, 1.15), ylim = c(-1.15 * 10 / 14, 1.15 * 10 / 14)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        panel.border = element_blank(),   # remove the plot area border
        panel.grid = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())

# 4) Save figures: png (bitmap) + svg (vector, when svglite is available) + pptx (rvg vector,
#    editable in PowerPoint)
# Output to directed_network_rank_aware figures under plot/result/ (data from plot/data/test_mechanism)
out_png  <- file.path(out_dir, "directed_network_rank_aware.png")
out_svg  <- file.path(out_dir, "directed_network_rank_aware.svg")
out_pptx <- file.path(out_dir, "directed_network_rank_aware.pptx")
ggsave(out_png, p, width = 14, height = 10, dpi = 300, bg = "white")
message("[save] png  -> ", out_png)

# svg vector figure (ggplot2's svg device is provided by svglite; skipped if not installed,
# no network install)
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(out_svg, p, width = 14, height = 10, bg = "white")
  message("[save] svg  -> ", out_svg)
} else {
  message("[skip] svglite not installed, skipping svg export")
}

if (requireNamespace("rvg", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  ppt <- officer::read_pptx()
  ppt <- officer::add_slide(ppt, layout = "Title and Content", master = "Office Theme")
  ppt <- officer::ph_with(ppt, rvg::dml(ggobj = p),
                          location = officer::ph_location_fullsize())
  print(ppt, target = out_pptx)
  message("[save] pptx -> ", out_pptx)
} else {
  warning("[save] rvg/officer unavailable, skipping pptx export")
}

# 5) Print statistics
cat("\n=== Network statistics ===\n")
cat("Nodes:", n, "  Edges:", nrow(edges), "\n")
cat("Edge classes: evidence-backed", sum(edges_seg$edge_class == "Evidence-backed"),
    "| rank guidance (no evidence)", sum(edges_seg$edge_class == "Rank-guidance (no evidence)"), "\n")
cat("\nTop-10 themes (hit by top-20 genes, colored by confidence descending):\n")
print(theme_df %>% select(theme_id, theme_name, confidence, fill_col))
cat("\nNode theme distribution:\n")
print(nodes %>% count(theme_id, theme_label, name = "n"))
for (grp in c("Top 5 (Core)", "Top 6-10 (Key)", "Top 11-15", "Other")) {
  sub_g <- nodes %>% filter(rank_group == grp)
  if (nrow(sub_g) > 0) {
    cat(sprintf("%-15s: n_genes=%2d, mean_degree=%.1f, max_degree=%d\n",
                grp, nrow(sub_g), mean(sub_g$degree), max(sub_g$degree)))
  }
}
