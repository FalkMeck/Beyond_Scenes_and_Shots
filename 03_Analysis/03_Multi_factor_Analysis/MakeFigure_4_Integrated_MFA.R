# ============================================================
# FIGURE MFA 
# ============================================================

# ------------------------------------------------------------
# 1. PACKAGES
# ------------------------------------------------------------

library(ggplot2)
library(factoextra)
library(cluster)
library(dendextend)
library(patchwork)
library(ggrepel)
library(dplyr)

# ============================================================
# 2. LOAD MFA RESULTS
# ============================================================

setwd(".../Analysis")

res_MFA <- readRDS(
  "MovieHINTS_MFA_results.rds"
)


# ============================================================
# 3. ROI LABELS
# ============================================================

roi_labels <- c(
  "L_Amygdala" = "Left Amygdala",
  "L_aSTS" = "Left aSTS",
  "L_FuG" = "Left LOTS",
  "L_PHG" = "Left ColS",
  "L_pMTG" = "Left pMTG",
  "L_pSTG" = "Left pSTG",
  "R_aSTS" = "Right aSTS",
  "R_cIPL" = "Right cIPL",
  "R_ColS" = "Right ColS",
  "R_InfPreCS" = "Right Precent",
  "R_LOC" = "Right LOC",
  "R_LOTS" = "Right LOTS",
  "R_PreCUN" = "Right PCUN",
  "R_pSTS" = "Right pSTS"
)


# ============================================================
# 4. MFA SCORES — DIMENSIONS 1–2
# ============================================================

X_MFA_scores <- res_MFA$ind$coord[, 1:2]

X_MFA_scores <- as.data.frame(
  X_MFA_scores
)


# ============================================================
# 5. DISTANCE MATRIX
# ============================================================

dist_MFA <- dist(
  X_MFA_scores,
  method = "euclidean"
)


# ============================================================
# 6. WARD.D2 HIERARCHICAL CLUSTERING
# ============================================================

hc_MFA <- hclust(
  dist_MFA,
  method = "ward.D2"
)


# ============================================================
# 7. DETERMINE OPTIMAL k
# ============================================================

silhouette_results <- data.frame(
  k = 2:6,
  mean_silhouette = NA_real_
)


for (i in seq_along(silhouette_results$k)) {
  
  k <- silhouette_results$k[i]
  
  clusters_tmp <- cutree(
    hc_MFA,
    k = k
  )
  
  sil_tmp <- silhouette(
    clusters_tmp,
    dist_MFA
  )
  
  silhouette_results$mean_silhouette[i] <-
    mean(
      sil_tmp[, "sil_width"]
    )
}


k_optimal <- silhouette_results$k[
  which.max(
    silhouette_results$mean_silhouette
  )
]


cat(
  "\nOptimal k =",
  k_optimal,
  "\n"
)


# ============================================================
# 8. FINAL CLUSTER ASSIGNMENT
# ============================================================

clusters_MFA <- case_when(
  
  rownames(X_MFA_scores) %in% c(
    "R_LOTS",
    "L_Amygdala",
    "L_PHG"
  ) ~ 1L,
  
  rownames(X_MFA_scores) %in% c(
    "R_PreCUN",
    "L_FuG",
    "R_aSTS"
  ) ~ 2L,
  
  rownames(X_MFA_scores) %in% c(
    "R_cIPL"
  ) ~ 4L,
  
  TRUE ~ 3L
)

names(clusters_MFA) <- rownames(
  X_MFA_scores
)


# ============================================================
# 9. CONSISTENT CLUSTER COLORS
# ============================================================

cluster_colors <- c(
  "1" = "#007C91",
  "2" = "#4C956C",
  "3" = "#D6A84F",
  "4" = "#9B3D55"
)


names(cluster_colors) <- as.character(
  seq_len(k_optimal)
)



# ============================================================
# 10. SILHOUETTE OBJECT
# ============================================================

sil_optimal <- silhouette(
  clusters_MFA,
  dist_MFA
)


# ============================================================
# 11. MFA FACTOR MAP
# ============================================================

mfa_plot_data <- as.data.frame(
  X_MFA_scores
)

mfa_plot_data$ROI <- rownames(
  X_MFA_scores
)

mfa_plot_data$Cluster <- factor(
  clusters_MFA[
    mfa_plot_data$ROI
  ]
)

mfa_plot_data$Label <- roi_labels[
  mfa_plot_data$ROI
]


p_MFA_clusters_readable <- ggplot(
  mfa_plot_data,
  aes(
    x = Dim.1,
    y = Dim.2,
    color = Cluster
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  geom_point(
    size = 3.5
  ) +
  
  geom_text_repel(
    aes(
      label = Label
    ),
    size = 3.2,
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "grey60"
  ) +
  
  scale_color_manual(
    values = cluster_colors,
    breaks = names(cluster_colors)
  ) +
  
  labs(
    title = "MFA factor map — Dimensions 1–2",
   # subtitle = paste(
    #  "Hierarchical clustering: k =",
     # k_optimal
   # ),
    x = "Dimension 1",
    y = "Dimension 2",
    color = "Cluster"
  ) +
  
  theme_minimal(
    base_size = 13
  )


# ============================================================
# 12. DENDROGRAM
# ============================================================

dend_obj <- as.dendrogram(
  hc_MFA
)


# Original leaf order
desired_leaf_order <- c(
  "R_LOTS",
  "L_Amygdala",
  "L_PHG",
  "R_PreCUN",
  "L_FuG",
  "R_aSTS",
  "L_aSTS",
  "L_pSTG",
  "R_ColS",
  "R_InfPreCS",
  "R_pSTS",
  "L_pMTG",
  "R_LOC",
  "R_cIPL"
)


# Rotate using ORIGINAL names
dend_obj <- rotate(
  dend_obj,
  desired_leaf_order
)


# Replace labels AFTER rotation
labels(
  dend_obj
) <- roi_labels[
  labels(dend_obj)
]


# ============================================================
# 13. DENDROGRAM WITH SAME CLUSTER COLORS
# ============================================================

p_dendrogram_readable <- fviz_dend(
  dend_obj,
  k = k_optimal,
  palette = cluster_colors,
  rect = TRUE,
  rect_fill = TRUE,
  rect_border = cluster_colors,
  color_labels_by_k = TRUE,
  show_labels = TRUE,
  cex = 0.55,
  main = "Ward.D2 hierarchical clustering",
  ylab = "Ward.D2 dissimilarity",
  ggtheme = theme_minimal(
    base_size = 12
  )
) +
  
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
    )
  )

p_dendrogram_readable <- p_dendrogram_readable +
  theme(
    plot.margin = margin(10, 20, 25, 20)
  )

# ============================================================
# 14. SILHOUETTE PLOT WITH CORRECT ROI NAMES
# ============================================================

# Convert silhouette object to data frame
sil_df <- as.data.frame(
  sil_optimal
)

# ------------------------------------------------------------
# Recover the ORIGINAL ROI names
# ------------------------------------------------------------

sil_df$ROI <- rownames(
  X_MFA_scores
)

# Readable ROI names
sil_df$Label <- unname(
  roi_labels[sil_df$ROI]
)

# Cluster
sil_df$Cluster <- factor(
  sil_df$cluster,
  levels = seq_len(k_optimal)
)


# ============================================================
# 15. ORDER ROIs AS IN THE DENDROGRAM
# ============================================================

sil_df$ROI <- factor(
  sil_df$ROI,
  levels = desired_leaf_order
)

# Sort according to dendrogram order
sil_df <- sil_df[
  order(sil_df$ROI),
]

# Keep readable labels
sil_df$Label <- factor(
  sil_df$Label,
  levels = roi_labels[
    desired_leaf_order
  ]
)


# ============================================================
# 16. SILHOUETTE PLOT
# ============================================================

p_silhouette_readable <- ggplot(
  sil_df,
  aes(
    x = sil_width,
    y = Label,
    fill = Cluster
  )
) +
  
  geom_col(
    width = 0.75
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  scale_fill_manual(
    values = cluster_colors,
    breaks = names(cluster_colors),
    name = "Cluster"
  ) +
  
  labs(
    title = paste(
      "Silhouette plot —",
      k_optimal,
      "ROI clusters"
    ),
    x = "Silhouette width",
    y = NULL
  ) +
  
  theme_minimal(
    base_size = 13
  ) +
  
  theme(
    axis.text.y = element_text(
      size = 8.5
    ),
    
    axis.text.x = element_text(
      size = 10
    ),
    
    legend.position = "right",
    
    plot.margin = margin(
      10, 10, 10, 10
    )
  )

# ============================================================
# 17. INTEGRATED FIGURE 
# ============================================================

p_integrated_readable <- (
  
  p_MFA_clusters_readable |
    
    (
      p_dendrogram_readable /
        p_silhouette_readable
    )
  
) +
  
  plot_layout(
    widths = c(1.15, 1),
    heights = c(1, 1)
  ) +
  
  plot_annotation(
    
    title =
      "Multivariate structure and hierarchical clustering of ROIs",
    
    subtitle =
      paste(
        "MFA Dimensions 1–2 | Euclidean distance | Ward.D2 |",
        "optimal k =",
        k_optimal
      ),
    
    theme = theme(
      
      plot.title = element_text(
        size = 17,
        face = "bold"
      ),
      
      plot.subtitle = element_text(
        size = 12
      )
    )
  )


# ============================================================
# 18. SAVE
# ============================================================

ggsave(
  "Figure_4_MFA_integrated.tiff",
  p_integrated_readable,
  width = 14,
  height = 10,
  dpi = 300,
  bg = "white"
)


ggsave(
  "Figure_4_MFA_integrated_clustering_readable_ROIs2.png",
  p_integrated_readable,
  width = 14,
  height = 10,
  dpi = 300,
  bg = "white"
)