# ============================================================
# MOVIE-HINTS
# MULTIVARIATE FACTOR ANALYSIS (MFA)
# ============================================================


# ------------------------------------------------------------
# 1. PACKAGES
# ------------------------------------------------------------


library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(openxlsx)
library(cluster)
library(patchwork)


# ------------------------------------------------------------
# 2. WORKING DIRECTORY
# ------------------------------------------------------------

setwd(".../Data/_MFA_and_Clustering")


# ------------------------------------------------------------
# 3. READ EXCEL FILES
# ------------------------------------------------------------

df_beta <- read_excel("Boot_summary_PMbeta_all_EMM.xlsx")

df_F <- read_excel("Boot_summary_FValues_all_EMM.xlsx")

df_diff <- read_excel("Boot_summary_Diff_all_EMM.xlsx")


# ------------------------------------------------------------
# 4. STANDARDIZE COLUMN NAMES
# ------------------------------------------------------------

df_beta <- df_beta %>%
  rename(
    ROI = ROI,
    feature = Condition,
    mean = mean,
    p_FDR = p_value_FDR
  )

df_F <- df_F %>%
  rename(
    ROI = ROI,
    feature = Condition,
    mean = mean,
    p_FDR = p_value_FDR
  )

df_diff <- df_diff %>%
  rename(
    ROI = ROI,
    feature = Condition,
    mean = mean,
    p_FDR = p_value_FDR
  )


# ------------------------------------------------------------
# 5. DEFINE ROI ORDER
# ------------------------------------------------------------

ROI_order <- c(
  "L_Amygdala",
  "L_aSTS",
  "L_FuG",
  "L_PHG",
  "L_pMTG",
  "L_pSTG",
  "R_aSTS",
  "R_cIPL",
  "R_ColS",
  "R_InfPreCS",
  "R_LOC",
  "R_LOTS",
  "R_PreCUN",
  "R_pSTS"
)


# ------------------------------------------------------------
# 6. DEFINE FEATURE ORDER
# ------------------------------------------------------------

feature_order <- c(
  "luminance",
  "motion_energy",
  "relu3_1",
  "fc6",
  "characterChanges",
  "face_ratio",
  "arousal_mean",
  "word_count"
)


# ------------------------------------------------------------
# 7. CHECK DATA
# ------------------------------------------------------------

cat("\n============================================\n")
cat("CHECKING ROIs AND FEATURES\n")
cat("============================================\n\n")


cat("Missing ROIs in beta:\n")
print(
  setdiff(
    ROI_order,
    unique(df_beta$ROI)
  )
)

cat("\nMissing ROIs in F:\n")
print(
  setdiff(
    ROI_order,
    unique(df_F$ROI)
  )
)

cat("\nMissing ROIs in Delta:\n")
print(
  setdiff(
    ROI_order,
    unique(df_diff$ROI)
  )
)


cat("\nMissing features in beta:\n")
print(
  setdiff(
    feature_order,
    unique(df_beta$feature)
  )
)

cat("\nMissing features in F:\n")
print(
  setdiff(
    feature_order,
    unique(df_F$feature)
  )
)

cat("\nMissing features in Delta:\n")
print(
  setdiff(
    feature_order,
    unique(df_diff$feature)
  )
)


# ------------------------------------------------------------
# 8. CREATE ROI × FEATURE MATRIX
# ------------------------------------------------------------

make_matrix <- function(df) {
  
  X <- df %>%
    select(
      ROI,
      feature,
      mean
    ) %>%
    filter(
      ROI %in% ROI_order,
      feature %in% feature_order
    ) %>%
    mutate(
      ROI = factor(
        ROI,
        levels = ROI_order
      ),
      feature = factor(
        feature,
        levels = feature_order
      )
    ) %>%
    arrange(
      ROI,
      feature
    ) %>%
    pivot_wider(
      names_from = feature,
      values_from = mean
    ) %>%
    as.data.frame()
  
  rownames(X) <- X$ROI
  
  X$ROI <- NULL
  
  return(X)
}


# ------------------------------------------------------------
# 9. CREATE THE THREE MATRICES
# ------------------------------------------------------------

X_beta <- make_matrix(df_beta)

X_F <- make_matrix(df_F)

X_diff <- make_matrix(df_diff)


# ------------------------------------------------------------
# 10. CHECK DIMENSIONS
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MATRIX DIMENSIONS\n")
cat("============================================\n\n")

cat("betaPM:\n")
print(dim(X_beta))

cat("\nlog(F):\n")
print(dim(X_F))

cat("\nDelta:\n")
print(dim(X_diff))


# ------------------------------------------------------------
# 11. CHECK ORDERING
# ------------------------------------------------------------

stopifnot(
  identical(
    rownames(X_beta),
    rownames(X_F)
  )
)

stopifnot(
  identical(
    rownames(X_beta),
    rownames(X_diff)
  )
)

stopifnot(
  identical(
    colnames(X_beta),
    colnames(X_F)
  )
)

stopifnot(
  identical(
    colnames(X_beta),
    colnames(X_diff)
  )
)


# ------------------------------------------------------------
# 12. CHECK MISSING VALUES
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MISSING VALUES\n")
cat("============================================\n\n")

cat(
  "betaPM:",
  sum(is.na(X_beta)),
  "\n"
)

cat(
  "log(F):",
  sum(is.na(X_F)),
  "\n"
)

cat(
  "Delta:",
  sum(is.na(X_diff)),
  "\n"
)


if (
  anyNA(X_beta) ||
  anyNA(X_F) ||
  anyNA(X_diff)
) {
  
  stop(
    "Missing values detected. Check the input Excel files."
  )
}


# ============================================================
# 13. PREPARE DATA FOR MFA
# ============================================================

# ------------------------------------------------------------
# Rename variables to identify their block
# ------------------------------------------------------------

colnames(X_beta) <- paste0(
  "B_",
  feature_order
)

colnames(X_F) <- paste0(
  "F_",
  feature_order
)

colnames(X_diff) <- paste0(
  "D_",
  feature_order
)


# ------------------------------------------------------------
# Combine blocks
# ------------------------------------------------------------

X_MFA <- cbind(
  X_beta,
  X_F,
  X_diff
)


# ------------------------------------------------------------
# Add ROI names as row names
# ------------------------------------------------------------

rownames(X_MFA) <- ROI_order


# ------------------------------------------------------------
# Check final matrix
# ------------------------------------------------------------

cat("\n============================================\n")
cat("FINAL MFA MATRIX\n")
cat("============================================\n\n")

print(
  dim(X_MFA)
)

print(
  head(X_MFA)
)

# ============================================================
# 14. RUN MFA
# ============================================================

res_MFA <- MFA(
  
  X_MFA,
  
  group = c(
    8,
    8,
    8
  ),
  
  type = c(
    "s",
    "s",
    "s"
  ),
  
  name.group = c(
    "betaPM",
    "Model improvement",
    "Scene-Shot change"
  ),
  
  graph = FALSE
)


# ============================================================
# 15. EIGENVALUES / DIMENSIONS
# ============================================================

eig <- as.data.frame(res_MFA$eig)

eig$Dimension <- rownames(eig)

eig <- eig %>%
  select(
    Dimension,
    everything()
  )

cat("\n============================================\n")
cat("EIGENVALUES\n")
cat("============================================\n\n")

print(
  eig %>%
    mutate(
      across(
        where(is.numeric),
        ~ round(.x, 3)
      )
    )
)

# ------------------------------------------------------------
# Save eigenvalues
# ------------------------------------------------------------

write.xlsx(
  eig,
  "MFA_eigenvalues.xlsx",
  overwrite = TRUE
)


# ============================================================
# 16. SCREE PLOT
# ============================================================

p_scree <- fviz_screeplot(
  res_MFA,
  addlabels = TRUE,
  ylim = c(
    0,
    max(res_MFA$eig[, 2]) * 1.15
  )
) +
  labs(
    title = "MFA eigenvalues",
    x = "Dimension",
    y = "Percentage of explained variance"
  ) +
  theme_minimal(
    base_size = 13
  )


print(p_scree)


ggsave(
  "MFA_screeplot.png",
  p_scree,
  width = 9,
  height = 6,
  dpi = 300
)


# ============================================================
# 17. ROI COORDINATES
# ============================================================

ind_coord <- as.data.frame(
  res_MFA$ind$coord
)

ind_coord$ROI <- rownames(
  ind_coord
)


# ------------------------------------------------------------
# Print first dimensions
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ROI COORDINATES\n")
cat("============================================\n\n")

print(
  ind_coord %>%
    mutate(
      across(
        where(is.numeric),
        ~ round(.x, 3)
      )
    )
)


# ============================================================
# 18. ROI FACTOR MAP
# ============================================================

p_ind <- fviz_mfa_ind(
  res_MFA,
  repel = TRUE
) +
  labs(
    title = "MFA: ROI factor map"
  ) +
  theme_minimal(
    base_size = 13
  )


print(p_ind)


ggsave(
  "MFA_ROI_factor_map.png",
  p_ind,
  width = 10,
  height = 8,
  dpi = 300
)


# ============================================================
# 19. GROUP / BLOCK CONTRIBUTIONS
# ============================================================

group_coord <- as.data.frame(
  res_MFA$group$coord
)

group_coord$Block <- rownames(
  group_coord
)


group_contrib <- as.data.frame(
  res_MFA$group$contrib
)

group_contrib$Block <- rownames(
  group_contrib
)


cat("\n============================================\n")
cat("BLOCK CONTRIBUTIONS\n")
cat("============================================\n\n")

print(
  group_contrib %>%
    mutate(
      across(
        where(is.numeric),
        ~ round(.x, 3)
      )
    )
)

# ------------------------------------------------------------
# Save group contributions
# ------------------------------------------------------------

write.xlsx(
  group_contrib,
  "MFA_block_contributions.xlsx",
  overwrite = TRUE
)


# ============================================================
# 20. PLOT BLOCK CONTRIBUTIONS
# ============================================================

group_contrib_long <- group_contrib %>%
  pivot_longer(
    cols = -Block,
    names_to = "Dimension",
    values_to = "Contribution"
  )


p_group <- ggplot(
  group_contrib_long,
  aes(
    x = Block,
    y = Contribution
  )
) +
  
  geom_col() +
  
  facet_wrap(
    ~ Dimension,
    nrow = 1
  ) +
  
  labs(
    title = "Contribution of each analysis block",
    x = NULL,
    y = "Contribution (%)"
  ) +
  
  theme_minimal(
    base_size = 12
  ) +
  
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )


print(p_group)


ggsave(
  "MFA_block_contributions.png",
  p_group,
  width = 12,
  height = 5,
  dpi = 300
)


# ============================================================
# 21. VARIABLE COORDINATES
# ============================================================

var_coord <- as.data.frame(
  res_MFA$quanti.var$coord
)

var_coord$Variable <- rownames(
  var_coord
)


# ============================================================
# 22. VARIABLE CONTRIBUTIONS
# ============================================================

var_contrib <- as.data.frame(
  res_MFA$quanti.var$contrib
)

var_contrib$Variable <- rownames(
  var_contrib
)


# ------------------------------------------------------------
# Add block and feature information
# ------------------------------------------------------------

var_contrib <- var_contrib %>%
  
  mutate(
    
    Block = case_when(
      
      grepl(
        "^B_",
        Variable
      ) ~ "betaPM",
      
      grepl(
        "^F_",
        Variable
      ) ~ "Model improvement",
      
      grepl(
        "^D_",
        Variable
      ) ~ "Scene-Shot change",
      
      TRUE ~ NA_character_
    ),
    
    feature = Variable %>%
      sub(
        "^B_",
        "",
        .
      ) %>%
      sub(
        "^F_",
        "",
        .
      ) %>%
      sub(
        "^D_",
        "",
        .
      )
  )


# ============================================================
# 23. VARIABLE CORRELATIONS WITH DIMENSIONS
# ============================================================

var_cor <- as.data.frame(
  res_MFA$quanti.var$coord
)

var_cor$Variable <- rownames(
  var_cor
)

var_cor <- var_cor %>%
  
  mutate(
    
    Block = case_when(
      
      grepl(
        "^B_",
        Variable
      ) ~ "betaPM",
      
      grepl(
        "^F_",
        Variable
      ) ~ "Model improvement",
      
      grepl(
        "^D_",
        Variable
      ) ~ "Scene-Shot change",
      
      TRUE ~ NA_character_
    ),
    
    feature = Variable %>%
      sub(
        "^B_",
        "",
        .
      ) %>%
      sub(
        "^F_",
        "",
        .
      ) %>%
      sub(
        "^D_",
        "",
        .
      )
  )


# ============================================================
# 24. TOP VARIABLES FOR EACH DIMENSION
# ============================================================

get_top_variables <- function(
    contrib_table,
    dimension,
    n = 10
) {
  
  dim_name <- paste0(
    "Dim.",
    dimension
  )
  
  contrib_table %>%
    
    select(
      Variable,
      Block,
      feature,
      all_of(dim_name)
    ) %>%
    
    arrange(
      desc(
        .data[[dim_name]]
      )
    ) %>%
    
    slice_head(
      n = n
    )
}


# ------------------------------------------------------------
# Dimension 1
# ------------------------------------------------------------

top_Dim1 <- get_top_variables(
  var_contrib,
  1,
  10
)


# ------------------------------------------------------------
# Dimension 2
# ------------------------------------------------------------

top_Dim2 <- get_top_variables(
  var_contrib,
  2,
  10
)


# ------------------------------------------------------------
# Dimension 3
# ------------------------------------------------------------

top_Dim3 <- get_top_variables(
  var_contrib,
  3,
  10
)


# ------------------------------------------------------------
# Dimension 4
# ------------------------------------------------------------

top_Dim4 <- get_top_variables(
  var_contrib,
  4,
  10
)


# ============================================================
# 25. SAVE VARIABLE CONTRIBUTIONS
# ============================================================

write.xlsx(
  var_contrib,
  "MFA_variable_contributions.xlsx",
  overwrite = TRUE
)


write.xlsx(
  var_cor,
  "MFA_variable_coordinates.xlsx",
  overwrite = TRUE
)


# ============================================================
# 26. VARIABLE FACTOR MAP — DIMENSIONS 1 AND 2
# ============================================================

p_var12 <- fviz_mfa_var(
  res_MFA,
  repel = FALSE
) +
  
  labs(
    title = "MFA: variable map"
  ) +
  
  theme_minimal(
    base_size = 12
  )


print(p_var12)


ggsave(
  "MFA_variable_map.png",
  p_var12,
  width = 12,
  height = 9,
  dpi = 300
)



# ============================================================
# 27. CONTRIBUTION PLOT — DIMENSION 1
# ============================================================

p_contrib1 <- fviz_contrib(
  res_MFA,
  choice = "quanti.var",
  axes = 1,
  top = 15
) +
  
  labs(
    title = "Variables contributing to Dimension 1"
  )


print(p_contrib1)


ggsave(
  "MFA_contributions_Dim1.png",
  p_contrib1,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 28. CONTRIBUTION PLOT — DIMENSION 2
# ============================================================

p_contrib2 <- fviz_contrib(
  res_MFA,
  choice = "quanti.var",
  axes = 2,
  top = 15
) +
  
  labs(
    title = "Variables contributing to Dimension 2"
  )


print(p_contrib2)


ggsave(
  "MFA_contributions_Dim2.png",
  p_contrib2,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 29. CONTRIBUTION PLOT — DIMENSION 3
# ============================================================

p_contrib3 <- fviz_contrib(
  res_MFA,
  choice = "quanti.var",
  axes = 3,
  top = 15
) +
  
  labs(
    title = "Variables contributing to Dimension 3"
  )


print(p_contrib3)


ggsave(
  "MFA_contributions_Dim3.png",
  p_contrib3,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 30. CONTRIBUTION PLOT — DIMENSION 4
# ============================================================

p_contrib4 <- fviz_contrib(
  res_MFA,
  choice = "quanti.var",
  axes = 4,
  top = 15
) +
  
  labs(
    title = "Variables contributing to Dimension 4"
  )


print(p_contrib4)


ggsave(
  "MFA_contributions_Dim4.png",
  p_contrib4,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 31. AUTOMATIC INTERPRETATION OF DIMENSIONS
# ============================================================

interpret_dimension <- function(
    coord_table,
    dimension,
    n = 6
) {
  
  dim_name <- paste0(
    "Dim.",
    dimension
  )
  
  tmp <- coord_table %>%
    
    select(
      Variable,
      Block,
      feature,
      all_of(dim_name)
    ) %>%
    
    rename(
      Coordinate = all_of(dim_name)
    )
  
  
  positive <- tmp %>%
    
    arrange(
      desc(Coordinate)
    ) %>%
    
    slice_head(
      n = n
    )
  
  
  negative <- tmp %>%
    
    arrange(
      Coordinate
    ) %>%
    
    slice_head(
      n = n
    )
  
  
  list(
    positive = positive,
    negative = negative
  )
}


# ------------------------------------------------------------
# Dimension 1
# ------------------------------------------------------------

interpret_Dim1 <- interpret_dimension(
  var_cor,
  1
)


# ------------------------------------------------------------
# Dimension 2
# ------------------------------------------------------------

interpret_Dim2 <- interpret_dimension(
  var_cor,
  2
)


# ------------------------------------------------------------
# Dimension 3
# ------------------------------------------------------------

interpret_Dim3 <- interpret_dimension(
  var_cor,
  3
)


# ------------------------------------------------------------
# Dimension 4
# ------------------------------------------------------------

interpret_Dim4 <- interpret_dimension(
  var_cor,
  4
)



# ============================================================
# 32. SAVE INTERPRETATION TABLES
# ============================================================

write.xlsx(
  interpret_Dim1$positive,
  "MFA_Dim1_positive_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim1$negative,
  "MFA_Dim1_negative_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim2$positive,
  "MFA_Dim2_positive_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim2$negative,
  "MFA_Dim2_negative_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim3$positive,
  "MFA_Dim3_positive_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim3$negative,
  "MFA_Dim3_negative_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim4$positive,
  "MFA_Dim4_positive_variables.xlsx",
  overwrite = TRUE
)

write.xlsx(
  interpret_Dim4$negative,
  "MFA_Dim4_negative_variables.xlsx",
  overwrite = TRUE
)

# ============================================================
# 33. HIERARCHICAL CLUSTERING USING MFA SCORES
# ============================================================

# ============================================================
# 33.1 SELECT MFA DIMENSIONS FOR CLUSTERING
# ============================================================

n_dim_cluster <- 2


X_MFA_scores <- res_MFA$ind$coord[
  ,
  1:n_dim_cluster,
  drop = FALSE
]


cat("\n============================================\n")
cat("MFA SCORES USED FOR CLUSTERING\n")
cat("============================================\n\n")


print(
  X_MFA_scores %>%
    as.data.frame() %>%
    mutate(
      ROI = rownames(X_MFA_scores)
    ) %>%
    select(
      ROI,
      everything()
    ) %>%
    mutate(
      across(
        where(is.numeric),
        ~ round(.x, 3)
      )
    )
)


# ============================================================
# 33.2 EUCLIDEAN DISTANCE
# ============================================================

dist_MFA <- dist(
  X_MFA_scores,
  method = "euclidean"
)


# ============================================================
# 33.3 WARD.D2 HIERARCHICAL CLUSTERING
# ============================================================

hc_MFA <- hclust(
  dist_MFA,
  method = "ward.D2"
)


# ============================================================
# 33.4 SILHOUETTE ANALYSIS
# ============================================================

k_values <- 2:6


silhouette_results <- data.frame(
  k = k_values,
  mean_silhouette = NA_real_
)


for (i in seq_along(k_values)) {
  
  k <- k_values[i]
  
  
  clusters <- cutree(
    hc_MFA,
    k = k
  )
  
  
  sil <- silhouette(
    clusters,
    dist_MFA
  )
  
  
  silhouette_results$mean_silhouette[i] <-
    mean(
      sil[, "sil_width"]
    )
}


cat("\n============================================\n")
cat("SILHOUETTE ANALYSIS\n")
cat("============================================\n\n")


print(
  silhouette_results %>%
    mutate(
      mean_silhouette = round(
        mean_silhouette,
        3
      )
    )
)


# ------------------------------------------------------------
# Select optimal k
# ------------------------------------------------------------

k_optimal <- silhouette_results$k[
  which.max(
    silhouette_results$mean_silhouette
  )
]


silhouette_max <- max(
  silhouette_results$mean_silhouette
)


cat(
  "\nOptimal number of clusters according to mean silhouette:",
  k_optimal,
  "\n"
)


cat(
  "Maximum mean silhouette width:",
  round(
    silhouette_max,
    3
  ),
  "\n"
)


# ============================================================
# 33.5 SILHOUETTE ANALYSIS PLOT
# ============================================================

p_silhouette_selection <- ggplot(
  silhouette_results,
  aes(
    x = k,
    y = mean_silhouette
  )
) +
  
  geom_line() +
  
  geom_point(
    size = 3
  ) +
  
  geom_point(
    data = silhouette_results %>%
      filter(
        k == k_optimal
      ),
    size = 5
  ) +
  
  scale_x_continuous(
    breaks = k_values
  ) +
  
  labs(
    title = "Silhouette analysis",
    subtitle = paste(
      "Selected solution: k =",
      k_optimal
    ),
    x = "Number of clusters (k)",
    y = "Mean silhouette width"
  ) +
  
  theme_minimal(
    base_size = 13
  )


print(
  p_silhouette_selection
)


ggsave(
  "MFA_silhouette_analysis.png",
  p_silhouette_selection,
  width = 8,
  height = 6,
  dpi = 300
)


# ============================================================
# 33.6 FINAL ROI CLUSTER ASSIGNMENT
# ============================================================

clusters_MFA <- case_when(
  rownames(X_MFA_scores) %in% c("R_LOTS", "L_Amygdala", "L_PHG") ~ 1L,
  rownames(X_MFA_scores) %in% c("R_PreCUN", "L_FuG", "R_aSTS") ~ 2L,
  rownames(X_MFA_scores) %in% c("R_cIPL") ~ 4L,
  TRUE ~ 3L
)
names(clusters_MFA) <- rownames(X_MFA_scores)

ROI_clusters <- data.frame(
  ROI = names(clusters_MFA),
  Cluster = clusters_MFA
) %>%
  arrange(Cluster, ROI)

cat("\n============================================\n")
cat("FINAL ROI CLUSTER ASSIGNMENT\n")
cat("============================================\n\n")
print(ROI_clusters)

# Guardar asignación
write.xlsx(
  ROI_clusters,
  "MFA_ROI_clusters.xlsx",
  overwrite = TRUE
)


# ============================================================
# 33.7 DEFINE CONSISTENT CLUSTER COLORS
# ============================================================


cluster_colors <- hcl.colors(
  k_optimal,
  palette = "Vik"
)


names(
  cluster_colors
) <- as.character(
  seq_len(k_optimal)
)


# ============================================================
# 33.8 SILHOUETTE VALUES FOR THE SELECTED SOLUTION
# ============================================================

sil_optimal <- silhouette(
  clusters_MFA,
  dist_MFA
)


silhouette_ROI <- data.frame(
  ROI = rownames(X_MFA_scores),
  Cluster = sil_optimal[, "cluster"],
  Neighboring_cluster = sil_optimal[, "neighbor"],
  Silhouette_width = sil_optimal[, "sil_width"]
)


silhouette_ROI <- silhouette_ROI %>%
  
  arrange(
    Cluster,
    desc(Silhouette_width)
  )


cat("\n============================================\n")
cat("INDIVIDUAL SILHOUETTE VALUES\n")
cat("============================================\n\n")


print(
  silhouette_ROI %>%
    mutate(
      Silhouette_width = round(
        Silhouette_width,
        3
      )
    )
)


write.xlsx(
  silhouette_ROI,
  "MFA_ROI_silhouette_values.xlsx",
  overwrite = TRUE
)


# ============================================================
# 33.9 FINAL SILHOUETTE PLOT
# ============================================================

p_silhouette_final <- fviz_silhouette(
  sil_optimal,
  palette = cluster_colors,
  ggtheme = theme_minimal(
    base_size = 13
  )
) +
  
  labs(
    title = paste(
      "Silhouette plot —",
      k_optimal,
      "ROI clusters"
    ),
    x = "Silhouette width",
    y = "ROIs"
  )


print(
  p_silhouette_final
)


ggsave(
  "MFA_final_silhouette_plot.png",
  p_silhouette_final,
  width = 10,
  height = 7,
  dpi = 300
)


# ============================================================
# 33.10 CLUSTER SIZES
# ============================================================

cluster_sizes <- ROI_clusters %>%
  
  count(
    Cluster,
    name = "N_ROIs"
  )


cat("\n============================================\n")
cat("CLUSTER SIZES\n")
cat("============================================\n\n")


print(
  cluster_sizes
)


write.xlsx(
  cluster_sizes,
  "MFA_cluster_sizes.xlsx",
  overwrite = TRUE
)


# ============================================================
# 33.11 MFA SCORES + CLUSTER ASSIGNMENT
# ============================================================

MFA_scores_clusters <- X_MFA_scores %>%
  
  as.data.frame() %>%
  
  mutate(
    ROI = rownames(X_MFA_scores)
  ) %>%
  
  left_join(
    ROI_clusters,
    by = "ROI"
  ) %>%
  
  select(
    ROI,
    everything()
  )


write.xlsx(
  MFA_scores_clusters,
  "MFA_scores_and_clusters.xlsx",
  overwrite = TRUE
)


# ============================================================
# 33.12 MFA FACTOR MAP WITH CLUSTER ASSIGNMENT
# ============================================================

p_MFA_clusters <- fviz_mfa_ind(
  res_MFA,
  habillage = factor(
    clusters_MFA
  ),
  palette = cluster_colors,
  addEllipses = FALSE,
  repel = TRUE
) +
  
  labs(
    title = "MFA factor map — Dimensions 1–2",
    subtitle = paste(
      "Hierarchical clustering: k =",
      k_optimal
    ),
    color = "Cluster"
  ) +
  
  theme_minimal(
    base_size = 13
  )


print(
  p_MFA_clusters
)


ggsave(
  "MFA_factor_map_Dim1_Dim2_clusters.png",
  p_MFA_clusters,
  width = 10,
  height = 8,
  dpi = 300
)


# ============================================================
# 33.13 WARD.D2 DENDROGRAM WITH SELECTED CLUSTERS (BASE R)
# ============================================================

plot(
  hc_MFA,
  main = "Hierarchical clustering of ROIs based on MFA Dimensions 1–2",
  xlab = "",
  sub = paste0(
    "Euclidean distance + Ward.D2; k = ",
    k_optimal
  ),
  ylab = "Ward.D2 dissimilarity",
  hang = -1,
  cex = 1.1
)

rect.hclust(
  hc_MFA,
  k = k_optimal,
  border = cluster_colors
)


# ============================================================
# 33.14. SENSITIVITY ANALYSIS:
#       CLUSTERING USING MFA DIMENSIONS 1–4
# ============================================================


n_dim_sensitivity <- 4


X_MFA_scores_4D <- res_MFA$ind$coord[
  ,
  1:n_dim_sensitivity,
  drop = FALSE
]


dist_MFA_4D <- dist(
  X_MFA_scores_4D,
  method = "euclidean"
)


hc_MFA_4D <- hclust(
  dist_MFA_4D,
  method = "ward.D2"
)


# ------------------------------------------------------------
# Silhouette analysis for Dimensions 1–4
# ------------------------------------------------------------

silhouette_results_4D <- data.frame(
  k = k_values,
  mean_silhouette = NA_real_
)


for (i in seq_along(k_values)) {
  
  k <- k_values[i]
  
  
  clusters <- cutree(
    hc_MFA_4D,
    k = k
  )
  
  
  sil <- silhouette(
    clusters,
    dist_MFA_4D
  )
  
  
  silhouette_results_4D$mean_silhouette[i] <-
    mean(
      sil[, "sil_width"]
    )
}


cat("\n============================================\n")
cat("SENSITIVITY ANALYSIS — MFA DIMENSIONS 1–4\n")
cat("============================================\n\n")


print(
  silhouette_results_4D %>%
    mutate(
      mean_silhouette = round(
        mean_silhouette,
        3
      )
    )
)


k_optimal_4D <- silhouette_results_4D$k[
  which.max(
    silhouette_results_4D$mean_silhouette
  )
]


cat(
  "\nOptimal k using MFA Dimensions 1–4:",
  k_optimal_4D,
  "\n"
)


# ------------------------------------------------------------
# Cluster assignments using Dimensions 1–4
# ------------------------------------------------------------

clusters_MFA_4D <- cutree(
  hc_MFA_4D,
  k = k_optimal_4D
)


ROI_clusters_4D <- data.frame(
  ROI = rownames(X_MFA_scores_4D),
  Cluster_4D = clusters_MFA_4D
)


ROI_clusters_4D <- ROI_clusters_4D %>%
  
  arrange(
    Cluster_4D,
    ROI
  )


cat("\n============================================\n")
cat("ROI CLUSTERS — MFA DIMENSIONS 1–4\n")
cat("============================================\n\n")


print(
  ROI_clusters_4D
)


write.xlsx(
  ROI_clusters_4D,
  "MFA_ROI_clusters_1to4D_sensitivity.xlsx",
  overwrite = TRUE
)


# ------------------------------------------------------------
# Save sensitivity silhouette results
# ------------------------------------------------------------

write.xlsx(
  silhouette_results_4D,
  "MFA_silhouette_analysis_1to4D.xlsx",
  overwrite = TRUE
)


# ============================================================
# 33.16. SAVE COMPLETE MFA OBJECT
# ============================================================

saveRDS(
  res_MFA,
  "MovieHINTS_MFA_results.rds"
)


# ============================================================
# END OF SCRIPT
# ============================================================