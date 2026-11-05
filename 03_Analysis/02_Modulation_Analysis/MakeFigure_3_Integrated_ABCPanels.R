# ============================================================
# MOVIE-HINTS
# Integrated overview: betaPM + model improvement + Delta

# ------------------------------------------------------------
# 1. PACKAGES
# ------------------------------------------------------------

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)


# ------------------------------------------------------------
# 2. WORKING DIRECTORY
# ------------------------------------------------------------

setwd(".../Analysis")


# ------------------------------------------------------------
# 3. READ EXCEL FILES
# ------------------------------------------------------------

df_beta <- read_excel("Boot_summary_PMbeta_all_EMM.xlsx")

df_F <- read_excel("Boot_summary_FValues_all_EMM.xlsx")

df_diff <- read_excel("Boot_summary_Diff_all_EMM.xlsx")

df_MFA <- read_excel("MFA_scores_and_clusters.xlsx")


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
# 5. CHECK MFA CLUSTER FILE
# ------------------------------------------------------------

print(
  df_MFA %>%
    select(ROI, Cluster)
)

# Check that every ROI has a cluster
print(
  df_MFA %>%
    summarise(
      n_ROIs = n(),
      n_unique_ROIs = n_distinct(ROI),
      n_missing_clusters = sum(is.na(Cluster))
    )
)


# ------------------------------------------------------------
# 6. ROI ORDER ACCORDING TO CLUSTER
# ------------------------------------------------------------

# Within each cluster, the original order from
# MFA_scores_and_clusters.xlsx is preserved.

roi_order_df <- df_MFA %>%
  mutate(
    original_order = row_number()
  ) %>%
  arrange(
    Cluster,
    original_order
  )

roi_order <- roi_order_df$ROI


# Print the final ROI order
print(
  roi_order_df %>%
    select(
      ROI,
      Cluster
    )
)


# ------------------------------------------------------------
# 7. FEATURE ORDER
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
# 8. DISPLAY LABELS
# ------------------------------------------------------------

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


feature_labels <- c(
  "luminance" = "Luminance",
  "motion_energy" = "Motion Energy",
  "relu3_1" = "Low VGG19",
  "fc6" = "High VGG19",
  "characterChanges" = "Character Changes",
  "face_ratio" = "Face Ratio",
  "arousal_mean" = "Arousal Mean",
  "word_count" = "Word Count"
)


# ------------------------------------------------------------
# 9. SET FACTOR ORDER
# ------------------------------------------------------------

roi_levels <- rev(roi_order)


df_beta <- df_beta %>%
  mutate(
    ROI = factor(
      ROI,
      levels = roi_levels
    ),
    feature = factor(
      feature,
      levels = feature_order
    )
  )


df_F <- df_F %>%
  mutate(
    ROI = factor(
      ROI,
      levels = roi_levels
    ),
    feature = factor(
      feature,
      levels = feature_order
    )
  )


df_diff <- df_diff %>%
  mutate(
    ROI = factor(
      ROI,
      levels = roi_levels
    ),
    feature = factor(
      feature,
      levels = feature_order
    )
  )


# ------------------------------------------------------------
# 10. COMMON THEME
# ------------------------------------------------------------

theme_overview <- theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    
    axis.title = element_blank(),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    
    axis.text.y = element_text(
      size = 9
    ),
    
    axis.ticks = element_blank(),
    
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    
    legend.position = "right"
  )


# ============================================================
# PANEL A
# PARAMETRIC EFFECT
# ============================================================

p_beta <- ggplot(
  df_beta,
  aes(
    x = feature,
    y = ROI,
    fill = mean
  )
) +
  
  geom_tile(
    color = "white",
    linewidth = 0.3
  ) +
  
  geom_point(
    data = subset(
      df_beta,
      p_FDR < 0.05
    ),
    aes(
      x = feature,
      y = ROI
    ),
    shape = 21,
    size = 2,
    fill = "white",
    color = "black"
  ) +
  
  scale_x_discrete(
    labels = feature_labels
  ) +
  
  scale_y_discrete(
    labels = roi_labels
  ) +
  
  scale_fill_gradient2(
    midpoint = 0,
    name = expression(beta[PM])
  ) +
  
  labs(
    title = "A. Parametric effect"
  ) +
  
  theme_overview


# ============================================================
# PANEL B
# MODEL IMPROVEMENT
# ============================================================

p_F <- ggplot(
  df_F,
  aes(
    x = feature,
    y = ROI,
    fill = mean
  )
) +
  
  geom_tile(
    color = "white",
    linewidth = 0.3
  ) +
  
  geom_point(
    data = subset(
      df_F,
      p_FDR < 0.05
    ),
    aes(
      x = feature,
      y = ROI
    ),
    shape = 21,
    size = 2,
    fill = "white",
    color = "black"
  ) +
  
  scale_x_discrete(
    labels = feature_labels
  ) +
  
  scale_fill_viridis_c(
    name = expression(F[PM])
  ) +
  
  labs(
    title = "B. Model improvement"
  ) +
  
  theme_overview +
  
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )


# ============================================================
# PANEL C
# CHANGE IN SCENE > SHOT EFFECT
# ============================================================

p_diff <- ggplot(
  df_diff,
  aes(
    x = feature,
    y = ROI,
    fill = mean
  )
) +
  
  geom_tile(
    color = "white",
    linewidth = 0.3
  ) +
  
  geom_point(
    data = subset(
      df_diff,
      p_FDR < 0.05
    ),
    aes(
      x = feature,
      y = ROI
    ),
    shape = 21,
    size = 2,
    fill = "white",
    color = "black"
  ) +
  
  scale_x_discrete(
    labels = feature_labels
  ) +
  
  scale_fill_gradient2(
    midpoint = 0,
    name = expression(Delta[PM])
  ) +
  
  labs(
    title = "C. Change in Scene > Shot effect"
  ) +
  
  theme_overview +
  
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )


# ============================================================
# FINAL FIGURE
# ============================================================

figure_overview <-
  p_beta | p_F | p_diff


# ------------------------------------------------------------
# Display
# ------------------------------------------------------------

figure_overview


# ============================================================
# SAVE
# ============================================================

ggsave(
  "Figure_3.tif",
  figure_overview,
  width = 16,
  height = 7,
  dpi = 300
)


