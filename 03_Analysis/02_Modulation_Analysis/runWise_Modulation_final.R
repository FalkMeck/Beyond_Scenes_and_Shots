# Mediation inspired analysis

# Packages
library(tidyverse)
library(emmeans)
library(lme4) 
library(performance)
library(ggplot2)

# Data
setwd(".../_runWise_Modulation")

# Load Data ####
# Betas
Model_comp_files = list.files(path = ".", pattern = "^Model_.*\\.csv$", full.names = TRUE)
Con_SvS_files = list.files(path = ".", pattern = "^Con_Scene_.*\\.csv$", full.names = TRUE)
Model_PM_files = list.files(path = ".", pattern = "^Con_PM_.*\\.csv$", full.names = TRUE)

# Combine all files
df_comp <- map_dfr(Model_comp_files, read_csv)
df_ss <- map_dfr(Con_SvS_files, read_csv)
df_pm <- map_dfr(Model_PM_files, read_csv)

names(df_comp)

df_comp_long <- df_comp %>%
  pivot_longer(
    cols = starts_with("R2_") | starts_with("F_"),
    names_to = c(".value", "PM"),
    names_pattern = "^(R2|F)_(.+)$"
  ) %>%
  rename(
    R2_vlaue = R2,
    F_value    = `F`,
  )
df_comp_long = df_comp_long[,!startsWith(names(df_comp_long), 'RSS')]
names(df_comp_long)

names(df_ss)

df_diff <- df_ss %>%
  rename(
    Con_Base = Con_Scene_Shot_Base,
    T_Base   = T_Scene_Shot_Base,
    SE_Base  = SE_Model_Base
  ) %>%
  pivot_longer(
    cols = matches("^(Con_Scene_Shot|T_Scene_Shot|SE_Model)_"),
    names_to = c(".value", "PM"),
    names_pattern = "^(Con_Scene_Shot|T_Scene_Shot|SE_Model)_(.+)$"
  ) %>%
  rename(
    Con_PM = Con_Scene_Shot,
    T_PM   = T_Scene_Shot,
    SE_PM  = SE_Model
  )

names(df_pm)

df_pm_long <- df_pm %>%
  pivot_longer(
    cols = starts_with("Con_PM_") | starts_with("T_PM_") | starts_with("SE_Model_"),
    names_to = c(".value", "PM"),
    names_pattern = "^(Con_PM|T_PM|SE_Model)_(.+)$"
  ) %>%
  rename(
    beta_PM = Con_PM,
    t_PM    = T_PM,
    SE_PM   = SE_Model
  )


## Separate datasets per ROI
roiLabelsWS = c("L_Amygdala","L_aSTS","L_FuG", "L_PHG", "L_pMTG","L_pSTG",
                "R_aSTS","R_cIPL","R_ColS",#"R_FuG",
                "R_InfPreCS","R_LOC","R_LOTS","R_PreCUN","R_pSTS")


dir.create(file.path(getwd(),'model_data_final'), showWarnings = FALSE)

for (roi in roiLabelsWS) {
  print(roi)
  
  comp_sub = df_comp_long[df_comp_long$ROI == roi,]
  diff_sub = df_diff[df_comp_long$ROI == roi, c("diff_beta", "SE_diff")]
  pm_sub = df_pm_long[df_pm_long$ROI == roi, c("beta_PM", "t_PM", "SE_PM")]
  
  df_roi = cbind(comp_sub, diff_sub, pm_sub)
  df_roi$Subj = factor(df_roi$Subj)
  df_roi$PM = factor(df_roi$PM, levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count"))
  
  outfile = file.path(getwd(),'model_data_final', paste0("df_",roi,'.RData'))
  save(df_roi, file = outfile)
  rm(df_roi,comp_sub,diff_sub,pm_sub)
  
}


### average per ROI
df_comp_mean = aggregate(cbind(R2_vlaue, F_value) ~ Subj + ROI + PM, data = df_comp_long, FUN = mean)
df_comp_mean$PM = factor(df_comp_mean$PM, levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count"))
df_diff_mean = aggregate(cbind(diff_beta, SE_diff) ~ Subj + ROI + PM, data = df_diff, FUN = mean)
df_diff_mean$PM = factor(df_diff_mean$PM, levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count"))
df_pm_mean = aggregate(cbind(beta_PM, t_PM, SE_PM) ~ Subj + ROI + PM, data = df_pm_long, FUN = mean)
df_pm_mean$PM = factor(df_pm_mean$PM, levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count"))

outfile = file.path(getwd(),'model_data_final', 'df_comp_mean.RData')
save(df_comp_mean, file = outfile)
outfile = file.path(getwd(),'model_data_final', 'df_diff_mean.RData')
save(df_diff_mean, file = outfile)
outfile = file.path(getwd(),'model_data_final', 'df_pm_mean.RData')
save(df_pm_mean, file = outfile)

df_mean = cbind(df_comp_mean, df_diff_mean[,4:5], df_pm_mean[,4:6])
df_mean$PM = factor(df_mean$PM, levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count"))

outfile = file.path(getwd(),'model_data_final', 'df_mean.RData')
save(df_mean, file = outfile)

save.image("runWise_Modulation_final_datasets.RData")

# lmer MODELLING PER ROI

roiLabelsWS = c("L_Amygdala","L_aSTS","L_FuG", "L_PHG", "L_pMTG","L_pSTG",
                "R_aSTS","R_cIPL","R_ColS",#"R_FuG",
                "R_InfPreCS","R_LOC","R_LOTS","R_PreCUN","R_pSTS")

results_list = list()
for (roi in roiLabelsWS) {
  print(roi)
  data_roi_sub = subset(df_mean, df_mean$ROI == roi)
  
  model_f = lmer(log(F_value) ~ PM + (1|Subj), data = data_roi_sub)
  model_diff = lmer(diff_beta ~ PM + (1|Subj), data = data_roi_sub)
  model_pm = lmer(beta_PM ~ PM + (1|Subj), data = data_roi_sub)
  
  results_list[[roi]]$f = model_f
  results_list[[roi]]$diff = model_diff
  results_list[[roi]]$pm = model_pm
  print('DONE!')
}

performCheckDir = file.path(getwd(), 'models_lmer_avg_final')
dir.create(performCheckDir, showWarnings = FALSE)
performCheckDir = file.path(getwd(), 'models_lmer_avg_final', 'check_performance_plots')
dir.create(performCheckDir, showWarnings = TRUE)

models = c("f", "diff", "pm")

for (roi in roiLabelsWS) {
  for (m in models){
    png(file = file.path(performCheckDir, paste0("check_model_",roi,"_",m,".png")), width = 1200, height = 800)
    performPlot = performance::check_model(results_list[[roi]][[m]])
    print(performPlot)
    dev.off()
}}

for (roi in roiLabelsWS) {
  print(roi)
  for (m in models){
  
  data_roi_sub = subset(df_mean, df_mean$ROI == roi)

  data_roi_sub$resid = residuals(results_list[[roi]][[m]])

  gg =  ggplot(data_roi_sub, aes(x = PM, y = resid)) +
    geom_boxplot() +
    geom_hline(yintercept = 0, col = "red") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(filename = paste0("homosced_", roi,"_",m,".png"),
         plot = gg,  path = performCheckDir, width = 1600, height = 1600, units = "px", dpi = 300)

  }}

library(influence.ME)
for (roi in roiLabelsWS) {
  for (m in models) {
    png(file = file.path(performCheckDir, paste0("subInfluence_",roi,"_",m,".png")), width = 1200, height = 800)
    infl <- influence.ME::influence(results_list[[roi]][[m]], "Subj")
    plotInfl = plot(infl, which = "cook")
    print(plotInfl)
    dev.off()
    
  }
}


all_contrasts <- do.call(
  rbind,
  lapply(roiLabelsWS, function(roi) {
           
           do.call(
             rbind,
             lapply(models, function(m){
               
               modi <- results_list[[roi]][[m]]
               
               emm <- emmeans(modi, ~ PM)
               
               out <- summary(
                 contrast(emm, method="pairwise"),
                 infer=TRUE
               )
               
               out$ROI <- roi
               out$model <- m
               
               out
             })
           )
         })
)

all_contrasts$p_FDR <- p.adjust(
  all_contrasts$p.value,
  method="BH"
)

all_contrasts$significance = all_contrasts$p_FDR < 0.05
sum(all_contrasts$significance)


write.csv(all_contrasts, file = file.path(getwd(), 'models_lmer_avg_final', 'all_contrasts_simple_final.csv'))

# Plotting
all_emmeans <- do.call(
  rbind, lapply(roiLabelsWS, function(roi) {
    do.call(rbind, lapply(models, function(m){
      
      modi <- results_list[[roi]][[m]]
      
      emm <- summary(
        emmeans(modi, ~ PM),
        infer = TRUE
      )
      
      emm$ROI <- roi
      emm$model <- m
      
      emm
    })
    )
  })
)
write.csv(all_emmeans, file = file.path(getwd(), 'models_lmer_avg_final', 'means4Plotting_simple_final.csv'))

save.image("runWise_Modulation_final_results1.RData")

# Bootstrapping #####

#This will be passed to bootMer() and will return estimated marginal means for your fixed effects
#(e.g., for combinations of Hierarchy and Duration).
get_emm_estimates <- function(model) {
  emm = emmeans(model, ~ PM)
  output1 = as.numeric(summary(emm)$emmean)  # Only return the EMMs
  cont = contrast(emm, method = "pairwise")
  output2 = as.numeric(summary(cont)$estimate)  # returns vector of contrast estimate
  output = c(output1, output2)
  return(output)
}

# Test
get_emm_estimates(results_list[["R_aSTS"]][["pm"]])

library(pbapply)
set.seed(123)  # for reproducibility

boot_results = list()

boot_reps = 5000  # You can increase this if you have time

boot_results_f = pblapply(names(results_list), function(roi) {
  
  model = results_list[[roi]][["f"]]
  
  # bootMer with emmeans-based function
  boot = bootMer(
    model,
    FUN = get_emm_estimates,
    nsim = boot_reps,
    use.u = TRUE,
    type = "parametric",
    parallel = "multicore",  # use "snow" on Windows
    ncpus = 4
  )
  
  list(
    ROI = roi,
    dv = m, 
    model = model,
    boot = boot
  )
})

boot_results_diff = pblapply(names(results_list), function(roi) {
  
  model = results_list[[roi]][["diff"]]
  
  # bootMer with emmeans-based function
  boot = bootMer(
    model,
    FUN = get_emm_estimates,
    nsim = boot_reps,
    use.u = TRUE,
    type = "parametric",
    parallel = "multicore",  # use "snow" on Windows
    ncpus = 4
  )
  
  list(
    ROI = roi,
    dv = m, 
    model = model,
    boot = boot
  )
})

boot_results_pm = pblapply(names(results_list), function(roi) {
  
  model = results_list[[roi]][["pm"]]
  
  # bootMer with emmeans-based function
  boot = bootMer(
    model,
    FUN = get_emm_estimates,
    nsim = boot_reps,
    use.u = TRUE,
    type = "parametric",
    parallel = "multicore",  # use "snow" on Windows
    ncpus = 4
  )
  
  list(
    ROI = roi,
    dv = m, 
    model = model,
    boot = boot
  )
})

save.image("runWise_Modulation_final_results2_boot.RData")


emm1 =  emmeans(results_list[["R_aSTS"]][["f"]], ~ PM)
emm1_sum = summary(emm1)
contrast1 = summary(contrast(emm1, method = "pairwise"))
contrasts_con1 = contrast1$contrast
# Replace " - " with "_"
con_names <- gsub(" - ", "_v_", contrasts_con1)
# Replace spaces " " with "_"
con_names <- gsub(" ", "_", con_names)
names_emm = levels = c("luminance", "motion_energy","relu3_1", "fc6", "characterChanges","face_ratio","arousal_mean", "word_count")

summarize_boot_emm <- function(boot, roi, H0 = 0, alternative = "two.sided") {
  
  boot_matrix = boot$t[,1:8]
  colnames(boot_matrix) = names_emm
  
  # Bootstrap means and 95% CIs
  output = apply(boot_matrix, 2, function(x) {
    c(
      mean  = mean(x, na.rm = TRUE),
      lower = quantile(x, 0.025, na.rm = TRUE),
      upper = quantile(x, 0.975, na.rm = TRUE)
    )
  }) |> t() |> as.data.frame()
  
  # Bootstrap p-values
  output$p_value = apply(
    boot_matrix,
    2,
    function(x) {
      
      x = x[!is.na(x)]
      
      if (alternative == "greater") {
        # H1: estimate > H0
        mean(x <= H0)
        
      } else if (alternative == "less") {
        # H1: estimate < H0
        mean(x >= H0)
        
      } else {
        # H1: estimate != H0
        min(1, 2 * min(mean(x <= H0), mean(x >= H0)))
      }
    }
  )
  
  return(output)
}

# Function to get Contrasts  stats per ROI
summarize_boot_con <- function(boot, roi, H0 = 0) {
  boot_matrix = boot$t[,9:36]
  colnames(boot_matrix) = con_names
  
  # Get bootstrap means and 95% CIs
  output = apply(boot_matrix, 2, function(x) {
    c(mean = mean(x, na.rm = TRUE),
      lower = quantile(x, 0.025, na.rm = TRUE),
      upper = quantile(x, 0.975, na.rm = TRUE)
    )
  }) |> t() |> as.data.frame()
  
  # calcualte two-sided p-values
  output$p_value <- apply(
    boot_matrix,  # only contrast columns
    2,
    function(x) {
      x = x[!is.na(x)]
      min(1, 2 * min(mean(x <= H0), mean(x >= H0)))
    }
  )
  return(output)
}


# Combine all ROI summaries
df_base = 1122
df_add = 1116
df1 = df_base - df_add

F_critical <- qf(0.95, df1, df_add)
log_threshold <- log(F_critical)


boot_summary_f_emm = do.call(rbind, lapply(seq_along(boot_results_f), function(i) {
  roi = boot_results_f[[i]]$ROI
  summ = summarize_boot_emm(boot_results_f[[i]]$boot, roi, log_threshold, "greater")
  summ$ROI = roi
  summ$Condition = names_emm
  summ
}))

boot_summary_diff_emm = do.call(rbind, lapply(seq_along(boot_results_diff), function(i) {
  roi = boot_results_diff[[i]]$ROI
  summ = summarize_boot_emm(boot_results_diff[[i]]$boot, roi, 0, "two.sided")
  summ$ROI = roi
  summ$Condition = names_emm
  summ
}))

boot_summary_pm_emm = do.call(rbind, lapply(seq_along(boot_results_pm), function(i) {
  roi = boot_results_pm[[i]]$ROI
  summ = summarize_boot_emm(boot_results_pm[[i]]$boot, roi, 0, "two.sided")
  summ$ROI = roi
  summ$Condition = names_emm
  summ
}))

# Combine all contrast summaries
boot_summary_f_con = do.call(rbind, lapply(seq_along(boot_results_f), function(i) {
  roi = boot_results_f[[i]]$ROI
  summ = summarize_boot_con(boot_results_f[[i]]$boot, roi, 0)
  summ$ROI = roi
  summ$Condtion = con_names
  summ
}))

boot_summary_diff_con = do.call(rbind, lapply(seq_along(boot_results_diff), function(i) {
  roi = boot_results_diff[[i]]$ROI
  summ = summarize_boot_con(boot_results_diff[[i]]$boot, roi, 0)
  summ$ROI = roi
  summ$Condtion = con_names
  summ
}))

boot_summary_pm_con = do.call(rbind, lapply(seq_along(boot_results_pm), function(i) {
  roi = boot_results_pm[[i]]$ROI
  summ = summarize_boot_con(boot_results_pm[[i]]$boot, roi, 0)
  summ$ROI = roi
  summ$Condtion = con_names
  summ
}))


# Correct the p-Values
alpha = 0.05
## EMM
boot_summary_f_emm$p_value_FDR = p.adjust(boot_summary_f_emm$p_value, method = "BH")
boot_summary_f_emm$p_value_FDRy = p.adjust(boot_summary_f_emm$p_value, method = "BY")
boot_summary_f_emm$sig_FDR = ifelse(boot_summary_f_emm$p_value_FDR < alpha, 1, 0)
boot_summary_f_emm$sig_FDRy = ifelse(boot_summary_f_emm$p_value_FDRy < alpha, 1, 0)
## CON
boot_summary_f_con$p_value_FDR = p.adjust(boot_summary_f_con$p_value, method = "BH")
boot_summary_f_con$p_value_FDRy = p.adjust(boot_summary_f_con$p_value, method = "BY")
boot_summary_f_con$sig_FDR = ifelse(boot_summary_f_con$p_value_FDR < alpha, 1, 0)
boot_summary_f_con$sig_FDRy = ifelse(boot_summary_f_con$p_value_FDRy < alpha, 1, 0)

## EMM
boot_summary_diff_emm$p_value_FDR = p.adjust(boot_summary_diff_emm$p_value, method = "BH")
boot_summary_diff_emm$p_value_FDRy = p.adjust(boot_summary_diff_emm$p_value, method = "BY")
boot_summary_diff_emm$sig_FDR = ifelse(boot_summary_diff_emm$p_value_FDR < alpha, 1, 0)
boot_summary_diff_emm$sig_FDRy = ifelse(boot_summary_diff_emm$p_value_FDRy < alpha, 1, 0)
# CON
boot_summary_diff_con$p_value_FDR = p.adjust(boot_summary_diff_con$p_value, method = "BH")
boot_summary_diff_con$p_value_FDRy = p.adjust(boot_summary_diff_con$p_value, method = "BY")
boot_summary_diff_con$sig_FDR = ifelse(boot_summary_diff_con$p_value_FDR < alpha, 1, 0)
boot_summary_diff_con$sig_FDRy = ifelse(boot_summary_diff_con$p_value_FDRy < alpha, 1, 0)

## EMM
boot_summary_pm_emm$p_value_FDR = p.adjust(boot_summary_pm_emm$p_value, method = "BH")
boot_summary_pm_emm$p_value_FDRy = p.adjust(boot_summary_pm_emm$p_value, method = "BY")
boot_summary_pm_emm$sig_FDR = ifelse(boot_summary_pm_emm$p_value_FDR < alpha, 1, 0)
boot_summary_pm_emm$sig_FDRy = ifelse(boot_summary_pm_emm$p_value_FDRy < alpha, 1, 0)

##CON
boot_summary_pm_con$p_value_FDR = p.adjust(boot_summary_pm_con$p_value, method = "BH")
boot_summary_pm_con$p_value_FDRy = p.adjust(boot_summary_pm_con$p_value, method = "BY")
boot_summary_pm_con$sig_FDR = ifelse(boot_summary_pm_con$p_value_FDR < alpha, 1, 0)
boot_summary_pm_con$sig_FDRy = ifelse(boot_summary_pm_con$p_value_FDRy < alpha, 1, 0)


save.image("runWise_Modulation_final_results3_boot.RData")

# Load after Boots
load("runWise_Modulation_final_results3_boot.RData")

outDir = file.path(getwd(), 'models_lmer_avg_final', 'BootResults_clustColor')
dir.create(outDir, showWarnings = FALSE)

##EMM
writexl::write_xlsx(boot_summary_f_emm, path = file.path(outDir, "Boot_summary_FValues_all_EMM.xlsx"))
writexl::write_xlsx(boot_summary_diff_emm, path = file.path(outDir, "Boot_summary_Diff_all_EMM.xlsx"))
writexl::write_xlsx(boot_summary_pm_emm, path = file.path(outDir, "Boot_summary_PMbeta_all_EMM.xlsx"))
## CON
writexl::write_xlsx(boot_summary_f_con, path = file.path(outDir, "Boot_summary_FValues_all_Contrasts.xlsx"))
writexl::write_xlsx(boot_summary_diff_con, path = file.path(outDir, "Boot_summary_Diff_all_Contrasts.xlsx"))
writexl::write_xlsx(boot_summary_pm_con, path = file.path(outDir, "Boot_summary_PMbeta_all_Contrasts.xlsx"))


# PLOTTING ####
# Plotting raw
roiLabelsSort = c("R_PreCUN","R_InfPreCS","R_cIPL","L_pSTG","L_pMTG","R_pSTS",
                  "R_LOC","L_PHG", "R_ColS","L_FuG","R_LOTS", "L_Amygdala","L_aSTS","R_aSTS")

rois_clean = c("Right precuneus",
               "Right inferior precentral Sulcus",
               "Right caudal IPL",
               "Left posterior STG",
               "Left posterior MTG",
               "Right posterior STS",
               "Right lateral occipital cortex",
               "Left collateral sulcus",
               "Right collateral sulcus",
               "Left lateral occitotemproal sulcus",
               "Right lateral occitotemproal sulcus",
               "Left Amygdala",
               "Left anterior STS",
               "Right anterior STS")

rois_clean_abb = c("right PreCUN",
                   "right IPreCS",
                   "right cIPL",
                   "left pSTG",
                   "left pMTG",
                   "right pSTS",
                   "right LOC",
                   "left ColS",
                   "right ColS",
                   "left LOTS",
                   "right LOTS",
                   "left Amy",
                   "left aSTS",
                   "right aSTS")

roi_base_colors <- c( # The colors are shit...
  "#4c956c",  
  "#d6a94f",  
  "#9b3d55", 
  "#d6a94f",  
  "#d6a94f",  
  "#d6a94f", 
  "#d6a94f",
  "#007d91", 
  "#d6a94f",  
  "#4c956c",  
  "#007d91",  
  "#007d91",  
  "#d6a94f",  
  "#4c956c"   
)


make_shades <- function(base_color) {
  
  
  # Convert the original color to HCL
  rgb <- t(grDevices::col2rgb(base_color) / 255)
  
  base_hcl <- grDevices::convertColor(
    rgb,
    from = "sRGB",
    to = "Lab"
  )
  
  
  # Extract hue, chroma, and lightness
  L <- base_hcl[1, 1]
  a <- base_hcl[1,2]
  b <- base_hcl[1,3]
  
  C <- sqrt(a^2 + b^2)
  H <- atan2(b, a) * 180 / pi
  
  # Preserve the original lightness at position 5
  lightness <- L + c(20, 15, 10, 5, 0, -5, -10, -15);
  
  # Keep lightness within the valid range
  lightness <- pmax(0, pmin(100, lightness))
  
  # Generate shades in HCL space
  shades <- grDevices::hcl(
    h = H,
    c = C*2,
    l = lightness
  )
 return(shades)
}

#outDir = file.path(getwd(), 'models_lmer_avg_final', 'resultPlots')
#dir.create(outDir, showWarnings = FALSE)

# Plot the comparisions with bootstrap results
boot_summary_f_emm$model = "f"
boot_summary_diff_emm$model = "diff"
boot_summary_pm_emm$model = "pm"

boot_summary = rbind(boot_summary_f_emm, boot_summary_diff_emm, boot_summary_pm_emm)

boot_summary$ROI = factor(boot_summary$ROI, levels = roiLabelsSort, labels = rois_clean_abb)
boot_summary$model = factor(boot_summary$model, levels = c("pm", "f", "diff"), labels = c("Parametric effect", "Model comparison F-Value", "Scene > Shot effect reduction"))
boot_summary$Condition = factor(boot_summary$Condition, levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count"), 
                        labels = c("Luminance", "Motion\nEnergy", "Low\nVGG19","High\nVGG19", "Character\nChanges","Face\nRatio","Arousal\nMean","Word\nCount"))
names(boot_summary)[2:3] = c("lower_0025", "upper_0975")

# SIGNIFICANCE
boot_summary$sig_label = ifelse(boot_summary$p_value_FDRy < .001, "***", 
                                ifelse(boot_summary$p_value_FDRy < .01, "**", 
                                       ifelse(boot_summary$p_value_FDRy < .05, "*", "")))


text_size = 8
for (r in 1:length(roiLabelsSort)) {
  r = 13
  plot_df = subset(boot_summary, ROI == rois_clean_abb[r])   # fixed subsetting bug
  #col_brews = make_shades(roi_base_colors[r])
  col_brews = rep(roi_base_colors[r], 8)

  #per-facet (per model) y-offset so annotation sits just above the CI, regardless of free_y scale
  plot_df = do.call(rbind, lapply(split(plot_df, plot_df$model), function(d) {
    rng = diff(range(c(d$lower_0025, d$upper_0975), na.rm = TRUE))
    d$y_annot = d$mean + 0.08 * rng
    d
  }))

  gg = ggplot(plot_df, aes(x = Condition, y = mean)) +
    geom_point(color = roi_base_colors[r], size = 3) + #geom_point(aes(color = Condition), size = 3) +
    geom_errorbar(aes(ymin = lower_0025, ymax = upper_0975), color = roi_base_colors[r], width = 0.08, linewidth = 0.8) + # geom_errorbar(aes(ymin = lower_0025, ymax = upper_0975, color = Condition), width = 0.08, linewidth = 0.8) +
    geom_text(aes(y = y_annot, label = sig_label), color = roi_base_colors[r], # color = Condition), 
              size = text_size/1.5, fontface = "bold", hjust = 0, nudge_x = 0.1) +
    facet_wrap(model ~ ., ncol = 1, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) + 
   #  scale_color_manual(values = col_brews) +
    ggtitle(rois_clean[r]) + xlab(NULL) + ylab(NULL) +
    theme_light() +
    theme(legend.position = "none",
          axis.text.x = element_text(size = text_size, colour = "black"),
          axis.text.y = element_text(size = text_size + 4, colour = "black"),
          strip.text = element_text(size = text_size + 4, face = "bold"))
  
  ggsave(filename = paste0("meansBoot_", roiLabelsSort[r], ".png"),
         plot = gg, path = outDir, width = 1600, height = 1600, units = "px", dpi = 300)
}


## ---- B. Build a pairwise contrast matrix (lower triangle only) per ROI x model ----
boot_summary_f_con$model    = "f"
boot_summary_diff_con$model = "diff"
boot_summary_pm_con$model   = "pm"
boot_contrasts = rbind(boot_summary_f_con, boot_summary_diff_con, boot_summary_pm_con)

boot_contrasts$cond1_raw = sub("_v_.*", "", boot_contrasts$Condtion)
boot_contrasts$cond2_raw = sub(".*_v_", "", boot_contrasts$Condtion)

cond_levels = c("Luminance", "Motion_Energy", "VGG19_Low", "VGG19_High", "Character_Changes",  "Face_Ratio","Arousal_Mean","Word_Count")
cond_labels = c("Luminance","Motion\nEnergy","Low\nVGG19","High\nVGG19","Character\nChanges","Face\nRatio","Arousal\nMean","Word\nCount")
cond_labels2 = c("Luminance","Motion Energy","Low VGG19","High VGG19","Character Changes","Face Ratio","Arousal Mean","Word Count")

boot_contrasts$cond1 = factor(boot_contrasts$cond1_raw, levels = cond_levels, labels = cond_labels2)
boot_contrasts$cond2 = factor(boot_contrasts$cond2_raw, levels = cond_levels, labels = cond_labels)
boot_contrasts$model = factor(boot_contrasts$model, levels = c("pm","f","diff"),
                              labels = c("Parametric effect", "Model comparison F-Value", "Scene > Shot effect reduction"))
boot_contrasts$sig_label = ifelse(boot_contrasts$p_value_FDRy < .001, "***",
                                  ifelse(boot_contrasts$p_value_FDRy < .01, "**",
                                         ifelse(boot_contrasts$p_value_FDRy < .05, "*", "")))

for (r in 1:length(roiLabelsSort)) {
  mat_df = subset(boot_contrasts, ROI == roiLabelsSort[r])
  
  gg_mat = ggplot(mat_df, aes(x = cond2, y = cond1, fill = mean)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sig_label), size = text_size/1.8, fontface = "bold") +
    facet_wrap(~ model, ncol = 1) +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", midpoint = 0, name = "Δ mean") +
    scale_x_discrete(drop = FALSE) +   # keep all condition columns even if unused in this triangle
    scale_y_discrete(drop = FALSE) +
    ggtitle(paste0(rois_clean[r], " – pairwise contrasts")) + xlab(NULL) + ylab(NULL) +
    theme_light() +
    theme(axis.text.x = element_text(size = text_size, colour = "black", angle = 45, hjust = 1),
          axis.text.y = element_text(size = text_size, colour = "black"),
          strip.text = element_text(size = text_size + 4, face = "bold"))
  
  ggsave(filename = paste0("contrastMatrix_", roiLabelsSort[r], ".png"),
         plot = gg_mat, path = outDir, width = 1600, height = 1600, units = "px", dpi = 300)
}


save.image("runWise_Modulation_final_results5_boot.RData")

