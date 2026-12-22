#### To plot neutralization assays


library(ggpubr)
library(tidyverse)
library(rstatix)

plotNeutralization = function(
  neut_dir = "../raw_data/7.in_vivo_LAVS/raw_EC50_neutralizations.csv",
  out_dir = "../final_files/5.in_vivo_lavs/plots/supp_9/",
  plot_name = "Suppl_fig9_nAbs_lavs", 
  plot_height = 75,
  plot_width = 100,
  plot_format = "pdf",
  plot_units = "mm", 
  plot_cage_individually = TRUE
){

  df = read.csv(neut_dir) %>% 
    mutate(EC50 = case_when(reach_EC50 != "yes" ~ 20, TRUE ~ EC50)) %>% 
    group_by(treatment, dose, mouse) %>% 
    summarize(mean_EC50 = mean(EC50), .groups = "drop") %>%
    filter(treatment != "PBS") 

 
  df$treatment = factor(df$treatment, levels = c("WT", "LAV-4", "LAV-5"))
  df$dose = factor(df$dose, levels = c("4", "5", "6", "7"))
  
  treat_colors = c("WT" = "gray", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f")

  
  stat_test = df %>%
    tukey_hsd(mean_EC50 ~ treatment + dose) %>%
    add_y_position(formula = mean_EC50 ~ treatment, data = df) %>%
    filter(group1 == "WT" | group2 == "WT")

  
  p = ggplot(df, aes(x = treatment, y = mean_EC50, fill = treatment)) +
    geom_boxplot(
      aes(group = interaction(treatment, dose)), 
      alpha = 0.8, 
      position = position_dodge(width = 0.8), 
      outlier.shape = NA) +
    geom_jitter(
      aes(shape = dose, group = interaction(treatment, dose)), 
      position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
      size = 2, 
      alpha = 0.7) +
    stat_pvalue_manual(
      stat_test, 
      label = "p.adj.signif", 
      tip.length = 0.01,
      hide.ns = FALSE) +
    scale_fill_manual(values = treat_colors, guide = "none") +
    scale_shape_manual(
      values = c("4" = 16, "5" = 15, "6" = 17, "7" = 8),
      labels = c(expression(10^4), expression(10^5), expression(10^6), expression(10^7))) +
    geom_hline(yintercept = 20, linetype = "dashed", color = "black") +
    labs(y = "Reciprocal EC[50]", x = "", shape = "Dose") +
    theme_pubr() +
    theme(
      legend.position = "right",
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  # Save
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  ggsave(filename = paste0(plot_name, ".", plot_format), 
         plot = p, path = out_dir, width = plot_width, height = plot_height, units = plot_units)



}
