## To plot the One Step Growth Curves of the LAVs in vitro 


library(tidyverse)
library(ggpubr)
library(scales)
library(rstatix)

lavsOneStep = function(
  lavs_curve_dir = "../raw_data/7.in_vivo_LAVS/raw_growthCurve_LAVS.csv",
  plot_name = "Fig.6b_lavs_one_step_growth_curve", 
  out_dir = "../final_files/5.in_vivo_lavs/fig.6b_lavs_one_step/", 
  plot_format = "pdf",
  plot_width = 6, 
  plot_height = 8,
  plot_units = "in"){

  
  
  
  df = read.csv(lavs_curve_dir) |> 
    mutate(
      log_titer = log10(pfu_ml),
      timepoint = as.numeric(timepoint), 
      virus = factor(virus, levels = c("WT", "LAV-4", "LAV-5")))

  colors = c("WT" = "gray", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f")


    stats_table = df %>%
    group_by(timepoint) %>%
    t_test(log_titer ~ virus, ref.group = "WT") %>%
    add_significance("p.adj") %>%
    add_y_position(fun = "max") %>%
    filter(group2 != "WT", !timepoint %in% c(0, 2)) %>%
    mutate(group2 = factor(group2, levels = names(colors)))




  p = ggline(
    df, 
    x = "timepoint",
    y = "log_titer",
    add = c("mean", "jitter"), 
    color = "virus", 
    palette = colors, 
    numeric.x = TRUE)+
      scale_y_continuous(
      breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1),
      labels = scales::label_math(10^.x))+
    stat_pvalue_manual(
      stats_table, 
      label = "p.adj.signif", 
      tip.length = 0, 
      hide.ns = TRUE,
      x = "timepoint",
     color = "group2", 
    show.legend = FALSE)+
    scale_x_continuous(
      limits = c(0, 16), 
      breaks = seq(0, 16, by = 2))+
    theme_pubr() + 
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), 
          axis.text.y = element_text(size = 14),          
          text = element_text(size = 12, face = "plain"),
          axis.title = element_text(size = 15),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    ggsave(filename = paste0(plot_name, ".", plot_format), 
          plot = p, path = out_dir, device = plot_format, width = plot_width, height = plot_height, units = plot_units)



}
