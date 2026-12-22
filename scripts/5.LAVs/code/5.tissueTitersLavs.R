### To plot tissue titers of the LAVS (3 days post infection with 10e+05)


library(tidyverse)
library(ggpubr)
library(rstatix)
library(scales)

tissueTiters = function(
  titers_dir = "../raw_data/7.in_vivo_LAVS/raw_titers_organs_lavs.csv",
  out_dir = "../final_files/5.in_vivo_lavs/fig.6e_tissue_titers/",
  plot_name = "fig.6e_tissue_titers_lavs", 
  plot_height = 8,
  plot_width = 6,
  plot_format = "pdf",
  plot_units = "in"
){

df = read.csv(titers_dir) %>%
    mutate(
      mutant_name = factor(mutant_name, levels = c("WT", "LAV-4", "LAV-5")),
      detection = ifelse(mean_qty_ul <= 16.60, "BLOD", "Detected"),
      log_copies = log10(mean_copies_per_gram))



  stat_test = df %>%
    group_by(organ) %>%
    t_test(log_copies ~ mutant_name, ref.group = "WT", var.equal = FALSE) %>%
    add_significance() %>%
    add_xy_position(x = "organ", dodge = 0.8)
  
  colors = c("WT" = "gray", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f")
  shapes = c("Detected" = 21, "BLOD" = 4)


  p = ggplot(df, aes(x = organ, y = log_copies, fill = mutant_name, color = mutant_name, group = mutant_name)) +
    # Map shape to the detection factor
    geom_point(aes(shape = detection), 
               position = position_jitterdodge(jitter.width = 0.5, dodge.width = 0.75),
               size = 2.5, alpha = 0.8, stroke = 1) +
    stat_summary(fun.data = mean_se, geom = "errorbar", 
                 position = position_dodge(0.75), width = 0.2, color = "black") +
    stat_summary(fun = mean, geom = "crossbar", 
                 position = position_dodge(0.75), width = 0.4, color = "black", alpha = 0.5) +
    scale_y_continuous(
      breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1),
      labels = scales::label_math(10^.x)) +
    stat_pvalue_manual(stat_test, label = "p.adj.signif", tip.length = 0.01, hide.ns = TRUE) +
    scale_fill_manual(values = colors) +
    scale_color_manual(values = colors) +
    scale_shape_manual(values = shapes) +
    labs(y = expression("Genome copies/g"), 
         x = "Organ",
         color = "Virus",
         shape = "Detection") +
    guides(fill = "none") +
    theme_pubr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right", 
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5))


  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  full_path = file.path(out_dir, paste0(plot_name, ".", plot_format))
  ggsave(filename = full_path, 
         plot = p, 
         width = plot_width, 
         height = plot_height, 
         device = plot_format,
         units = plot_units)




  
}

