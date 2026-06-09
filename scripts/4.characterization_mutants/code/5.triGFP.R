### to analyze and plot triGFP validation 

library(tidyverse)
library(ggpubr)
library(scales)


triGFPvalidation = function(
  trigfp_data_dir = "../raw_data/6.characterization_picked_mutants/raw_tripartite_GFP_assay.csv",
  out_dir = "../final_files/3.characterization_mutants/plots/fig3.tripartite_gfp/",
  plot_name = "fig.3f_triGFP_assay",
  plot_width = 200,
  plot_height = 130,
  plot_units = "mm"){
  
  
  
  
  df = read.csv(trigfp_data_dir) |> 
    filter(Elapsed != 0)
  df$Elapsed = as.factor(df$Elapsed)
  
  p = ggline(df, 
              x = "Elapsed", 
              y = "value",
              add = c("mean_se", "jitter"),
              add.params = list(size = 2, alpha = 0.4),
              facet.by = "condition_gfp11",
              ylab = "GFP Intensity",
              xlab = "Hours post transfection",
              color = "condition_gfp10", 
              scales = "free_y") +
    scale_color_manual(values = c("2A" = "#2A3439" , "Y945E" = "#0F4392" ))+
    scale_y_continuous(labels = scales::label_log())+
    stat_compare_means(
      aes(group = condition_gfp10),
      method = "t.test",
      label = "p.signif",
      hide.ns = TRUE,
      label.y.npc = 0.9,
      size = 7) +
    guides(
      color = guide_legend(title = "Variant"),
      fill  = guide_legend(title = "Variant")) +
    theme_pubr(legend = "top") + 
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 13), 
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5)
    )
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  ggsave(
    filename = paste0(plot_name, ".pdf"),
    plot = p,
    path = out_dir,
    width = plot_width,
    height = plot_height,
    units = plot_units,
    device = "pdf"
  )
  
}







