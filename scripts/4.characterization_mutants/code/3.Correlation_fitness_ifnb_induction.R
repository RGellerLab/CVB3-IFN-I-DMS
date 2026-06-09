### To plot the correlation between ifnb induction and fitness of the mutants 

library(tidyverse)
library(ggpubr)

correlationFitnessIFNB = function(
  fitness_dir = "../final_files/3.fitness/plots/supp_4/Suppl_fig4_experimental_fitness_data.csv",
  ifnb_dir = "../final_files/4.characterization_mutants/plots/fig.4_ifnb_rel_expression/relative_expression_ifnb_in_vitro.csv",
  out_dir = "../final_files/4.characterization_mutants/plots/supp_6/",
  plot_name = "Suppl_fig6_correlation_ifnb_fitness",
  plot_width = 6, 
  plot_height = 5,
  plot_format = "pdf"
){


  fitness_df = read.csv(fitness_dir) |> 
    dplyr::select(mutant_name = display_name, relative_to_wt) |> 
    group_by(mutant_name) |> 
    summarize(mean_fitness = mean (relative_to_wt))

  ifnb_df = read.csv(ifnb_dir) |> 
    dplyr::select(mutant_name, rel_expression, phenotype) |> 
    group_by(mutant_name, phenotype) |> 
    summarize(mean_rel_expression = mean(rel_expression))

  joined = ifnb_df |> 
    left_join(fitness_df)


  p = ggscatter(
    joined, 
    x = "mean_fitness",  
    y = "mean_rel_expression",
    color = "phenotype", 
    palette = "npg", 
    label = "mutant_name",
    xlab = "Experimental fitness relative to WT",
    ylab = "Relative expression IFNB relative to WT",
    repel = TRUE,
    font.label = list(color = "black", size = 12))+
    stat_cor( method = "pearson", label.x.npc = "left") +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 12),
      panel.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      panel.grid = element_blank()
    )

    if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  ggsave(
    filename = file.path(out_dir, paste0(plot_name, ".", plot_format)), 
    plot = p, 
    width = plot_width, 
    height = plot_height
  )

}



