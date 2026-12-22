#### to make a plot to showcase each LAV's mutant's characteristics 


library(tidyverse)
library(ggpubr)



lavMutantSelection = function(
  fitness_dir = "../final_files/3.fitness/plots/supp_4/Suppl_fig4_experimental_fitness_data.csv", 
  sensitivity_dir = "../final_files/2.validation_DMS/plots/fig.2b_dms_validation/Fig.2b_dms_validation_data.csv",
  ifnb_induction_dir = "../final_files/4.characterization_mutants/plots/fig.4_ifnb_rel_expression/relative_expression_ifnb_in_vitro.csv",
  picked_mutants_info = "../scripts/5.LAVs/generic_files/picked_lavs_mutants.csv",
  plot_name = "Fig.6a_mutants_LAVS", 
  out_dir = "../final_files/5.in_vivo_lavs/fig.6a_mutants_picked_lavs/", 
  plot_format = "pdf",
  plot_width = 6, 
  plot_height = 8,
  plot_units = "in"){

  # Fitness df and summarize to get mean 
  fitness_df = read.csv(fitness_dir) |> 
    select(mutant_name = display_name, relative_to_wt) |> 
    group_by(mutant_name) |> 
    summarize(fitness = mean(relative_to_wt))

  # IFN sensitivity df and summarize to get mean
  sensitivity_df = read.csv(sensitivity_dir) |> 
    select(mutant_name = display_name, relative_to_wt) |> 
    group_by(mutant_name) |> 
    summarize(sensitivity = mean(relative_to_wt))

  # Relative expression of ifnb and get mean of replicas
  induction_df = read.csv(ifnb_induction_dir) |> 
    select(mutant_name, rel_expression) |> 
    group_by(mutant_name) |> 
    summarize(rel_expression = mean(rel_expression))

  # Info of the mutants
  info = read.csv(picked_mutants_info) |> 
    mutate(mutant_name = paste0(protein, "-", mutant_name))

  
  #Joined df with all the data
  joined = info |> 
    left_join(induction_df) |> 
    left_join(sensitivity_df) |> 
    left_join(fitness_df) |> 
    mutate(
      lav4 = case_when(mutant_name %in% c("VP1-G837N", "2A-D902S", "2A-Y945E", "3A-E1461D") ~ "YES"),
      lav5 = case_when(mutant_name %in% c("VP1-G837N", "2A-D902S", "2A-Y945E", "3A-E1461D", "2B-E1008L") ~ "YES")) |> 
    pivot_longer(cols = c(sensitivity, fitness, rel_expression)) |> 
    mutate(name = factor(name, levels = c("fitness", "sensitivity", "rel_expression")))


  p = ggbarplot(
        joined, 
        x = "mutant_name",
        y = "value",
        fill = "name",
        palette = "aaas",
        alpha = 0.9,
        position = position_dodge(0.9),
        order = c("VP1-G837N", "2A-D902S", "2A-Y945E", "3A-E1461D", "2B-E1008L"),
        xlab = "Mutant", 
        ylab = "Value relative to WT",
        legend.title = "Characteristic")+
        rotate_x_text(45)+
        geom_hline(yintercept = 1, linetype = "dashed", color = "grey40")+
        scale_y_continuous(expand = expansion(mult = c(0, 0.15)))+
        theme_pubr() + 
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),      
          text = element_text(size = 12, face = "plain"),
          axis.title = element_text(size = 15),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    ggsave(filename = paste0(plot_name, ".", plot_format), 
          plot = p, path = out_dir, device = plot_format, width = plot_width, height = plot_height, units = plot_units)



}




