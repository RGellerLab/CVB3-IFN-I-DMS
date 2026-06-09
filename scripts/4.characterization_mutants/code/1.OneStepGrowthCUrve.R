## To plot the one step growth curve of the mutants

library(tidyverse)
library(ggpubr)



plotOneStepGrowthCurve = function(
  data_dir = "../raw_data/6.characterization_picked_mutants/raw_titers_curve_moa_muts.csv",
  plot_name = "Suppl_fig5_one_step_growth_curves",
  out_dir = "../final_files/4.characterization_mutants/supp_5",
  mutants_info = "./1.DMS_analysis/generic_files/picked_mutants.csv",
  plot_height = 10,
  plot_width = 5,
  plot_format = "pdf", 
  plot_units = "in"
){

  df = read.csv(data_dir) |> 
    group_by(mutant_name, timepoint) |> 
    mutate(replica = row_number()) |> 
    ungroup()

  mutants_info = read.csv(mutants_info)



  # Gets the titer at 0 hours to normalize all 
  virus_baseline = df %>%
    filter(timepoint == 0) %>%
    group_by(mutant_name) %>%
    summarize(baseline_titer = mean(titer, na.rm = TRUE))

  #applies the normalization 
  df_norm = df %>%
    left_join(virus_baseline, by = "mutant_name") %>%
    mutate(
      fold_change = titer / baseline_titer,
      log2_fc = log2(fold_change)
    ) |> left_join(mutants_info) |> 
    mutate(mutant_name = ifelse(mutant_name == "WT", "WT", paste0(toupper(protein), "-", mutant_name)))



  df_norm$mutant_name = fct_relevel(df_norm$mutant_name, "WT", after = Inf)
  
  
  ## couldnt think of more colors :/
  custom_colors = c(
    "VP4-N18R"    = "#E41A1C",
    "VP1-G837N"   = "#377EB8",
    "2A-D902S"    = "#4DAF4A",
    "2A-P924F"    = "#984EA3",
    "2A-Y945E"    = "darkblue",
    "2B-E1008L"   = "#A65628",
    "2C-K1359H"   = "#F781BF",
    "3A-E1461D"   = "#999999",
    "3A-K1468W"   = "#66C2A5",
    "3B-K1528T"   = "#FC8D62",
    "3C-T1660W"   = "#8DA0CB",
    "2A-Delta859" = "yellow",
    "WT"       = "#000000"
  )
 

p = ggline(df_norm, 
          x = "timepoint", 
          y = "log2_fc", 
          color = "mutant_name",
          add = "mean_se") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
      scale_color_manual(values = custom_colors, name = "Mutation") +
      scale_x_continuous(breaks = sort(unique(df$timepoint))) +
      labs(
        x = "Hours Post-infection",
        y = expression("Log"[2]*" Fold-Change")
      ) +
      theme_pubr() +
      theme(
        text = element_text(size = 12, face = "plain"),
        axis.title = element_text(size = 15),
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 12), 
        legend.position = "right",
        panel.grid = element_blank()
      )


  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  
  ggsave(filename = paste0(plot_name, ".", plot_format), 
         plot = p, path = out_dir, device = plot_format, width = plot_width, height = plot_height, units = plot_units)
  

}

