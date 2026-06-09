### To plot correlation between experimentl fitnes sand experimental fraction survigiving IFN test 

library(tidyverse)
library(ggpubr)
library(rstatix)


plotExperimentalFitness = function(
  exp_fitness_dir = "../raw_data/5.experimental_fitness/raw_counts_fitness_collapsed.csv",
  selected_mutants = "../scripts/4.characterization_mutants/generic_files/characterization_mutants_info.csv",
  plot_name = "Fig.3d_correlation_fitness_fracsurv",
  out_dir = "../final_files/3.fitness/plots/fig.3d_correlation_fitness_fracsurv/",
  color_p1 = "#099396", 
  color_p2 = "#ed9c3a", 
  color_p3 = "#bb3e0b",
  write_plot_data = FALSE,
  plot_data_out_dir = "../final_files/3.fitness/plots/supp_4/",
  plot_width = 10, 
  plot_height = 4,
  plot_units = "in", 
  paired_test = FALSE, 
  plot_format = "pdf"){
  
  info = read.csv(selected_mutants)
  fitness_data = read.csv(exp_fitness_dir) |> 
    dplyr::filter(mutant_name %in% info$mutant_name | mutant_name == "WT")

   # Collapse technical replicates and normalize to internal GFP-CVB3
    mean_df = fitness_data |> 
      group_by(exp_date, mutant_name, condition, hpi, protein, precursor) |> 
      summarize(
        mean_fluo_red = mean(fluo_red, na.rm = TRUE), 
        mean_fluo_green = mean(fluo_green, na.rm = TRUE),
        .groups = "drop") |>
      mutate(norm_fluo = mean_fluo_red / mean_fluo_green) |> 
      select(-mean_fluo_green, -mean_fluo_red, -condition) |> 
      mutate(hpi = paste0("hpi_", hpi)) |> 
      pivot_wider(names_from = hpi, values_from = norm_fluo) |> 
      mutate(ratio_20_8 = hpi_20 / hpi_8) 
  
  # 2. Day-Matched WT Normalization
    wt_refs = mean_df |> 
      filter(mutant_name == "WT") |>
      select(exp_date, wt_ratio = ratio_20_8)

   normalized_df = mean_df |>
    filter(mutant_name != "WT") |>
    left_join(wt_refs, by = "exp_date") |>
    mutate(relative_to_wt = ratio_20_8 / wt_ratio) |>
    mutate(precursor = tolower(trimws(precursor))) |>
    mutate(site_num = as.numeric(str_extract(mutant_name, "\\d+"))) |>
    mutate(display_name = paste0(toupper(protein), "-", mutant_name)) |>
    arrange(precursor, site_num) |>
    mutate(display_name = factor(display_name, levels = unique(display_name))) |>
    mutate(precursor = factor(precursor, levels = c("p1", "p2", "p3")))


   if(write_plot_data){
    if(!dir.exists(plot_data_out_dir)) dir.create(plot_data_out_dir, recursive = TRUE)
    write.csv(normalized_df, file.path(plot_data_out_dir, paste0(plot_name, "_data.csv")), row.names = FALSE)
  }


  # 3. Statistics based on argument. 
  # Paired test compare each wt-mut pair in each exp_date. One sample normalizes to thw corresponding wt and compmares to 1
  if(paired_test){
    
    stat_test = normalized_df |>
      pivot_longer(cols = c(ratio_20_8, wt_ratio), 
                   names_to = "test_condition", 
                   values_to = "ratio_val") |>
      group_by(display_name) |>
     t_test(ratio_val ~ test_condition, paired = TRUE) |>
    adjust_pvalue(method = "BH") |>    
    add_significance("p.adj") |>               
    filter(p.adj.signif != "ns")
    
  } else {
    
    stat_test = normalized_df |>
      group_by(display_name) |>
      t_test(relative_to_wt ~ 1, mu = 1) |>
      adjust_pvalue(method = "BH") |>    
      add_significance("p.adj") |>               
      filter(p.adj.signif != "ns")
  }

  # to place the significance at the same height 
  star_height = max(normalized_df$relative_to_wt, na.rm = TRUE) * 1.10
  
  # Colors for each precursor. can be changed as argunemtns of the fucntion. 
  my_palette = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3)

  p = ggbarplot(normalized_df, x = "display_name", y = "relative_to_wt", 
                fill = "precursor",
                palette = my_palette,
                add = c("mean_se", "jitter"),
                ylab = "Fitness relative to WT",
                xlab = "Mutant") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
    stat_pvalue_manual(stat_test, 
                       label = "p.adj.signif", 
                       x = "display_name", 
                       y.position = star_height,
                       tip.length = 0,
                      size = 7) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    theme_pubr() + # Apply the base theme FIRST
    theme(
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

    
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  ggsave(filename = paste0(plot_name, ".", plot_format), 
         plot = p, path = out_dir, device = plot_format, width = plot_width, height = plot_height, units = plot_units)
  

}




