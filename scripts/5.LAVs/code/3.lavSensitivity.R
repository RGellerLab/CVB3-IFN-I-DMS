### To plot sensitivity to IFN of the LAVS in vitro 



library(tidyverse)
library(ggpubr)
library(rstatix)

lavSensitivity = function(
  data_dir = "../raw_data/7.in_vivo_LAVS/raw_ifn_sensitivity.csv",
  out_dir = "../final_files/5.in_vivo_lavs/fig6c.ifn_sensitivity_in_vitro/",
  write_plot_data = TRUE,
  plot_data_out_dir = "../final_files/5.in_vivo_lavs/fig6c.ifn_sensitivity_in_vitro/",
  plot_name = "Fig.6c_ifn_sensitivity_lavs",
  plot_format = "pdf",
  plot_width = 8, 
  plot_height =6,
  paired_test = TRUE,
  plot_units = "in"){


  df = read.csv(data_dir)

  # gets the mean of the technical replicates based on experiment date and normalizes to green counts in each well
  # Collapse technical replicates and normalize to internal GFP-CVB3
   mean_df = df |> 
    group_by(mutant_name, condition, replica) |>
    summarize(norm_fluo = mean(fluo_red / fluo_green, na.rm = TRUE), .groups = "drop") |> 
    pivot_wider(names_from = condition, values_from = norm_fluo) |> 
    mutate(ratio_ifn_ctr = IFN / CTR)
  
  
  # 2. Day-Matched WT Normalization
  wt_refs = mean_df |> 
    filter(mutant_name == "WT") |>
    dplyr::select(replica, wt_ratio = ratio_ifn_ctr)
  
  
  normalized_df = mean_df |>
    left_join(wt_refs, by = "replica") |>
    mutate(relative_to_wt = ratio_ifn_ctr / wt_ratio)

  if(paired_test){
    stat_test = normalized_df |>
      filter(mutant_name != "WT") |>
      pivot_longer(cols = c(ratio_ifn_ctr, wt_ratio), 
                   names_to = "test_condition", 
                   values_to = "ratio_val") |>
      group_by(mutant_name) |>
      t_test(ratio_val ~ test_condition, paired = TRUE) |>
      adjust_pvalue(method = "BH") |>    
      add_significance("p.adj")
  } else {
    stat_test = normalized_df |>
      filter(mutant_name != "WT") |>
      group_by(mutant_name) |>
      t_test(relative_to_wt ~ 1, mu = 1) |>
      add_significance()
  }

  y_max = max(normalized_df$relative_to_wt, na.rm = TRUE) * 1.1

  
  colors = c("WT" = "gray", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f", "2A-Y945E" = "#0F4392")

  normalized_df = normalized_df |> 
    mutate(mutant_name = factor(mutant_name, levels = c("WT", "LAV-4", "LAV-5", "2A-Y945E")))
  
 p = ggbarplot(normalized_df, x = "mutant_name", y = "relative_to_wt",
                fill = "mutant_name",
                palette = colors,
                add = c("mean_se", "jitter"),
                ylab = "IFN Sensitivity relative to WT",
                xlab = "Mutant",
                legend = "none") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.5) +
    stat_pvalue_manual(stat_test, 
                       label = "p.adj.signif", 
                       x = "mutant_name", 
                       y.position = y_max,
                       size = 6) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    theme_pubr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  if(write_plot_data){
    if(!dir.exists(plot_data_out_dir)) dir.create(plot_data_out_dir, recursive = TRUE)
    write.csv(normalized_df, file.path(plot_data_out_dir, paste0(plot_name, "_data.csv")), row.names = FALSE)
  }
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  ggsave(filename = paste0(plot_name, ".", device = plot_format), 
         plot = p, path = out_dir, width = plot_width, height = plot_height, units = plot_units)

}



