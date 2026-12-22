#plot interferon sensitivity of passaged viruses


library(tidyverse)
library(scales)
library(ggpubr)
library(rstatix)


evolvedPopulationsSensitivity = function(
  raw_dir = "../raw_data_full/7.in_vivo_LAVS/passage10_ifn_sensitivity.csv",
  out_dir = "../final_files/4.in_vitro_lavs/plots/supp_8_allele_frequency_in_vitro/",
  plot_name = "Supp_fig8b_ifn_sensitivity", 
  plot_height = 170,
  plot_width = 150,
  plot_format = "pdf",
  plot_units = "mm"
){

  df = read.csv(raw_dir)

  
  if(!"replica" %in% names(df)){
    df = df |>
      group_by(virus, condition) |>
      mutate(replica = row_number()) |>
      ungroup()
  }

  # Per-replica IFN/mock ratio, then replica-matched normalization to the WT ratio
  mean_df = df |>
    group_by(virus, condition, replica) |>
    summarize(titer = mean(titer, na.rm = TRUE), .groups = "drop") |>
    pivot_wider(names_from = condition, values_from = titer) |>
    mutate(ratio_ifn_ctr = ifn / mock)

  # Replica-matched WT normalization
  wt_refs = mean_df |>
    filter(virus == "WT") |>
    dplyr::select(replica, wt_ratio = ratio_ifn_ctr)

  normalized_df = mean_df |>
    left_join(wt_refs, by = "replica") |>
    mutate(relative_to_wt = ratio_ifn_ctr / wt_ratio)


 # Paired t-test per LAV: IFN/mock ratio vs WT ratio (paired by replica) - are passaged LAVs more IFN-sensitive than WT?
  stat_test = normalized_df |>
    filter(virus != "WT") |>
    pivot_longer(cols = c(ratio_ifn_ctr, wt_ratio),
                 names_to = "test_condition",
                 values_to = "ratio_val") |>
    group_by(virus) |>
    t_test(ratio_val ~ test_condition, paired = TRUE) |>
    adjust_pvalue(method = "BH") |>
    add_significance("p.adj")


  #  Plot 
  y_max = max(normalized_df$relative_to_wt, na.rm = TRUE) * 1.1

  colors = c("WT" = "gray", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f")

  normalized_df = normalized_df |>
    mutate(virus = factor(virus, levels = c("WT", "LAV-4", "LAV-5")))

  p = ggbarplot(normalized_df, x = "virus", y = "relative_to_wt",
                fill = "virus",
                palette = colors,
                add = c("mean_se", "jitter"),
                ylab = "IFN resistance relative to WT",
                xlab = "",
                legend = "none") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.5) +
    stat_pvalue_manual(stat_test,
                       label = "p.adj.signif",
                       x = "virus",
                       y.position = y_max,
                       size = 6) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    theme_pubr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  write.csv(normalized_df, file.path(out_dir, paste0(plot_name, "_data.csv")), row.names = FALSE)

  ggsave(filename = paste0(plot_name, ".", plot_format),
         plot = p, path = out_dir, width = plot_width, height = plot_height, units = plot_units)

  
  
  
  
  
}





