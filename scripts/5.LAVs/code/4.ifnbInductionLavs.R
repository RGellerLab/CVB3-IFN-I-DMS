### To plot IFN induction of the LAVs


library(tidyverse)
library(ggpubr)
library(multcomp)
library(stringr)
library(broom)


ifnInductionLavs = function(
  ct_dir = "../raw_data/7.in_vivo_LAVS/raw_ifnb_induction_lavs.csv", 
  out_dir = "../final_files/5.in_vivo_lavs/fig.6d_ifnb_induction_lavs/",
  plot_name = "fig.6d_ifnb_induction_lavs", 
  plot_height = 8,
  plot_width = 6,
  plot_format = "pdf",
  print_plot_data = TRUE,
  plot_units = "in"){


  # 1. READ AND PREPARE DATA
  df = read.csv(ct_dir) 

  # Calculate Delta Ct (the raw metric for stats)
  mean_exp = df |>  
    group_by(mutant_name, replica, condition) |> 
    summarize(
      mean_ifnb = mean(IFNB, na.rm = TRUE),
      mean_gapdh = mean(GAPDH, na.rm = TRUE), 
      .groups = "drop") |> 
    mutate(delta_ct = mean_ifnb - mean_gapdh)
    
  # Extract WT reference to calculate Fold-Change (2^-ddCt)
  reference_cts = mean_exp %>%
    filter(mutant_name == "WT") %>%
    group_by(condition, replica) %>%
    summarize(ref_delta_ct = mean(delta_ct, na.rm = TRUE), .groups = "drop")

  ddct_df = mean_exp %>%
    left_join(reference_cts, by = c("condition", "replica")) %>%
    mutate(
      delta_delta_ct = delta_ct - ref_delta_ct,
      rel_expression = 2^(-delta_delta_ct),
      mutant_name = factor(mutant_name, levels = c("WT", "LAV-4", "LAV-5", "2A-Y945E", "2B-E1008L"))
    )

  # 2. RUN STATISTICS ON DELTA CT
  # This function performs pairwise comparisons within each condition
  run_full_stats = function(data, cond) {
    sub_df = data %>% filter(condition == cond)
    
    stat_test = sub_df %>%
      t_test(delta_ct ~ mutant_name, p.adjust.method = "BH") %>%
      add_significance() %>%
      mutate(condition = cond) # This column links stats to the plot facets
    
    return(stat_test)
  }

  all_stats = bind_rows(
    run_full_stats(ddct_df, "ctr"),
    run_full_stats(ddct_df, "ifn")
  )

  # 3. SELECT AND POSITION COMPARISONS
  # We filter for the specific stories we want to tell
  selected_comparisons_raw = all_stats %>%
    filter(
      (group1 == "WT" & group2 == "LAV-4") | 
      (group1 == "WT" & group2 == "LAV-5") |
      (group1 == "LAV-4" & group2 == "2A-Y945E") |
      (group1 == "LAV-4" & group2 == "2B-E1008L") |
      (group1 == "LAV-5" & group2 == "2B-E1008L") |
      (group1 == "LAV-5" & group2 == "2A-Y945E"))

  selected_comparisons = selected_comparisons_raw %>%
    group_split(condition) %>%
    map_dfr(~ {
      current_cond = .x$condition[1]
      facet_data = ddct_df %>% filter(condition == current_cond)
      .x %>% add_y_position(
        data = facet_data, 
        formula = rel_expression ~ mutant_name, 
        fun = "max", 
        step.increase = 0.03
      )})
  
  
  # 4. PLOTTING
  colors = c("WT" = "gray", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f", 
             "2A-Y945E" = "#0F4392", "2B-E1008L" = "#A65628")

  p = ggbarplot(
    ddct_df, 
    x = "mutant_name", 
    y = "rel_expression",
    add = c("mean_se", "jitter"),
    facet.by = "condition",
    fill = "mutant_name",
    palette = colors,
    ylab = "Relative IFNB mRNA (Fold Change vs WT)",
    xlab = "Mutant"
  ) +
    # Add the stats (p-values from delta_ct, plotted on fold-change)
    stat_pvalue_manual(
      selected_comparisons, 
      label = "p.adj.signif", 
      tip.length = 0.01,
      hide.ns = TRUE) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray20") +
    #scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    theme_pubr() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.background = element_blank(),
      strip.text = element_text(size = 15, face = "bold"),
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      legend.position = "none"
    )

  # 5. SAVE OUTPUTS
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  ggsave(
    filename = paste0(plot_name, ".", plot_format), 
    plot = p, 
    path = out_dir,
    width = plot_width, 
    height = plot_height, 
    units = plot_units,
    device = plot_format
  )

  if(print_plot_data){
    write.csv(ddct_df, paste0(out_dir, plot_name, ".csv"), row.names = FALSE)
  }
  
}

