### To analazy and plot the qPCR data IFNB and GAPDH 

########### Change colors and think whether to color by phenotype (sensitigve or resistant) Sleepy so continue tomorrow 


library(tidyverse)
library(ggpubr)
library(multcomp)
library(stringr)
library(broom)


analyzeIfnQpcr = function(
  ct_dir = "../raw_data/6.characterization_picked_mutants/raw_data_ifnb_qpcr.csv", 
  out_dir = "../final_files/4.characterization_mutants/plots/fig.4a_ifnb_rel_expression",
  plot_name = "relative_expression_ifnb_in_vitro", 
  plot_height = 10,
  plot_width = 5,
  plot_format = "pdf",
  mutants_info_path = "4.characterization_mutants/generic_files/characterization_mutants_info.csv",
  print_plot_data = TRUE,
  plot_units = 'in',
  order_muts =c( "VP4-N18R","VP1-G837N","2A-D902S","2A-P924F","2A-Y945E","2B-E1008L",
  "2C-K1359H","3A-K1468W","3B-K1528T","3C-T1660W", "2A-delta859", "WT","mock", "3A-E1461D"),
  resistant_color = "#DD1717",
  sensitive_color = "#0F4392"
){



  # 1. read the df
  df = read.csv(ct_dir) |> 
    mutate(
      mut_pos = as.numeric(str_extract(mutant_name, "\\d+(?=[a-zA-Z]*$)")),
      mut_pos = replace_na(mut_pos, 0),
      mutant_name = if_else(tolower(mutant_name) == "wt", "WT", paste0(toupper(protein), "-", mutant_name))
    )
  
  # Info of the mutants to plot 
  info = read.csv(mutants_info_path) |> 
    mutate(mutant_name = paste0(protein, "-", mutant_name)) |> 
    dplyr::select(mutant_name, phenotype)
  
  # calculate delta ct 
  mean_exp_date = df |>  
    group_by(mutant_name, mut_pos, exp_id, condition, protein) |> 
    summarize(
      mean_ifnb = mean(IFNB, na.rm = TRUE),
      mean_gapdh = mean(GAPDH, na.rm = TRUE), .groups = "drop") |> 
    mutate(delta_ct = mean_ifnb - mean_gapdh)
    
  # extract wt reference and do fold-change
  reference_cts = mean_exp_date %>%
    filter(mutant_name == "WT") %>%
    group_by(condition, exp_id) %>%
    summarize(ref_delta_ct = mean(delta_ct, na.rm = TRUE), .groups = "drop")

  ddct_df = mean_exp_date %>%
    left_join(reference_cts, by = c("condition", "exp_id")) %>%
    mutate(
      delta_delta_ct = delta_ct - ref_delta_ct,
      rel_expression = 2^(-delta_delta_ct)) |> 
    left_join(info)
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  if(print_plot_data){write.csv(ddct_df, paste0(out_dir, plot_name, ".csv"), row.names = FALSE)}

  # sort muts according to proteome position
  level_order = order_muts
  ddct_df$mutant_name = factor(ddct_df$mutant_name, levels = level_order)


 # Helper function to run statistics 
  run_stats = function(df, cond) {
  sub_df = df %>% filter(condition == cond)
  
  # Ensure WT is the baseline
  sub_df$mutant_name = relevel(factor(sub_df$mutant_name), ref = "WT")
  
  # model that considers paired wt-mut as they werre done in different dates
  fit = aov(delta_ct ~ mutant_name + exp_id, data = sub_df)
  
  # Dunnett test on each mutant 
  dunnett_res = summary(glht(fit, linfct = mcp(mutant_name = "Dunnett")))
  
  # extract the p values and data
  tested_mutants = levels(sub_df$mutant_name)[levels(sub_df$mutant_name) != "WT"]
  p_values_raw = as.numeric(dunnett_res$test$pvalues)
  
  # cretaes the df with the results 
  stats_df = data.frame(
    mutant_name = tested_mutants,
    p.value = p_values_raw,
    condition = cond,
    stringsAsFactors = FALSE
  )
  return(stats_df)
}
  
# run stats for ctr and ifn 
stat_results = bind_rows(
  run_stats(ddct_df, "ctr"),
  run_stats(ddct_df, "ifn")
) %>%
  mutate(p.signif = case_when(
    p.value < 0.001 ~ "***",
    p.value < 0.01  ~ "**",
    p.value < 0.05  ~ "*",
    TRUE            ~ "ns"
  ))
  # Gets the y position for the p-values labels 
  y_pos_table = ddct_df %>%
    group_by(condition) %>%
    summarise(y_max = max(rel_expression, na.rm = TRUE) * 1.15, .groups = "drop")

  final_labels = stat_results %>%
    left_join(y_pos_table, by = "condition") |> 
    filter(p.signif != "ns")

  colors = c("resistant" = resistant_color, "sensitive" = sensitive_color)
# plot the thing 
  p = ggbarplot(ddct_df, 
          x = "mutant_name", 
          y = "rel_expression",
          fill = "phenotype",
          add = c("mean_se", "jitter"),
          facet.by = "condition",
          palette = colors,
          ylab = "Relative IFNB mRNA (Fold Change vs WT)",
          xlab = "Mutant") +
  # Map the significance labels manually
  geom_text(data = final_labels, 
            aes(label = p.signif, x = mutant_name, y = y_max), 
            vjust = 0, size = 4.5) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))+
    scale_x_discrete(drop = FALSE, labels = function(x) ifelse(grepl("dummy", x), "", x)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray20") +
  theme_pubr() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
        #legend.position = "none",
      strip.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  
  
  
  if(plot_name != "") {
  ggsave(filename = paste0(out_dir, plot_name, ".", plot_format), 
         plot = p, width = plot_width, height = plot_height, units = plot_units)
  }
  
  
}

