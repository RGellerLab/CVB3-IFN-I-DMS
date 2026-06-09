### To analyze IFN sensitivity and plot it 

library(tidyverse)
library(ggpubr)
library(rstatix)

plotValidation = function(
  data_dir = "../raw_data/4.validation_dms/raw_counts_collapsed.csv",
  out_dir = "../final_files/2.validation_DMS/plots/fig.2b_dms_validation/",
  write_plot_data = TRUE,
  plot_data_out_dir = "../final_files/2.validation_DMS/plots/fig.2b_dms_validation/",
  plot_name = "Fig.2b_dms_validation",
  plot_format = "pdf", 
  color_p1 = "#099396", 
  color_p2 = "#ed9c3a", 
  color_p3 = "#bb3e0b",
  plot_width = 12, 
  plot_height =7,
  plot_units = "in",
  paired_test = FALSE
  
){


  df = read.csv(data_dir)

  # gets the mean of the technical replicates based on experiment date and normalizes to green counts in each well
  # Collapse technical replicates and normalize to internal GFP-CVB3
    mean_df = df |> 
      group_by(exp_date, mutant_name, condition, protein, precursor) |> 
      summarize(
        mean_fluo_red = mean(fluo_red, na.rm = TRUE), 
        mean_fluo_green = mean(fluo_green, na.rm = TRUE),
        .groups = "drop") |>
      mutate(norm_fluo = mean_fluo_red / mean_fluo_green) |> 
      select(-mean_fluo_green, -mean_fluo_red) |> 
      pivot_wider(names_from = condition, values_from = norm_fluo) |> 
      mutate(ratio_ifn_ctr = IFN / CTR) 
  
  # 2. Day-Matched WT Normalization
    wt_refs = mean_df |> 
      filter(mutant_name == "WT") |>
      select(exp_date, wt_ratio = ratio_ifn_ctr)

   normalized_df = mean_df |>
    filter(mutant_name != "WT") |>
    left_join(wt_refs, by = "exp_date") |>
    mutate(relative_to_wt = ratio_ifn_ctr / wt_ratio) |>
    mutate(precursor = tolower(trimws(precursor))) |>
    mutate(site_num = as.numeric(str_extract(mutant_name, "\\d+"))) |>
    mutate(display_name = paste0(toupper(protein), "-", mutant_name)) |>
    arrange(precursor, site_num) |>
    mutate(display_name = factor(display_name, levels = unique(display_name))) |>
    mutate(precursor = factor(precursor, levels = c("p1", "p2", "p3")))
    
  
  # 3. Statistics based on argument. 
  # Paired test compare each wt-mut pair in each exp_date. One sample normalizes to thw corresponding wt and compmares to 1
  if(paired_test){
    
    stat_test = normalized_df |>
      pivot_longer(cols = c(ratio_ifn_ctr, wt_ratio), 
                   names_to = "test_condition", 
                   values_to = "ratio_val") |>
      group_by(display_name) |>
      t_test(ratio_val ~ test_condition, paired = TRUE) |>
      add_significance() |>
      filter(p.signif != "ns")
  } else {
    
    stat_test = normalized_df |>
      group_by(display_name) |>
      t_test(relative_to_wt ~ 1, mu = 1) |>
      add_significance() |>
      filter(p.signif != "ns")
  }

  # to place the significance at the same height 
  star_height = max(normalized_df$relative_to_wt, na.rm = TRUE) * 1.10
  
  # Colors for each precursor. can be changed as argunemtns of the fucntion. 
  my_palette = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3)

 p = ggbarplot(normalized_df, x = "display_name", y = "relative_to_wt", 
                fill = "precursor",
                palette = my_palette,
                add = c("mean_se", "jitter"),
                ylab = "Surviving fraction relative to WT",
                xlab = "Mutant") +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
    stat_pvalue_manual(stat_test, 
                       label = "p.signif", 
                       x = "display_name", 
                       y.position = star_height,
                       tip.length = 0,
                      size = 7) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    theme_pubr() + # Apply the base theme FIRST
    theme(
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15, face = "plain"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      strip.background = element_blank(),  
      panel.background = element_blank(),  
      panel.border = element_rect(color = "black", fill = NA), 
      panel.grid = element_blank())                     
    

    

  if(write_plot_data){
    if(!dir.exists(plot_data_out_dir)) dir.create(plot_data_out_dir, recursive = TRUE)
    write.csv(normalized_df, file.path(plot_data_out_dir, paste0(plot_name, "_data.csv")), row.names = FALSE)
  }
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  ggsave(filename = paste0(plot_name, ".", plot_format), 
         plot = p, path = out_dir, device = plot_format, width = plot_width, height = plot_height, units = plot_units)


}


####################################
####################################
####################################

# To plot correlation between Diffsel and Surviving fraction 


plotCorrelationValidationDiffsel = function(
  site_diffsel_dir = "../final_files/1.DMS_analysis/DMS_site_diffsel/DMS_site_differential_selection.csv",
  mut_diffsel_dir = "../final_files/1.DMS_analysis/DMS_mut_diffsel/DMS_mut_diffsel.csv",
  validation_dir = "../final_files/2.validation_DMS/plots/Supp_fig.3_mutants_validation/Supp_fig.3_mutants_validation_data.csv",
  site_or_mut_diffsel = "mut",
  plot_name = "correlation_diffsel_fracsuv",
  out_dir = "../final_files/2.validation_DMS/plots/fig.2c_correlation_diffsel_fracsurv/",
  color_p1 = "#099396", 
  color_p2 = "#ed9c3a", 
  color_p3 = "#bb3e0b",
  plot_width = 12, 
  plot_height =7,
  plot_units = "in", 
  pool_all = FALSE, 
  dels_diffsel_dir = "../final_files/1.DMS_analysis/DMS_dels_diffsel/DMS_dels_mut_diffsel.csv"){
  
 
    
  validation_df = read.csv(validation_dir) |> 
    group_by(mutant_name, protein, precursor, site = site_num) |> 
    summarize(mean_surv = mean(relative_to_wt), .groups = "drop")

  
     
  if(site_or_mut_diffsel == "site"){

    diffsel_df = read.csv(site_diffsel_dir) |> 
      mutate(diffsel_val = ifelse(pos.diffsel > abs(neg.diffsel), pos.diffsel, neg.diffsel)) |> 
      select(site, diffsel_val)
     
    join_key = "site"

  }else{

    diffsel_df = read.csv(mut_diffsel_dir) |> 
      filter(site %in% validation_df$site) |> 
      mutate(mutant_id = paste0(wtAA, site, mutAA)) |> 
      filter(mutant_id %in% validation_df$mutant_name) |> 
      mutate(diffsel_val = rowMeans(across(starts_with("l") & ends_with("diffsel")), na.rm = TRUE)) |> 
      select(mutant_name = mutant_id, diffsel_val)

    dels = validation_df |> filter(grepl("delta", mutant_name))

    dels_diffsel = read.csv(dels_diffsel_dir)|> 
      filter(site %in% dels$site) |> 
      select(site, diffsel_val = diffsel) |>
      mutate(mutant_name = paste0("delta", site)) |> 
      select(-site)

    diffsel_df = bind_rows(diffsel_df, dels_diffsel)
    
    join_key = "mutant_name"
  }


  # joins mean validation + diffsel df 
  joined = left_join(validation_df, diffsel_df, by = join_key)

  if(pool_all == FALSE){
    p = ggscatter(joined, x = "diffsel_val", y = "mean_surv", 
                  color = "precursor", 
                  palette = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3),
                  label = "mutant_name", 
                  repel = TRUE, 
                  font.label = list(size = 10, vjust = 1.5, color = "black", face = "bold"),
                  add = "reg.line", 
                  conf.int = FALSE, 
                  ylab = "Mean Surviving Fraction (Relative to WT)",
                  xlab = paste("DMS Differential Selection (", site_or_mut_diffsel, "level)")) +
      facet_wrap(~precursor, scales = "free_x") + 
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
      stat_cor(aes(color = precursor), method = "pearson", label.x.npc = "left") + 
      theme(
        text = element_text(size = 12, face = "plain"),
        axis.title = element_text(size = 15, face = "plain"),
        strip.background = element_blank(),  
        panel.background = element_blank(),  
        panel.border = element_rect(color = "black", fill = NA), 
        panel.grid = element_blank()  
      )
  } else if(pool_all == TRUE){
    p = ggscatter(joined, x = "diffsel_val", y = "mean_surv", color = "precursor",
                  palette = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3),
                  label = "mutant_name", 
                  repel = TRUE, 
                  font.label = list(size = 8, vjust = 1.5, color = "black"),
                  #add = "reg.line", 
                  conf.int = FALSE, 
                  ylab = "Mean Surviving Fraction (Relative to WT)",
                  xlab = paste("DMS Differential Selection (", site_or_mut_diffsel, "level)")) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
      stat_cor(method = "pearson", label.x.npc = "left") + 
      theme(
        text = element_text(size = 12, face = "plain"),
        axis.title = element_text(size = 15, face = "plain"),
        strip.background = element_blank(),  
        strip.text = element_text(color = "black"),
        panel.background = element_blank(),  
        panel.border = element_rect(color = "black", fill = NA), 
        panel.grid = element_blank()  
      )

  }
  # Export
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  ggsave(plot = p, 
         filename = file.path(out_dir, paste0(plot_name, ".pdf")), 
         device = "pdf", , height = plot_height, width = plot_width, units = plot_units)




}


