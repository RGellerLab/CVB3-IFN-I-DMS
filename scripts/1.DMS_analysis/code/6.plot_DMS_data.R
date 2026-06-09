## Plotting scripts for DMS analysis part 

library(ggplot2)
library(ggpubr)
library(tidyverse)

if(!require("GGally")){
  install.packages("GGally")
}

#############################################
#############################################
############################################

# To plot fraction of amino acids for each region 
plotFractionAA = function(
  stats_dir = "../final_files/1.DMS_analysis/DMS_stats", 
  color_control = "#999999",
  color_interferon = "#E64B35",
  plot_style = "bar_plot",
  out_dir_plot = "../final_files/1.DMS_analysis/plots/fig.1b_fraction_AA/", 
  save_plot_data = TRUE,
  out_dir_plot_data = "../final_files/1.DMS_analysis/plots/fig.1b_fraction_AA/",
  plot_name = "Fig.1b_fraction_AA", 
  plot_format = "pdf",
  plot_width = 8, 
  plot_height = 5){


  ## gather data since they're in different files 
  
  file_list = list.files(stats_dir, full.names = TRUE)

  all_data = map(file_list, \(file){

    region = sub("^([a-zA-Z0-9]+).*", "\\1", basename(file))

    read.csv(file) |> 
      filter(parameter == "frct.aa") |> 
      select(contains("passage2")) |> 
      rename_with(~ gsub("L(\\d+)_control_passage2", paste0(region, "_control_L\\1"), .x)) |>
      rename_with(~ gsub("L(\\d+)_interferon_passage2", paste0(region, "_ifn_L\\1"), .x))

  }) |> 
    list_cbind()

  # DF with all data to plot 
  plot_ready = all_data |> 
  pivot_longer(cols = everything(), 
               names_to = c("region", "treatment", "library"), 
               names_sep = "_")
  
  # save data to plot if wanted
  if(save_plot_data)
    {
    if(!dir.exists(out_dir_plot_data)) dir.create(out_dir_plot_data, recursive = TRUE)
    
      write.csv(plot_ready, 
                file = file.path(out_dir_plot_data, 
                paste0(plot_name, "_data.csv")), 
                row.names = FALSE)
    }


    if(plot_style == "bar_plot")
    {
    p = ggbarplot(plot_ready, x = "treatment", y = "value", 
              add = c("mean_se", "jitter"), 
              facet.by = "region", 
              fill = "treatment",
              width = 0.9,
              palette = c(color_control, color_interferon),
              title = "Reduction in frct.aa", 
              ylab = "Average fraction of amino acids", 
              xlab = "Condition",
            legend = "none") +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15)))+
      stat_compare_means(method = "t.test", paired = TRUE, label = "p.signif", label.x = 1.5,
                         label.y = max(plot_ready$value) * 1.1)
    }
  
  else if(plot_style == "paired_plot")
    {
      p = ggpaired(plot_ready, x = "treatment", y = "value", id = "library",
                color = "treatment", 
                line.color = "gray", 
                line.size = 0.4, 
                legend = "none",
                point.size = 2,
                facet.by = "region", 
                palette = c(color_control, color_interferon)) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.15)))+
        stat_compare_means(method = "t.test", paired = TRUE, label = "p.signif", label.x = 1.5)
    }

      
  p = p + theme(
    strip.background = element_blank(), 
    strip.text = element_text(face = "bold", size = 12),
    panel.border = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(color = "black"),
    panel.spacing = unit(0, "lines"), 
    strip.placement = "outside"
  )
      
  if(!dir.exists(out_dir_plot)) dir.create(out_dir_plot, recursive = TRUE)
  
  ggsave(filename = paste0(plot_name, ".", plot_format), 
         plot = p, path = out_dir_plot, device = plot_format, width = plot_width, height = plot_height)



  
}



#############################################
#############################################
#############################################


# To plot site differential selection across the proteome
# Requires: picked_mutants.csv; p1p2p3_site_table.csv (annotation of each site of CVB3)

plotSiteDiffSel = function(
  site_diffsel_path = "../final_files/1.DMS_analysis/DMS_site_diffsel/DMS_site_differential_selection.csv",
  picked_muts_path = "1.DMS_analysis/generic_files/picked_mutants.csv",
  cvb3_annotation_path = "./1.DMS_analysis/generic_files/p1p2p3_site_table.csv",
  color_p1 = "#099396",
  color_p2 = "#ed9c3a",
  color_p3 = "#bb3e0b",
  out_dir_plot = "../final_files/1.DMS_analysis/plots/fig.1c_site_diffsel/",
  plot_name = "Fig.1c_Site_differential_selection", 
  plot_format = "pdf", 
  print_significant = FALSE){

  
  
  annotation = read.csv(cvb3_annotation_path) |> 
    select(site, protein) %>% mutate(protein = tolower(protein)) %>% 
    mutate(precursor = case_when(
    site %in% 1:851 ~ "p1",
    site %in% 852:1429 ~ "p2",
    site %in% 1430:2185 ~ "p3"))

  picked_muts = read.csv(picked_muts_path)
  diffsel = read.csv(site_diffsel_path) |> 
    left_join(annotation, by = c("site", "precursor"))|> 
    group_by(precursor) 
  



  # Find thresholds for the regions 
  
  # 1. Calculate the "Master" P2 values (based on all of P2)
  p2_stats = diffsel %>%
    filter(precursor == "p2") %>%
    summarise(
      pos_val = mean(pos.diffsel, na.rm = TRUE) + 2 * sd(pos.diffsel, na.rm = TRUE),
      neg_val = mean(neg.diffsel, na.rm = TRUE) - 2 * sd(neg.diffsel, na.rm = TRUE)
    )

  # 2. Create the P2 POSITIVE segment (Full span)
  p2_pos_segment = data.frame(
    precursor = "p2",
    threshold_key = "p2_pos",
    pos_threshold = p2_stats$pos_val,
    neg_threshold = NA,
    x_start = min(diffsel$site[diffsel$precursor == "p2"]),
    x_end = max(diffsel$site[diffsel$precursor == "p2"])
  )

  # 3. Create the 2a NEGATIVE segment (Full P2 value, but 2a coordinates)
  p2_2a_neg_segment = data.frame(
    precursor = "p2",
    threshold_key = "p2_2a_neg",
    pos_threshold = NA,
    neg_threshold = p2_stats$neg_val, # Using the MASTER P2 value here
    x_start = min(diffsel$site[diffsel$precursor == "p2" & diffsel$protein == "2a"]),
    x_end = max(diffsel$site[diffsel$precursor == "p2" & diffsel$protein == "2a"])
  )

  # 4. Create the 2b/2c NEGATIVE segment (Calculated only on 2b/2c as before)
  p2_2bc_neg_segment = diffsel %>%
    filter(precursor == "p2", protein %in% c("2b", "2c")) %>%
    summarise(
      pos_threshold = NA,
      neg_threshold = mean(neg.diffsel, na.rm = TRUE) - 2 * sd(neg.diffsel, na.rm = TRUE),
      x_start = min(site),
      x_end = max(site)
    ) %>%
    mutate(precursor = "p2", threshold_key = "p2_2bc_neg")

  # 5. P1 and P3 (Standard)
  p1p3_thresholds = diffsel %>%
    filter(precursor %in% c("p1", "p3")) %>%
    group_by(precursor) %>%
    summarise(
      pos_threshold = mean(pos.diffsel, na.rm = TRUE) + 2 * sd(pos.diffsel, na.rm = TRUE),
      neg_threshold = mean(neg.diffsel, na.rm = TRUE) - 2 * sd(neg.diffsel, na.rm = TRUE),
      x_start = min(site),
      x_end = max(site)
    ) %>%
    mutate(threshold_key = precursor)

  # Combine all
  threshold_df = bind_rows(p1p3_thresholds, p2_pos_segment, p2_2a_neg_segment, p2_2bc_neg_segment)
  rm(p1p3_thresholds, p2_pos_segment, p2_2a_neg_segment, p2_2bc_neg_segment)
  

  ## Start prepping for plot 

  # Get protein coordinates
  protein_coordinates = diffsel %>%
  group_by(protein) %>%
  summarise(start_site = min(site), end_site = max(site)) %>%
  ungroup()

  # Mark the picked mutants and directionality of diffsel
  ####### Find the significant sites in diffsel data

  # Step 1: Compute significant POSITIVE sites
  # Every P2 site uses the global P2 positive threshold
  significant_pos = diffsel %>%
    mutate(threshold_key = case_when(
      precursor == "p2" ~ "p2_pos",
      TRUE ~ precursor
    )) %>%
    left_join(threshold_df, by = c("precursor", "threshold_key")) %>%
    filter(pos.diffsel > pos_threshold) %>%
    mutate(threshold_reached = "pos")

  # Step 2: Compute significant NEGATIVE sites
  # P2 is split: 2a uses the P2-wide value, 2b/2c uses its specific value
  significant_neg = diffsel %>%
    mutate(threshold_key = case_when(
      precursor == "p2" & protein == "2a" ~ "p2_2a_neg",
      precursor == "p2" & protein %in% c("2b", "2c") ~ "p2_2bc_neg",
      TRUE ~ precursor
    )) %>%
    left_join(threshold_df, by = c("precursor", "threshold_key")) %>%
    filter(neg.diffsel < neg_threshold) %>%
    mutate(threshold_reached = "neg")

  # Step 3: Combine
  significant = bind_rows(significant_pos, significant_neg) %>%
    select(-threshold_key) %>%
    group_by(site, precursor) %>%
    slice_max(order_by = case_when(
      threshold_reached == "pos" ~ pos.diffsel,
      threshold_reached == "neg" ~ abs(neg.diffsel)
    ), with_ties = FALSE) %>%
    ungroup() %>% 
    select(-x_start, -x_end)
    
    rm(significant_pos, significant_neg)
  
  if(print_significant){
    sig_to_write = significant |> 
      dplyr::select(site, precursor, protein, threshold_reached) 
    write.csv(sig_to_write, paste0(out_dir_plot, "DMS_significant_sites.csv"), row.names = FALSE)}
  
  
  validated_mutants = picked_muts |> 
    left_join(significant, by=c("precursor", "site", "protein")) |> 
    filter(!is.na(threshold_reached)) %>% filter(!str_detect(mutant_name,"delta")) # Remove the deletions because theyre significant at the mut level 
  
  # ## Remove sites below median of the region 
  #   diffsel = diffsel |> 
  #   mutate(
  #     pos.diffsel = case_when(pos.diffsel<median(pos.diffsel)~ NA, T ~ pos.diffsel),
  #     neg.diffsel = case_when(neg.diffsel>median(neg.diffsel)~ NA, T ~ neg.diffsel))

  # Add zero to the na values to make the plot look smoother 
  diffsel$pos.diffsel[is.na(diffsel$pos.diffsel)] = 0
  diffsel$neg.diffsel[is.na(diffsel$neg.diffsel)] = 0  

  p = ggplot(diffsel, aes(x = site, color = precursor)) +
    # 1. Baseline at 0 (Added this layer)
    geom_hline(yintercept = 0, color = "gray40", linewidth = 0.5) +
    
    # 2. Main selection lines
    geom_line(aes(y = neg.diffsel), linewidth = 0.5) +
    geom_line(aes(y = pos.diffsel), linewidth = 0.5) +
    
    # 3. Add thresholds 
    geom_segment(data = threshold_df, 
                 aes(x = x_start, xend = x_end, 
                     y = pos_threshold, yend = pos_threshold), 
                 linetype = "dashed", linewidth = 0.6, color = "black", inherit.aes = FALSE) +
    geom_segment(data = threshold_df, 
                 aes(x = x_start, xend = x_end, 
                     y = neg_threshold, yend = neg_threshold), 
                 linetype = "dashed", linewidth = 0.6, color = "black", inherit.aes = FALSE) +
    
    # 4. Add validation points 
    geom_point(data = validated_mutants, 
               aes(y = ifelse(threshold_reached == "neg", neg.diffsel, pos.diffsel)), 
               size = 2, stroke = 1, shape = 21, fill = "white") +
    
    # 5. Add site labels (Conditional vjust for neg or pos)
    geom_text(data = validated_mutants, 
              aes(x = site,   
                  y = ifelse(threshold_reached == "neg", neg.diffsel, pos.diffsel), 
                  label = site,
                  # Push labels up for positive, down for negative
                  vjust = ifelse(threshold_reached == "neg", 2.2, -1.0)), 
              hjust = 0.5, 
              size = 3, 
              color = "black",
              inherit.aes = FALSE) +
    
    # 6. Protein Boundaries
    geom_vline(data = protein_coordinates, aes(xintercept = start_site), 
               linetype = "dotted", color = "gray60", linewidth = 0.4) +
    
    # 7. Styling
    scale_color_manual(values = c("p1" = color_p1, 
                                  "p2" = color_p2, 
                                  "p3" = color_p3)) +
    theme_pubr() +
    theme(
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15, face = "plain"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 12),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      #panel.border = element_rect(colour = "black", fill = NA, size = 0.5), # Adds frame
      legend.position = "none"
    ) +
    labs(x = "Site in CVB3 Proteome", y = "Differential Selection", color = "Precursor")

  # Save the plot
  if(!dir.exists(out_dir_plot)) dir.create(out_dir_plot, recursive = TRUE)
  
  ggsave(filename = paste0(plot_name, ".", plot_format), 
         path = out_dir_plot, 
         plot = p, device = plot_format, units = "mm", height = 130, width = 250)



}


#############################################
#############################################
#############################################

# To plot IFN dose response curve of WT CVB3

plotIfnCurve = function(
  out_dir = "../final_files/1.DMS_analysis/plots/supp_1/",
  plot_name = "Supp_fig1a",
  data_dir = "../raw_data/2.dose_response_curve_ifn/ifn_curve_wt.csv",
  plot_format = "pdf",
  plot_width = 4.5,
  plot_height = 3
  ){


    df = read.csv(data_dir)

    control_mean = mean(df$counts[df$ifn_concentration == 0], na.rm = TRUE)
    threshold = control_mean * 0.3
    
    # Create the Plot with ggpubr
    p = ggline(df, 
               x = "ifn_concentration", 
               y = "counts", 
               add = "mean_se",      
               shape = 19,            
               color = "black",      
               numeric.x.axis = TRUE,  
               size = 0.8) +
      labs(
        x = expression(paste("IFN-", beta, " Concentration (U/mL)")),
        y = "CVB3-mCherry positive cells",
        title = "Dose-Response Curve of CVB3 WT"
      ) +
      geom_hline(yintercept = threshold, 
                 linetype = "dashed", 
                 color = "red") +   
      annotate("text", 
               x = max(df$ifn_concentration, na.rm = TRUE), 
               y = threshold, 
               label = "70% reduction", 
               hjust = 1.1, vjust = -1.5, 
               color = "black", size = 4) +
      theme_minimal(base_size = 9) +  
      theme(
        panel.grid = element_blank(),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        axis.text = element_text(color = "black", size = 12),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 10)
      )
  
    if (out_dir != "" && !dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    
    save_path = file.path(out_dir, paste0(plot_name, "_cvb3_ifn_curve.", plot_format))
    
    ggsave(
      filename = save_path, 
      plot = p, 
      device = plot_format, 
      width = plot_width, 
      height = plot_height
    )

}



#############################################
#############################################
#############################################

plotDMSpopulationReduction = function(
  method = "plaque_assay", # or qpcr
  plot_name = "Supp_fig1b" ,
  out_dir = "../final_files/1.DMS_analysis/plots/supp_1/",
  data_dir = "../raw_data/3.reduction_DMS_populations/reduction_dms_populations_qpcr.csv",
  control_color = "#999999",
  interferon_color = "#E64B35",
  plot_width = 5,
  plot_height = 3){

  df_raw = read.csv(data_dir)
  
  # 1. Identify Target Column and Pre-process
  if(method == "qpcr"){
    y_col = "copies_ul"
    y_label = "Genome Copies/uL"
    
    # Collapse technical replicates for qPCR to allow 1:1 pairing for t-test
    df = df_raw %>%
      group_by(region, library, condition) %>%
      summarise(y_val = mean(copies_ul, na.rm = TRUE), .groups = "drop") %>%
      arrange(region, condition, library)
    
  } else {
    y_col = "pfu_ml"
    y_label = "PFU/mL"
    
    # For plaque assay, we assume data is already 1 row per library/condition
    df = df_raw %>%
      rename(y_val = !!sym(y_col)) %>%
      arrange(region, condition, library)
  }


  df_reduction = df %>%
    pivot_wider(id_cols = c(region, library), names_from = condition, values_from = y_val) %>%
    group_by(region) %>%
    summarise(
      mean_ctr = mean(ctr, na.rm = TRUE),
      mean_ifn = mean(ifn, na.rm = TRUE),
      reduction_text = paste0(round(100 * (1 - mean_ifn / mean_ctr)), "% mean reduction"),
      .groups = 'drop')
  
  
  df$condition = factor(df$condition, levels = c("ctr", "ifn"))
  df$region = factor(df$region, levels = c("p1", "p2", "p3"))
  df$log_y = log10(df$y_val)


  p = ggbarplot(df, 
                x = "region", 
                y = "y_val", 
                add = "mean_se",
                fill = "condition", 
                palette = c(control_color, interferon_color), 
                position = position_dodge(0.8),
                base = 1e5) + 
    geom_point(aes(group = condition), 
               position = position_dodge(0.8), 
               color = "black", size = 1.5) +
    scale_y_log10(
      expand = expansion(mult = c(0, 0.2)),
      labels = scales::trans_format("log10", scales::math_format(10^.x))) +
    stat_compare_means(aes(y = log_y, group = condition), 
                       method = "t.test", 
                       paired = TRUE, 
                       label = "p.signif")+ 
    geom_text(data = df_reduction,
              aes(x = region, 
                  y = mean_ctr * 10, 
                  label = reduction_text),
              inherit.aes = FALSE,
              size = 3, vjust = -3) +
    labs(y = y_label, x = "Precursor region", title = plot_name) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.text.x = element_text(size = 11, face = "bold", color = "black"),
      legend.position = "top")
  
    if (out_dir != "" && !dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    save_path = file.path(out_dir, paste0(plot_name, "_", method, ".pdf"))
    ggsave(save_path, plot = p, width = plot_width, height = plot_height)
    

}





#############################################
#############################################
#############################################

# To plot correlation between replicas of the differential selection either mut or site level
plotCorrelationDiffsel = function(
  mut_or_site = "mutation_level", 
  correlation_type = "pearson",
  diffsel_dir = "../final_files/1.DMS_analysis/DMS_site_diffsel/DMS_site_differential_selection_replicates.csv", 
  plot_name = "Supp_fig1a_mutation_level_correlation",
  color_p1 = "#099396", 
  color_p2 = "#ed9c3a", 
  color_p3 = "#bb3e0b",
  out_dir = "../final_files/1.DMS_analysis/plots/supp_1_correlations/"){
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  if(mut_or_site == "mutation_level"){

    df = read.csv(diffsel_dir)
    replica_cols = names(df)[grepl("l[1-3]", names(df))]

    
    # 1. Create pairs (L1 vs L2, L2 vs L3, etc)
    df_pairs = df %>%
      select(precursor, site, wtAA, mutAA, all_of(replica_cols)) %>%
      pivot_longer(cols = all_of(replica_cols), names_to = "rep_x", values_to = "val_x") %>%
      inner_join(
        df %>% pivot_longer(cols = all_of(replica_cols), names_to = "rep_y", values_to = "val_y"),
        by = c("precursor", "site", "wtAA", "mutAA"), 
        relationship = "many-to-many"
      ) %>%
      filter(rep_x < rep_y)

# 2. Use standard ggplot faceting
  p = ggplot(df_pairs, aes(x = val_x, y = val_y, color = precursor)) +
        geom_point(alpha = 0.5, size = 0.2) +
        stat_cor(method = correlation_type, color = "black", size = 3, label.sep = "\n") + 
        facet_grid(precursor ~ rep_x + rep_y) + 
        scale_color_manual(values = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3)) +
        theme_pubr() +
        theme(
          legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5),
          panel.grid = element_blank() # Clean background as requested
        ) +
        labs(
          title = plot_name, 
          x = "Mutation level differential selection replica A", 
          y = "Mutation level differential selection replica B"
        )
      ggsave(p, filename = paste0(plot_name, ".pdf"), path = out_dir, width = 250, height = 150, units = "mm")

  }
  
  else if(mut_or_site == "site_level"){


    df = read.csv(diffsel_dir) |> 
      mutate(precursor = case_when(
    site %in% 1:851 ~ "p1",
    site %in% 852:1429 ~ "p2",
    site %in% 1430:2185 ~ "p3"))

    pos_cols = names(df)[grepl("L[1-3].site.pos", names(df), ignore.case = TRUE)]
    neg_cols = names(df)[grepl("L[1-3].site.neg", names(df), ignore.case = TRUE)]


    
    # Helper function to not repeat twice the ggplot code 
    make_cor_plot = function(data, cols, type_label) {
      df_pairs = data %>%
        select(precursor, site, all_of(cols)) %>%
        pivot_longer(cols = all_of(cols), names_to = "rep_x", values_to = "val_x") %>%
        inner_join(
          data %>% pivot_longer(cols = all_of(cols), names_to = "rep_y", values_to = "val_y"),
          by = c("precursor", "site"), relationship = "many-to-many"
        ) %>%
        filter(rep_x < rep_y)
      
      ggplot(df_pairs, aes(x = val_x, y = val_y, color = precursor)) +
      geom_point(alpha = 0.4, size = 0.8) + # Sites are fewer than mutations, can use larger points
      stat_cor(method = correlation_type, color = "black", size = 3.5) + 
      facet_grid(precursor ~ rep_x + rep_y) + 
      scale_color_manual(values = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3)) +
      theme_pubr() +
      theme(
        legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, size = 0.5),
        panel.grid = element_blank()
      ) +
      labs(title = paste("Site Correlation -", type_label),
           x = paste(type_label, "site differential selection replica A"), 
           y = paste(type_label, "site differential selection replica B"))
    }

    p_pos = make_cor_plot(df, pos_cols, "Positive")
    p_neg = make_cor_plot(df, neg_cols, "Negative")

    if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
    ggsave(p_pos, filename = paste0(plot_name, "_positive.pdf"), path = out_dir, width = 250, height = 150, units = "mm")
    ggsave(p_neg, filename = paste0(plot_name, "_negative.pdf"), path = out_dir, width = 250, height = 150, units = "mm")

    }
 
  
  
}



#############################################

# To plot correlation between replicas of the differential selection either mut or site level
plotCorrelationMFE = function(
  mut_or_site = "mutation_level", 
  correlation_type = "pearson",
  mfe_dir = "../intermediate_files/1.DMS_analysis_intermediate/corrected_mutmfe_by_syn/mut_mfe_syn_corrected.csv", 
  plot_name = "Supp_fig1a_mutation_level_correlation_MFE",
  color_p1 = "#099396", 
  color_p2 = "#ed9c3a", 
  color_p3 = "#bb3e0b",
  out_dir = "../final_files/1.DMS_analysis/plots/supp_1_correlations/"){
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  

  get_pairs = function(data, cols, join_keys) {
    long = data %>%
      select(all_of(join_keys), all_of(cols)) %>%
      pivot_longer(cols = all_of(cols), names_to = "rep", values_to = "val") %>%
      filter(!is.na(val))
    
    long %>%
      inner_join(long, by = join_keys, suffix = c("_x", "_y"), relationship = "many-to-many") %>%
      filter(rep_x < rep_y) %>%
      # Ensure we only compare same condition (e.g., control vs control)
      filter(sub(".*\\.", "", rep_x) == sub(".*\\.", "", rep_y)) %>%
      # Clean up labels for the plot (L1.c instead of L1.control.mfe)
      mutate(across(c(rep_x, rep_y), ~gsub(".mfe|.site|.pos|.neg", "", .)))
  }



  if(mut_or_site == "mutation_level"){

    df = read.csv(mfe_dir)
    
    # 1. Create pairs (L1 vs L2, L2 vs L3, etc)
    replica_cols = names(df)[grepl("l[1-3].[ci]", names(df), ignore.case = TRUE)]
    
    df_pairs = get_pairs(df, replica_cols, c("precursor", "site", "wtAA", "mutAA"))
   
    p = ggplot(df_pairs, aes(x = val_x, y = val_y, color = precursor)) +
        geom_point(alpha = 0.5, size = 0.2) +
        stat_cor(method = correlation_type, color = "black", size = 3, label.sep = "\n") + 
        facet_grid(precursor ~ rep_x + rep_y) + 
        scale_color_manual(values = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3)) +
        theme_pubr() +
        theme(
          text = element_text(size = 8, face = "plain"),
          axis.title = element_text(size = 10, face = "bold"),
          legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5),
          panel.grid = element_blank()
        ) +
        labs( 
          x = "Mutation level MFE replica A", 
          y = "Mutation level MFE replica B"
        )
      ggsave(p, filename = paste0(plot_name, ".pdf"), path = out_dir, width = 250, height = 150, units = "mm")

  }
  
  else if(mut_or_site == "site_level"){

    df = read.csv(mfe_dir) %>%
      mutate(precursor = case_when(
        site %in% 1:851 ~ "p1",
        site %in% 852:1429 ~ "p2",
        site %in% 1430:2185 ~ "p3"
      )) |> group_by(site, precursor) |> 
      summarize(across(c(l1.c, l2.c, l3.c, l1.i, l2.i, l3.i), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

    replica_cols = names(df)[grepl("l[1-3].[ci]", names(df), ignore.case = TRUE)]
    df_pairs = get_pairs(df, replica_cols, c("precursor", "site"))
      
    p.site = ggplot(df_pairs, aes(x = val_x, y = val_y, color = precursor)) +
      geom_point(alpha = 0.4, size = 0.8) + # Sites are fewer than mutations, can use larger points
      stat_cor(method = correlation_type, color = "black", size = 3.5) + 
      facet_grid(precursor ~ rep_x + rep_y) + 
      scale_color_manual(values = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3)) +
      theme_pubr() +
      theme(
        legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, size = 0.5),
        panel.grid = element_blank()
      ) +
      labs(title = "MFE site-level correlation",
           x = "site MFE replica A", 
           y = "site MFE replica B")
    
    ggsave(p.site, filename = paste0(plot_name, "_site_MFE.pdf"), path = out_dir, width = 250, height = 150, units = "mm")
   
    
  }

  
    
}
 
  
