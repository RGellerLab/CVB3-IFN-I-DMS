### TO perform the fitness analysis 

library(tidyverse)
library(ggpubr)


plotCorrelationMFEs_conditions = function(
  mfe_dir = "../intermediate_files/1.DMS_analysis_intermediate/corrected_mutmfe_by_syn/mut_mfe_syn_corrected.csv",
  site_or_mut_mfe = "mut",
  min_muts_per_site = 4,
  plot_name = "Fig.3a_correlation_MFE_ctr_ifn",
  out_dir = "../final_files/3.fitness/plots/fig.3a_correlation_MFE_ctr_ifn/",
  color_p1 = "#099396", 
  color_p2 = "#ed9c3a", 
  color_p3 = "#bb3e0b",
  write_plot_data = TRUE,
  out_dir_plot_data = "../final_files/3.fitness/plots/fig.3a_correlation_MFE_ctr_ifn/",
  plot_width = 12, 
  plot_height = 5, 
  plot_units = "in"){

  # load data and remove useless cols and filter muts for which there is only one daya point
  df = read.csv(mfe_dir) |> 
    select(-wtAA, -mutAA)

  df_quality = df |> 
    filter(
      rowSums(!is.na(pick(l1.c, l2.c, l3.c))) >= 2,
      rowSums(!is.na(pick(l1.i, l2.i, l3.i))) >= 2
    )
  
  
  # PRocess based on site or mut (site gets avg of site and then across reps and mut only gets avg across reps)
  if(site_or_mut_mfe == "site"){
    # filter sites for whcih there are less than X muts 
    plot_df = df_quality |> 
      group_by(site, precursor) |> 
      filter( n() >= min_muts_per_site) |>  
      summarize(
        control = mean(rowMeans(pick(l1.c, l2.c, l3.c), na.rm = TRUE), na.rm = TRUE),
        interferon = mean(rowMeans(pick(l1.i, l2.i, l3.i), na.rm = TRUE), na.rm = TRUE),
        .groups = "drop"
      )
    
    x_lab = "Avg Site MFE - Mock"
    y_lab = "Avg Site MFE Interferon"
    
  } else {
    
    plot_df = df_quality |> 
      mutate(
        control = rowMeans(across(c(l1.c, l2.c, l3.c)), na.rm = TRUE),
        interferon = rowMeans(across(c(l1.i, l2.i, l3.i)), na.rm = TRUE)) |> 
      select(site, precursor, control, interferon)
    
    x_lab = "Avg mut MFE - Mock"
    y_lab = "Mutation MFE - Interferon"
  }

  # The plot 
  p = ggscatter(plot_df, x = "control", y = "interferon",
                color = "precursor", 
                palette = c("p1" = color_p1, "p2" = color_p2, "p3" = color_p3),
                #add = "reg.line", 
                conf.int = FALSE, 
                size = 1, alpha = 0.4, 
                xlab = x_lab, ylab = y_lab) +
    facet_wrap(~precursor) + 
    stat_cor(aes(color = precursor), method = "pearson", label.x.npc = "left") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40")+
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40")+
    theme(
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      strip.background = element_blank(),
      panel.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA),
      panel.grid = element_blank()
    )
  
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  if(write_plot_data){
    if(!dir.exists(out_dir_plot_data)) dir.create(out_dir_plot_data, recursive = TRUE)
    write.csv(plot_df, file.path(out_dir_plot_data, paste0(plot_name, "_", site_or_mut_mfe, ".csv")), row.names = FALSE)
  }

  ggsave(plot = p, 
         filename = file.path(out_dir, paste0(plot_name, "_", site_or_mut_mfe, ".pdf")), 
         device = "pdf", height = plot_height, width = plot_width, units = plot_units)

}

######################################################
######################################################
######################################################


# To plot distribution of MFEs in the three precursors

plotDistributionMFE = function(
  mfe_dir = "../intermediate_files/1.DMS_analysis_intermediate/corrected_mutmfe_by_syn/mut_mfe_syn_corrected.csv",
  site_or_mut_mfe = "site",
  min_muts_per_site = 4,
  out_dir = "../final_files/3.fitness/plots/fig.3b_distribution_MFEs/",
  color_mock = "grey70",
  color_ifn = "#4361ee",
  plot_width = 10, 
  plot_height = 6, 
  statistics = TRUE, 
  plot_type = c("density", "ecdf", "delta_ecdf"),
  plot_name = "Fig.3b_distribution_MFE_ctr_ifn") {
  
  plot_type  = match.arg(plot_type)

  
  # Read an filter as above
  raw_df = read.csv(mfe_dir) |> select(-wtAA, -mutAA) 
  df_quality = raw_df |> 
    filter(rowSums(!is.na(pick(l1.c, l2.c, l3.c))) >= 2,
           rowSums(!is.na(pick(l1.i, l2.i, l3.i))) >= 2)
  
  # process site or mut 

  if(site_or_mut_mfe == "site"){
    plot_df = df_quality |> 
      group_by(site, precursor) |> 
      filter(n() >= min_muts_per_site) |>  
      summarize(
        control = mean(rowMeans(pick(l1.c, l2.c, l3.c), na.rm = TRUE), na.rm = TRUE),
        interferon = mean(rowMeans(pick(l1.i, l2.i, l3.i), na.rm = TRUE), na.rm = TRUE),
        .groups = "drop"
      )
  } else {
    plot_df = df_quality |> 
      mutate(control = rowMeans(pick(l1.c, l2.c, l3.c), na.rm = TRUE),
             interferon = rowMeans(pick(l1.i, l2.i, l3.i), na.rm = TRUE)) |> 
      select(site, precursor, control, interferon)
  }

  # stats if desired
  stats_summary = NULL
  
  if(statistics){
    stats_summary = plot_df |> 
      group_by(precursor) |> 
      summarize(
        d_stat = as.numeric(ks.test(na.omit(control), na.omit(interferon))$statistic),
        med_mock = median(control, na.rm = TRUE),
        med_ifn = median(interferon, na.rm = TRUE),
        .groups = "drop"
      ) |> 
      mutate(delta_med = med_ifn - med_mock,
             label = paste0("D = ", round(d_stat, 2), "\n\u0394 Median = ", round(delta_med, 2)))
  }

  # convert for plotting
  df_long = plot_df |> 
    pivot_longer(cols = c(control, interferon), names_to = "condition", values_to = "mfe") |> 
    mutate(condition = factor(condition, levels = c("control", "interferon"), labels = c("Mock", "IFN-beta")))

  # plot basic
  p = ggplot(df_long, aes(x = mfe))
  
  # define plot type here 
  if(plot_type == "density") {
    p = p + geom_density(aes(fill = condition), alpha = 0.5, color = NA) +
        scale_fill_manual(values = c("Mock" = color_mock, "IFN-beta" = color_ifn)) +
        labs(y = "Density")
    
    if(statistics) {
      p = p + geom_vline(data = stats_summary, aes(xintercept = med_mock), color = "black", linetype = "dashed") +
          geom_vline(data = stats_summary, aes(xintercept = med_ifn), color = color_ifn, linetype = "dashed")
    }
    
  } else if(plot_type == "ecdf") {
    p = p + stat_ecdf(aes(color = condition), geom = "step", linewidth = 0.8) +
        scale_color_manual(values = c("Mock" = color_mock, "IFN-beta" = color_ifn)) +
        labs(y = "Cumulative Fraction (ECDF)")
    
  } else if(plot_type == "delta_ecdf") {
    delta_df = df_long |> 
      group_by(precursor) |> 
      group_modify(~{
        x_m = sort(na.omit(.x$mfe[.x$condition == "Mock"]))
        x_i = sort(na.omit(.x$mfe[.x$condition == "IFN-beta"]))
        grid = sort(unique(c(x_m, x_i)))
        tibble(mfe = grid, delta = ecdf(x_m)(grid) - ecdf(x_i)(grid))
      }) |> ungroup()
    
    p = ggplot(delta_df, aes(x = mfe, y = delta)) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_step(linewidth = 0.8) +
        labs(y = "Difference in ECDF (Mock - IFN)")
  }

  # add the facets, stats and general theme 
  p = p + facet_wrap(~precursor, scales = "fixed") +
      labs(x = "Mutational Fitness Effect (MFE)", fill = "Condition", color = "Condition") +
      theme_classic() +
      theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
            panel.border = element_rect(color = "black", fill = NA), legend.position = "top")

  if(statistics) {
    p = p + geom_text(data = stats_summary, aes(label = label), x = -Inf, y = Inf, 
                      hjust = -0.1, vjust = 1.3, inherit.aes = FALSE, fontface = "bold", size = 3.5)
  }

  # export plots
  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  ggsave(plot = p, filename = file.path(out_dir, paste0(plot_name, "_", site_or_mut_mfe, "_", plot_type, ".pdf")), 
         height = plot_height, width = plot_width)

}



