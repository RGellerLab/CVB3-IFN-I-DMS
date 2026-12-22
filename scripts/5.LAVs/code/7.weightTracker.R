### To plot weight loss over time in vivo 

library(tidyverse)
library(ggpubr)

weightTrackerLD50 = function(
  weight_dir = "../raw_data/7.in_vivo_LAVS/raw_weight_LD50.csv",
  out_dir = "../final_files/5.in_vivo_lavs/plots/supp_7/",
  plot_name = "Suppl_fig7_weight_loss_LD50", 
  plot_height = 8,
  plot_width = 6,
  plot_format = "pdf",
  plot_units = "in", 
  plot_cage_individually = TRUE){
  
  df_base = read.csv(weight_dir) %>% 
    pivot_longer(cols = starts_with("day"), names_to = "day", values_to = "weight") %>% 
    mutate(
      time = as.numeric(gsub("day_", "", day)),
      dose_factor = factor(dose, levels = c("4", "5", "6", "7")) 
    ) %>%
    group_by(group, dose, mouse) %>% 
    # Calculate % initial weight per mouse
    mutate(perc = weight * 100 / weight[time == 0]) %>%
    ungroup()

  colors = c("WT" = "grey", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f")
  dose_shapes = c(16, 17, 15, 8)
  dose_labels = c(expression(10^4), expression(10^5), expression(10^6), expression(10^7))


  if(plot_cage_individually == FALSE){
      
      # Group Means
      df_summary = df_base %>%
        group_by(group, dose_factor, time) %>% 
        summarize(
          mean_weight = mean(perc, na.rm = TRUE),
          se_weight = sd(perc, na.rm = TRUE) / sqrt(n()),.groups = "drop")

    p = ggplot(df_summary, aes(x = time, y = mean_weight, 
                        color = group, 
                        shape = dose_factor, 
                        group = interaction(group, dose_factor))) +
        geom_errorbar(aes(ymin = mean_weight - se_weight, ymax = mean_weight + se_weight), 
                      width = 0.2, alpha = 0.5) +
        geom_line(linewidth = 1, alpha = 0.7) +
        geom_point(size = 2.5) +
        scale_color_manual(values = colors) +
        scale_shape_manual(values = dose_shapes, labels = dose_labels)

    
    
  }else {
    
    # Individual mice Lines 
    p = ggplot(df_base, aes(x = time, y = perc, 
                            color = group, 
                            group = interaction(mouse, group, dose_factor))) +
      geom_hline(yintercept = 80, linetype = "dashed", color = "gray50") +
      geom_line(linewidth = 0.8, alpha = 0.6) +
      geom_point(size = 1, alpha = 0.8) +
      scale_color_manual(values = colors) +
      facet_grid(group ~ dose_factor,
                 labeller = label_bquote(cols = 10^.(as.character(dose_factor))))
  }

  p = p + 
      scale_x_continuous(breaks = 0:10) +
      theme_pubr() +
      labs(x = "Days Post Infection", 
          y = "% of Initial Weight",
          shape = "Dose",
          color = "Mutant") +
      theme(
        legend.position = "none",
        panel.border = element_rect(color = "black", fill = NA),
        strip.background = element_rect(fill = "white", color = "black", linewidth = 0.5)
      )

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  final_name = if_else(plot_cage_individually, paste0(plot_name, "_cages"), plot_name)
  
  ggsave(filename = paste0(final_name, ".", plot_format), 
         plot = p, path = out_dir, width = plot_width, height = plot_height, units = plot_units)



  }


###################################
###################################
###################################




weightTrackerChallenge = function(
  weight_dir = "../raw_data/7.in_vivo_LAVS/raw_weight_challenge.csv",
  out_dir = "../final_files/5.in_vivo_lavs/supp_8/",
  plot_name = "Suppl_fig8_weight_loss_challenge", 
  plot_height = 120,
  plot_width = 170,
  plot_format = "pdf",
  plot_units = "mm", 
  plot_cage_individually = TRUE){
  
  df_base = read.csv(weight_dir) %>% 
    pivot_longer(cols = starts_with("day"), names_to = "day", values_to = "weight") %>% 
    mutate(
      time = as.numeric(gsub("day_", "", day)),
      dose_clean = ifelse(group == "PBS", "Control", as.character(dose)),
      dose_factor = factor(dose_clean, levels = c("Control", "4", "5", "6", "7"))
    ) %>%
    group_by(group, dose, mouse) %>% 
    mutate(perc = weight * 100 / weight[time == 0]) %>%
    ungroup()

  colors = c("WT" = "grey", "LAV-4" = "#ff043b", "LAV-5" = "#ee9c1f", "PBS" = "#90D5FF")
  dose_shapes = c(16, 17, 15, 8, 1)
 

  if(plot_cage_individually == FALSE){
      
      df_summary = df_base %>%
        group_by(group, dose_factor, time) %>% 
        summarize(
          mean_weight = mean(perc, na.rm = TRUE),
          se_weight = sd(perc, na.rm = TRUE) / sqrt(n()),
          .groups = "drop"
        )

    p = ggplot(df_summary, aes(x = time, y = mean_weight, 
                        color = group, 
                        shape = dose_factor, 
                        group = interaction(group, dose_factor))) +
        geom_hline(yintercept = 80, linetype = "dashed", color = "red", alpha = 0.3) +
        geom_errorbar(aes(ymin = mean_weight - se_weight, ymax = mean_weight + se_weight), 
                      width = 0.2, alpha = 0.5) +
        geom_line(linewidth = 1, alpha = 0.7) +
        geom_point(size = 2.5) +
        scale_color_manual(values = colors) +
        scale_shape_manual(values = dose_shapes)

  } else {
    
    # 1. Define distinct labels for each variable to prevent NAs
    group_labels = c("WT" = "WT", "LAV-4" = "LAV-4", "LAV-5" = "LAV-5", "PBS" = "PBS")
    dose_labels  = c("Control" = "PBS", "4" = "10^4", "5" = "10^5", "6" = "10^6", "7" = "10^7")

    # 2. Individual faceted plot
     p = ggplot(df_base, aes(x = time, y = perc, 
                            color = group, 
                            group = interaction(mouse, group, dose_factor))) +
      geom_hline(yintercept = 80, linetype = "dashed", color = "gray50") +
      geom_line(linewidth = 0.8, alpha = 0.6) +
      geom_point(size = 1, alpha = 0.8) +
      scale_color_manual(values = colors) +
      facet_grid(group ~ dose_factor,
                 labeller = label_bquote(cols = 10^.(as.character(dose_factor))))
  
  }

  p = p + 
      scale_x_continuous(breaks = 0:10) +
      theme_pubr() +
      labs(x = "Days Post Infection", 
          y = "% of Initial Weight",
          shape = "Dose",
          color = "Mutant") +
      theme(
        legend.position = "none",
        panel.border = element_rect(color = "black", fill = NA),
        strip.background = element_rect(fill = "white", color = "black", linewidth = 0.5)
      )

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  final_name = if_else(plot_cage_individually, paste0(plot_name, "_cages"), plot_name)
  
  ggsave(filename = paste0(final_name, ".", plot_format), 
         plot = p, path = out_dir, width = plot_width, height = plot_height, units = plot_units)



  }