## TO PLOT WB DENSITOMETRY

library(ggpubr)
library(tidyverse)
library(readxl)

plotWestern = function(
  data_dir = "../raw_data/6.characterization_picked_mutants/densitometry_western_blots.xlsx",
  desired_blot = "IRF3",
  out_dir = "../final_files/4.characterization_mutants/plots/fig.4a_irf3_western",
  plot_name = "fig.4a_irf3_western", 
  experiment = c("all", "guhcl"),
  resistant_color = "#E41A1C",
  sensitive_color = "#377EB8",
  plot_format = "pdf", 
  plot_units = "in",
  plot_height = 10,
  plot_width = 15,
  order_muts = c("N18R","G837N","delta859", "D902S","P924F","Y945E","E1008L",
                 "K1359H", "K1468W","K1528T","T1660W", "WT", "2Amut","mock", "E1461D")
){

  # Read raw data 
  sheet_name = if(experiment == "guhcl") "guhcl" else "normal"
  raw_df = readxl::read_xlsx(data_dir, sheet = sheet_name)

  # Read the muts info 
  info = read.csv("./4.characterization_mutants/generic_files/characterization_mutants_info.csv") |> 
    mutate(mut_pos = as.numeric(str_extract(mutant_name, "\\d+(?=[a-zA-Z]*$)")))

  processed = raw_df %>% 
    filter(str_detect(target, desired_blot)) %>% 
    pivot_longer(cols = -c(condition, target), names_to = "mutant_name", values_to = "value") %>% 
    pivot_wider(names_from = target, values_from = value)

  # Identify the phosphorylated/cleaved column
  quant_col = names(processed)[intersect(
    which(str_detect(names(processed), paste0("^(p_|cleaved_).*", desired_blot))),
    which(!str_detect(names(processed), "rep1")) 
  )]
  if(length(quant_col) == 0) quant_col = names(processed)[str_detect(names(processed), desired_blot)][1]

  # Identify the total protein column
  total_col = names(processed)[intersect(
    which(str_detect(names(processed), paste0("^total_.*", desired_blot))),
    which(!str_detect(names(processed), "rep1"))
  )]
  if(length(total_col) > 0) total_col = total_col[1] 

  # Calculate normalization
  processed = processed |> 
    group_by(condition) |> 
    mutate(
      relative_to_wt = if (desired_blot %in% c("IRF3", "PKR") && length(total_col) > 0 && !is.na(total_col)) {
        # 1. Calculate the ratio of p_ to total_ for all samples
        ratio = .data[[quant_col]] / .data[[total_col]]
        # 2. Normalize that ratio against the WT ratio
        ratio / ratio[mutant_name == "WT"]
      } else {
        # Default behavior for other blots: directly normalize to WT
        .data[[quant_col]] / .data[[quant_col]][mutant_name == "WT"]
      }
    ) |> 
    ungroup() |> 
    left_join(info, by = "mutant_name") |> 
    mutate(phenotype = case_when(is.na(phenotype) ~ mutant_name, TRUE ~ phenotype))

  processed = processed |> 
    mutate(mutant_name_plot = case_when(!is.na(protein) ~ paste0(protein, "-", mutant_name), 
                                        TRUE ~ mutant_name))
  
  # sort muts according to proteome position
  level_map = processed |> dplyr::select(mutant_name, mutant_name_plot) |> distinct()
  level_order = level_map$mutant_name_plot[match(order_muts, level_map$mutant_name)]
  level_order = level_order[!is.na(level_order)]

  processed$mutant_name_plot = factor(processed$mutant_name_plot, levels = level_order)
  
  # Set y-axis label based on the calculation method
  y_label = if(desired_blot %in% c("IRF3", "PKR")) paste0(desired_blot, " (p/total normalized to WT)") else desired_blot

  p = ggbarplot(
    processed,
    x = "mutant_name_plot",
    y = "relative_to_wt",
    facet.by = "condition",
    #scales = "free",
    fill = "phenotype",  
    palette = c("resistant" = resistant_color,     
                "sensitive" = sensitive_color,      
                "2Amut" = "#C76E00", 
                "mock" = "white", 
                "WT" = "gray")) +                     
    ylab(y_label) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    geom_hline(yintercept = c(0.70, 1.3), linetype = "dashed", color = "darkgray") +
    geom_hline(yintercept = 1, color = "black") +
    theme_pubr() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          text = element_text(size = 12, face = "plain"),
          axis.title = element_text(size = 15),
          #legend.position = "none",
          strip.background = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  if(plot_name != "") {
    ggsave(filename = paste0(out_dir, plot_name, ".", plot_format), 
           plot = p, width = plot_width, height = plot_height, units = plot_units)
  }
}