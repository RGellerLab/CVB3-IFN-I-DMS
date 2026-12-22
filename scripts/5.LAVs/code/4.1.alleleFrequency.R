#plot ivar base counts


library(tidyverse)
library(scales)
library(ggpubr)


alleleFrequencyLavs = function(
  tsv_dir = "../raw_data_full/7.in_vivo_LAVS/ivar_collapsed.csv",
  out_dir = "../final_files/5.in_vivo_lavs/fig.5b_allele_frequency/",
  plot_name = "fig.5b_allele_frequency", 
  plot_height = 170,
  plot_width = 150,
  plot_format = "pdf",
  plot_units = "mm"
){

  df = read.csv(tsv_dir) |> 
    mutate(POS = POS + 743)

  p = ggplot(df, aes(x = POS, y = ALT_FREQ, color = as.factor(sample))) +
    # Add vertical lines for ORF boundaries
    geom_vline(xintercept = c(743, 7297), color = "gray", linetype = "dashed", alpha = 0.8) +
    geom_hline(yintercept = 0.05, color = "black", linetype = "dashed", alpha = 0.6) +
    geom_linerange(aes(ymin = 0, ymax = ALT_FREQ), 
                  position = position_dodge(width = 40), 
                  alpha = 0.3, size = 0.5) +
    geom_point(position = position_dodge(width = 80), 
              size = 2) +
    facet_wrap(~ group , ncol = 1, scales = "free_x") + 
    # Updated limits and breaks for the new genomic length
    scale_x_continuous(limits = c(1, 7418), 
                      breaks = seq(0, 7000, by = 1000),
                      expand = expansion(mult = c(0.01, 0.01)), 
                      name = "Genomic position") +
    scale_y_continuous(limits = c(0, 1), 
                      expand = expansion(mult = c(0.02, 0.05)), 
                      name = "Frequency (%)") +
    scale_color_brewer(palette = "Set1") +
    theme_pubr() +
    theme(
      strip.background = element_blank(), 
      axis.line = element_line(color = "black"),
      legend.position = "top",
      panel.spacing = unit(1.5, "lines"),
      text = element_text(size = 12),
      axis.title = element_text(size = 15),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10)) + 
    labs(color = "Mouse")


  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  ggsave(plot = p, filename = paste0(plot_name, ".pdf"), device = plot_format, path = out_dir, units = plot_units, width = plot_width, height = plot_height)



}


##### To plot in vitro serial passaging 

alleleFrequencyLavs_inVitro = function(
  tsv_dir = "../raw_data_full/7.in_vivo_LAVS/ivar_in_vitro_collapsed.csv",
  out_dir = "../final_files/4.in_vitro_lavs/plots/supp_8_allele_frequency_in_vitro/",
  plot_name = "Supp_fig8_allele_frequency", 
  plot_height = 170,
  plot_width = 150,
  plot_format = "pdf",
  plot_units = "mm"
){

  df = read.csv(tsv_dir) 

  p = ggplot(df, aes(x = POS, y = ALT_FREQ, color = as.factor(group))) +
    geom_vline(xintercept = c(743, 7297), color = "gray", linetype = "dashed", alpha = 0.8)+
    geom_hline(yintercept = 0.05, color = "black", linetype = "dashed", alpha = 0.6) +
    geom_linerange(aes(ymin = 0, ymax = ALT_FREQ), 
                  position = position_dodge(width = 40), 
                  alpha = 0.3, size = 0.5) +
    geom_point(position = position_dodge(width = 80), 
              size = 2) +
    facet_wrap(~ group , ncol = 1, scales = "free_x") + 
    # Updated limits and breaks for the new genomic length
    scale_x_continuous(limits = c(1, 7418), 
                      breaks = seq(0, 7000, by = 1000),
                      expand = expansion(mult = c(0.01, 0.01)), 
                      name = "Genomic position") +
    scale_y_continuous(limits = c(0, 1), 
                      expand = expansion(mult = c(0.02, 0.05)), 
                      name = "Frequency (%)") +
    scale_color_brewer(palette = "Set1") +
    theme_pubr() +
    theme(
      strip.background = element_blank(), 
      axis.line = element_line(color = "black"),
      legend.position = "top",
      panel.spacing = unit(1.5, "lines"),
      text = element_text(size = 12),
      axis.title = element_text(size = 15),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10)) + 
    labs(color = "Virus")


  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  ggsave(plot = p, filename = paste0(plot_name, ".pdf"), device = plot_format, path = out_dir, units = plot_units, width = plot_width, height = plot_height)



}