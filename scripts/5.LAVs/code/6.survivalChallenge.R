## To plot survival curves of challenge


library(survival)
library(tidyverse)
library(survminer)

survivalChallenge = function(
  challenge_dir = "../raw_data/7.in_vivo_LAVS/raw_survival_challenge.csv",
  plot_name = "Fig.6f_survival_challenge", 
  out_dir = "../final_files/5.in_vivo_lavs/fig.6f_survival_challenge/", 
  plot_format = "pdf",
  plot_width = 6, 
  plot_height = 8,
  plot_units = "in"
){


  # Fix to do statistics on all the doses separately 
  df = read.csv(challenge_dir) %>%
    mutate(dose_label = if_else(is.na(dose), "0 (PBS)", paste0("10^", dose)))


  pbs_only = df %>% filter(group == "PBS")
  
  plot_df = bind_rows(
    df %>% filter(group == "LAV-4") %>% bind_rows(pbs_only %>% mutate(group = "LAV-4")),
    df %>% filter(group == "LAV-5") %>% bind_rows(pbs_only %>% mutate(group = "LAV-5"))) %>%
    mutate(strata_var = if_else(dose_label == "0 (PBS)", "PBS", dose_label))

  km_fit = survfit(Surv(time, status) ~ strata_var, data = plot_df)

  p = ggsurvplot(
    km_fit, 
    data = plot_df,
    facet.by = "group",      
    palette = "npg",         
    pval = TRUE,             
    conf.int = FALSE,  
    legend.title = "Dose group",
    ggtheme = theme_pubr()) + 
    scale_x_continuous(breaks = seq(0, 10, by = 1), limits = c(0, 10)) + 
    theme(
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      strip.background = element_blank(),
      strip.text = element_text( size = 15),
      text = element_text(size = 12, face = "plain"),
      axis.title = element_text(size = 15),
      panel.border = element_rect(color = "black", fill = NA, size = 0.5))

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  ggsave(filename = paste0(out_dir, plot_name, ".", plot_format), 
         plot = p, width = plot_width, height = plot_height, units = plot_units)
  
}






