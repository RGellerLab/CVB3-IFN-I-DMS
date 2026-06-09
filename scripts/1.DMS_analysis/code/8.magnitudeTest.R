## To test difference in the magnitude between pos and neg diffsel 

library(tidyverse)
library(ggpubr)

magnitudeTest = function(){




  pos=read_csv("./1.DMS_analysis/generic_files/p1p2p3_site_table.csv") %>% 
    select(site,protein)

  df=read_csv("../final_files/1.DMS_analysis/DMS_site_diffsel/DMS_site_differential_selection.csv") %>% 
    pivot_longer(2:3,names_to = "direction",values_to = "difsel")

  df=left_join(pos,df)

  sig = read_csv("../final_files/1.DMS_analysis/plots/fig.1d_site_diffsel/DMS_significant_sites.csv") %>% 
    pivot_longer(cols = 4, names_to = "type", values_to = "sig_direction")


  df = df %>%
    mutate(
      abs_difsel = abs(difsel),
      is_significant = case_when(
        direction == "pos.diffsel" & site %in% sig$site[sig$sig_direction == "pos"] ~ TRUE,
        direction == "neg.diffsel" & site %in% sig$site[sig$sig_direction == "neg"] ~ TRUE,
        TRUE ~ FALSE
      )
    )

  plot_data = df %>% filter(is_significant)
  
  p = ggboxplot(
    plot_data,
    x = "direction",
    y = "abs_difsel", 
    add = c("mean", "jitter"),
    fill = "direction",
    ylab = "|Differential Selection|",
    xlab = "Selection Direction"
  ) + 
    stat_compare_means(method = "wilcox.test", label.x = 1.5)

  stats_summary = plot_data %>%
    group_by(direction) %>%
    summarise(
      mean_abs_difsel = mean(abs_difsel, na.rm = TRUE),
      median_abs_difsel = median(abs_difsel, na.rm = TRUE),
      n = n()
    )

}