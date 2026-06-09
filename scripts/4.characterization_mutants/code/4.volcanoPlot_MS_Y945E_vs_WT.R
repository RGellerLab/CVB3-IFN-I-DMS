### To analyze and plot volcano plot of 2A-Y945E vs WT 


library(tidyverse)
library(ggpubr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)


msVolcanoPlot = function(
  ms_data_dir = "../raw_data/6.characterization_picked_mutants/raw_logfc_MS_Y945E_vs_wt.csv",
  out_dir = "../final_files/4.characterization_mutants/",
  plot_name = "fig.4d_volcano_plot_Y945E_vs_wt",
  plot_width = 8,
  plot_height = 6,
  plot_units = "in",
  plot_width_go = 8,
  plot_height_go = 6
){


  df = read.csv(ms_data_dir) %>%
    mutate(neg_log10p = -log10(adj_pval)) |> 
    dplyr::rename(logfc = logFC_Y945E_vs_WT)

  entrez = bitr(df$Protein_id, fromType = "UNIPROT", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  df_entrez = df %>% inner_join(entrez, by = c("Protein_id" = "UNIPROT"))


  #subset depleted genes 
  depleted_genes = df_entrez |> filter(logfc < 1 & adj_pval < 0.05) %>% pull(ENTREZID)
  enriched_genes = df_entrez |> filter(logfc > 1 & adj_pval < 0.05) %>% pull(ENTREZID)

  # 3. Helper function to get Localization Map from ego object
  get_loc_map = function(genes_list) {
    ego = enrichGO(gene = genes_list, OrgDb = org.Hs.eg.db, ont = "CC", pvalueCutoff = 0.05, readable = TRUE)
    if(is.null(ego) || nrow(ego@result) == 0) return(NULL)
    
    ego@result %>%
      dplyr::select(Description, geneID) %>%
      separate_rows(geneID, sep = "/") %>%
      mutate(
        major_localization = case_when(
          str_detect(Description, "nuclear|nucleus|nucleoplasm|nucleolus|pore|envelope|nucleoid") ~ "Nuclear",
          str_detect(Description, "cytoplasm|cytosol|cytoskeleton") ~ "Cytoplasmic",
          str_detect(Description, "mitochondrion|mitochondrial|mitochondria") ~ "Mitochondrial",
          str_detect(Description, "endoplasmic reticulum|golgi") ~ "ER/Golgi",
          TRUE ~ "Other"
        )
      ) %>%
      arrange(desc(major_localization == "Nuclear")) %>% 
      distinct(geneID, .keep_all = TRUE)
  }
  
  # Run for both lists
  loc_depleted = get_loc_map(depleted_genes)
  loc_enriched = get_loc_map(enriched_genes)
  

  location_map_total = bind_rows(loc_depleted, loc_enriched) |> distinct(geneID, .keep_all = TRUE)

    
  # barplot(ego_cc, showCategory = 50, title = paste("GO Enrichment:"))

  # Join to main df to plot with annotation 
 plot_df = df |> 
    left_join(location_map_total, by = c("Genes" = "geneID")) |> 
    mutate(
      is_sig = adj_pval < 0.05 & abs(logfc) > 1,
      color_group = case_when(
        is_sig & Genes == "IVL" ~ "Other",
        is_sig & !is.na(major_localization) ~ major_localization,
        is_sig & is.na(major_localization)  ~ "Other", 
        TRUE ~ "NS/Not Enriched"
      )
    )

  # 6. Volcano Plot
  p = ggplot(plot_df, aes(x = logfc, y = neg_log10p)) +
    geom_point(data = filter(plot_df, color_group == "NS/Not Enriched"), 
               color = "grey85", alpha = 0.4, size = 1.2) +
    geom_point(data = filter(plot_df, color_group != "NS/Not Enriched"), 
               aes(color = color_group), alpha = 0.8, size = 3) +
    
    scale_color_manual(values = c(
      "Nuclear" = "#FF7F0E",      
      "Cytoplasmic" = "#357d11",   
      "Mitochondrial" = "#b457e3",  
      "ER/Golgi" = "red",      
      "Other" = "#900659"          
    )) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", size = 0.4) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", size = 0.4) +
    
    # Label significant Nuclear genes (now appears on both sides)
    geom_text_repel(
      data = filter(
        plot_df,
        color_group == "Nuclear" | Genes == "SETD3"),
      aes(label = Genes), 
      size = 4, box.padding = 0.5, point.padding = 0.3, 
      segment.color = "grey50", max.overlaps = 50, force = 2              
    ) + 
    theme_pubr(base_size = 14) +
    labs(
      x = expression(log[2]~Fold~Change~('2A-Y945E vs WT')),
      y = expression(-log[10]~adjusted~p-value),
      color = "Localization"
    ) +
    theme(legend.position = "right", panel.border = element_rect(color = "black", fill = NA, size = 1))

  if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  terms_to_drop = c("azurophil granule", "azurophil granule lumen")

  # For Depleted Genes
  ego_dep = enrichGO(gene = depleted_genes, OrgDb = org.Hs.eg.db, ont = "CC", readable = TRUE)
  p_dep = barplot(ego_dep) + 
    scale_fill_viridis_c(guide = guide_colorbar(reverse = TRUE))+
  theme(
    text = element_text(size = 12, face = "plain"),
    axis.text = element_text(color = "black"),
    legend.title = element_text(size = 12),
    legend.position = "right")

 
  # For Enriched Genes
  ego_enr = enrichGO(gene = enriched_genes, OrgDb = org.Hs.eg.db, ont = "CC", readable = TRUE)
  # Manually filter enriched results
  if (!is.null(ego_enr) && nrow(ego_enr@result) > 0) {
    ego_enr@result <- ego_enr@result %>% 
      filter(!Description %in% terms_to_drop)
  }
  p_enr = barplot(ego_enr)+ 
    scale_fill_viridis_c(guide = guide_colorbar(reverse = TRUE))+
  theme(
    text = element_text(size = 12, face = "plain"),
    axis.text = element_text(color = "black"),
    legend.title = element_text(size = 12),
    legend.position = "right")

  ggsave(paste0(out_dir, plot_name, ".pdf"), p, width = plot_width, height = plot_height, units = plot_units)
  ggsave(paste0(out_dir, plot_name, "depleted_genes.pdf"), p_dep, width = plot_width_go, height = plot_height_go, units = plot_units)
  ggsave(paste0(out_dir, plot_name, "enriched_genes.pdf"), p_enr, width = plot_width_go, height = plot_height_go, units = plot_units)

}

