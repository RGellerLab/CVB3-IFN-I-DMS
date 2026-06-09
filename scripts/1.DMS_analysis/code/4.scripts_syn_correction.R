## To correct using syn mutations 


correct_using_syn = function(
  data.dir = "../final_files/1.DMS_analysis/DMS_mfe_master_table/mfe_master_table.csv",
  write_file = TRUE, 
  out.dir = "../intermediate_files/1.DMS_analysis_intermediate/corrected_mutmfe_by_syn/"){

  library(tidyverse)

  ### Read master file to correct
  master = read.csv(data.dir) 


  ### perform correction using the median of the syn per replica
  cor.df = master %>%
    dplyr::rename(
      l1.i = L1.ifn.mfe,
      l1.c = L1.control.mfe,
      l2.i = L2.ifn.mfe,
      l2.c = L2.control.mfe,
      l3.i = L3.ifn.mfe,
      l3.c = L3.control.mfe
    ) %>%
    group_by(precursor) %>% 
    mutate(across(
    c(l1.i, l1.c, l2.i, l2.c, l3.i, l3.c), 
    ~ {
      val = na_if(.x, -20)
      val - median(val[wtAA == mutAA], na.rm = TRUE)
    })) %>%
    ungroup() %>%
    filter(wtAA != mutAA)

    if(write_file == TRUE){

      dir.create(out.dir, recursive = TRUE)
      write.csv(cor.df, paste0(out.dir, "mut_mfe_syn_corrected.csv"), row.names = F)

    }
  
  return(cor.df)
    
}
