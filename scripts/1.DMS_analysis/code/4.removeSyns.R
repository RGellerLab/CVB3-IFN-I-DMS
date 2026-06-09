#### To remove the syn mutations 



## To correct using syn mutations 


removeSyn = function(
  data.dir = "../final_files/1.DMS_analysis/DMS_mfe_master_table/mfe_master_table.csv",
  write_file = TRUE, 
  out.dir = "../intermediate_files/1.DMS_analysis_intermediate/mut_mfe_per_replica/"){

  library(tidyverse)

  ### Read master file to correct
  master = read.csv(data.dir) 


  ### Rename and remove syn mutations. 
  cor.df = master %>%
    dplyr::rename(
      l1.i = L1.ifn.mfe,
      l1.c = L1.control.mfe,
      l2.i = L2.ifn.mfe,
      l2.c = L2.control.mfe,
      l3.i = L3.ifn.mfe,
      l3.c = L3.control.mfe
    ) %>%
    filter(wtAA != mutAA)

    if(write_file == TRUE){

      dir.create(out.dir, recursive = TRUE)
      write.csv(cor.df, paste0(out.dir, "mut_mfe_per_replica.csv"), row.names = F)

    }
  
  return(cor.df)
    
}
