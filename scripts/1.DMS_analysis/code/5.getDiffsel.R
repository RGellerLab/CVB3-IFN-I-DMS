### To get site differential selection 


getDiffsel = function(
  data.dir = "../intermediate_files/1.DMS_analysis_intermediate/corrected_mutmfe_by_syn/mut_mfe_syn_corrected.csv",
  get_mut_diffsel = TRUE,
  get_site_diffsel = TRUE,
  write_site_per_replica = TRUE,
  out.dir.mut = "../final_files/1.DMS_analysis/DMS_mut_diffsel/",
  out.dir.site = "../final_files/1.DMS_analysis/DMS_site_diffsel/",
  del_diffsel = TRUE, 
  dels_dir = "../final_files/1.DMS_analysis/DMS_mfe_master_table/mfe_dels_table.csv",
  out.dir.dels = "../final_files/1.DMS_analysis/DMS_dels_diffsel/"){

  

  library(tidyverse)
  

  # 1. Read the corrected mutation-level data
  df_input = read.csv(data.dir)

  

  # 2. To find mutation level differential selection of the corrected values 
  mut_diffsel = df_input %>% 
    filter(wtAA != mutAA, mutAA != "*") %>% 
    mutate(l1_diffsel = l1.i - l1.c,
           l2_diffsel = l2.i - l2.c,
           l3_diffsel = l3.i - l3.c) %>% 
    select(site, wtAA, mutAA, precursor, l1_diffsel, l2_diffsel, l3_diffsel)






  # Process POSITIVE sites 
  positiveSites = mut_diffsel
  positiveSites$l1[positiveSites$l1 < 0] = NA
  positiveSites$l2[positiveSites$l2 < 0] = NA
  positiveSites$l3[positiveSites$l3 < 0] = NA

  # Sums the positive values of each site and finds the mean between replicates 
  posSites = positiveSites %>% 
    select(-mutAA) %>%  
    group_by(site) %>%  
    summarize(across(l1:l3, ~ sum(.x, na.rm = TRUE)))

  # Re-assign NAs to zeros (standardize for mean calculation)
  posSites = posSites %>%
    mutate(across(l1:l3, ~ if_else(.x == 0, NA_real_, .x)))

  # Stores data of replicates for later
  pos.diff.replicate = posSites %>%  
    dplyr::rename(L1.site.pos.diffsel = l1, 
          L2.site.pos.diffsel = l2,
          L3.site.pos.diffsel = l3)

  # CALCULATE MEAN WITH "2 OUT OF 3" RULE
  posSites = posSites %>%
    mutate(
      na_count = rowSums(is.na(select(., l1:l3))),
      # Only calculate average if NAs <= 1 (meaning at least 2 replicates had data)
      pos.diffsel = if_else(na_count <= 1, rowMeans(select(., l1:l3), na.rm = TRUE), NA_real_)
    ) %>%
    select(site, pos.diffsel)


  # Negative sites
  negativeSites = mut_diffsel
  negativeSites$l1[negativeSites$l1 > 0] = NA
  negativeSites$l2[negativeSites$l2 > 0] = NA
  negativeSites$l3[negativeSites$l3 > 0] = NA

  # Sums the negative values of each site
  negSites = negativeSites %>% 
    select(-mutAA) %>%  
    group_by(site) %>% 
    summarize(across(l1:l3, ~ sum(.x, na.rm = TRUE)))

  # Re-assign NAs to zeros
  negSites = negSites %>%
    mutate(across(l1:l3, ~ if_else(.x == 0, NA_real_, .x)))

  # Stores data of replicates
  neg.diff.replicate = negSites %>%  
    dplyr::rename(L1.site.neg.diffsel = l1, 
          L2.site.neg.diffsel = l2,
          L3.site.neg.diffsel = l3)

  # CALCULATE MEAN WITH "2 OUT OF 3" RULE
  negSites = negSites %>%
    mutate(
      na_count = rowSums(is.na(select(., l1:l3))),
      neg.diffsel = if_else(na_count <= 1, rowMeans(select(., l1:l3), na.rm = TRUE), NA_real_)
    ) %>%
    select(site, neg.diffsel)

  # final joinig and printing 
  cor.site.diffsel = posSites %>% 
    left_join(negSites, by = "site") %>% 
    mutate(precursor = case_when(
        site %in% 1:851 ~ "p1",
        site %in% 852:1429 ~ "p2",
        site %in% 1430:2185 ~ "p3"
    )) 

  # joins and writes a csv containing the replicate data for pos and neg cor.diffselk
  

  if(get_site_diffsel == TRUE){

    dir.create(out.dir.site, recursive = TRUE)
    write.csv(cor.site.diffsel, paste0(out.dir.site, "/DMS_site_differential_selection.csv"), row.names = F)

  }
  if(write_site_per_replica == TRUE){
    joined.replicate = pos.diff.replicate %>% 
      left_join(neg.diff.replicate, by = "site")
      write.csv(joined.replicate, paste0(out.dir.site, "/DMS_site_differential_selection_replicates.csv"), row.names = F)

  }

  if(get_mut_diffsel == TRUE){

    dir.create(out.dir.mut, recursive = TRUE)
    write.csv(mut_diffsel, paste0(out.dir.mut, "DMS_mut_diffsel.csv"), row.names = F)
  }
  

  if(del_diffsel == TRUE){

    dir.create(out.dir.dels, recursive = TRUE)

    df_dels = read.csv(dels_dir)

    dels_diffsel = df_dels %>% 
    mutate(l1_diffsel = L1.ifn.mfe - L1.control.mfe,
           l2_diffsel = L2.ifn.mfe - L2.control.mfe,
           l3_diffsel = L3.ifn.mfe - L3.control.mfe) %>% 
    select(site, precursor, l1_diffsel, l2_diffsel, l3_diffsel) |> 
    mutate(diffsel = rowMeans(pick(c(l1_diffsel, l2_diffsel, l3_diffsel)), na.rm = TRUE))

    write.csv(dels_diffsel, paste0(out.dir.dels, "DMS_dels_mut_diffsel.csv"), row.names = F)



  }








}



