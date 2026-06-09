# Master script that calls all the functions and performs analysis on all regions 

# To test function
# parameter_file = "./1.DMS_analysis/parameters/parameter_file.R"
# region = "p1"

analyze_dms_cvb3 = function(parameter_file, region){

  region = region
  source(parameter_file, local = TRUE)

  ###### Part 1: Get readable and filtered codon files (1.virvar)

  source(paste0(path.to.scripts,"/1.scripts_virvar_codon_table.R"))

  # Step 1. Collapse codon files into a single file for such cases in which there's more than 1:
  step1.collapse_codon_files(
    codon.dir = codon.dir, 
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/collapsed_codon_files/"),
    out.dir.dels = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/collapsed_deletion_files/"),
    prefix ="sscs.codon"
  )

  #rm(step1.collapse_codon_files)

  # Step 2. Get the codon tables in csv format and correcting positions, naming, etc...
  step2.get_codon_tables(
    data.dir =  paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/collapsed_codon_files/"),
    aa.fragment.length = aa.length, ## length, defined in param file
    out.directory.results = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/"),
    fasta.reference = fasta.reference.path,
    rename = T, # if you have a conversion file for renaming
    name.file = name.conversion.file, # the file for renaming, needs name and ref.name
    strand.test.method = "SOR",
    SOR.cut.value = sor.cutoff)
  
  #rm(step2.get_codon_tables)

  # Step 2b. Further filter the codon tables according to library design 
  if(region=="p1"){
    step2b.filter_single_codons(
      min.cov = 0, ## keep this as 0 usually, since filter later
      codon.identity.matrix = codon.identity.file, 
      data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/codon_tables/"),
      out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/filter_single_mutants/codon_files/"))

    rm(step2b.filter_single_codons)}

  #filter expected codons (p2 and p3 mutations are known because of the design)
  if(region=="p2" | region=="p3"){
    step2b.filter_expected(
      data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/codon_tables/"),
      out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/filter_expected/codon_files/"),
      out.dir2 = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/filter_not_expected/codon_files/"),
      muts.introduced = mutations.introduced)

    rm(step2b.filter_expected)}


  ## Filters synonymous
  # outdirectory is out.dir="../results/filter_expected/",
  step2c.filter_syn(
    codon.identity = codon.identity.file,
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/", working.dir, "/codon_files/"),
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/",working.dir,"/"))

  #rm(step2c.filter_syn)

  ## Filters deletions for P2 and P3 (p1 does not have deletions)
  if(region=="p2"|region=="p3"){
    step3.filter_dels(
      min.cov = 1,
      max.sor = 4,
      wd = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/collapsed_deletion_files/"),
      wt.wd = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/codon_tables/"),
      out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/deletions/"),
      rename = T,
      name.file = name.conversion.file)

    rm(step3.filter_dels)}

  # Remove all functions used so far
  rm(virvarseq_to_codon_table,SOR)


  ###### Part 2: Get stats from the codon files produced in part 1.

  source(paste0(path.to.scripts,"/2.scripts_stats.R"))


  ##1.analyzes codon table
  ## out put to out.dir="../results/analyze_codon_tables/",
  analyze_codon_table(
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/", working.dir, "/codon_files/"),
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/", working.dir,"/analyze_codon_tables/"), 
    filter.positions = filter.positions,
    start = AA.start.mut,
    end = AA.end.mut,
    correct.position = correct.position,
    aa.pos.correct = startAApos,
    min_reads = min_reads)


  combine_stats(
    dir.files = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/", working.dir, "/analyze_codon_tables/stats/"),
    out.dir = paste0("../final_files/1.DMS_analysis/DMS_stats/"),
    region = region)



  source(paste0(path.to.scripts,"/3.scripts_mfe.R"))

  ## gets enrichment for mutations
  # out dir is out.dir="../results/analyze/mfe/muts/"
  # !!! data dir will change depending on if analyze expected or filter single (p1 or p2/p3)
  get_enrich_ratio(
    condition.file = comparison.file,
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/mfe/"),
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/", working.dir, "/codon_files/"),
    pseudo = pseudo.count,
    min.cov.pre.or.post = min.cov.pre.or.post,
    min.cov.pre = min.cov.pre,
    rm.stops = rm.stops,
    filter.position = filter.positions,
    start = AA.start.mut,
    end = AA.end.mut,
    correct.start.pos = correct.position,
    aa.pos.correct = startAApos,
    mark.deads = F)

  rm(get_enrich_ratio)


  get_enrich_syn(
    condition.file = comparison.file,
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/",working.dir,"/syn/"),
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/mfe_syn/"),
    pseudo = pseudo.count,
    min.cov.pre.or.post = min.cov.pre.or.post,
    min.cov.pre = min.cov.pre,
    rm.pre.zero = T,
    rm.stops = rm.stops,
    filter.position = filter.positions,
    start = AA.start.mut,
    end = AA.end.mut,
    correct.start.pos = correct.position,
    aa.pos.correct = startAApos)


  rm(get_enrich_syn)

  # To get mfe of the deletions for p2 and p3 
  if(region=="p2"|region=="p3"){
  
  get_enrich_del(
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/unfiltered/deletions/"),
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/mfe_del/"),
    condition.file = comparison.file,
    pseudo = pseudo.count,
    min.cov.pre.or.post = min.cov.pre.or.post,
    min.cov.pre = min.cov.pre,
    filter.position = filter.positions,
    start = AA.start.mut,
    end = AA.end.mut,
    correct.start.pos = correct.position,
    aa.pos.correct = startAApos)

  combine_delsmfe(
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/mfe_del/"),
    condition.file = comparison.file,
    out.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/combined_del_mfe/"),
    region = region)

rm(combine_delsmutmfe)
rm(get_enrich_del)}

# Combines mut mfe into a single file to better hanlde data
  combine_mutmfe(
    data.dir = paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/mfe/"),
    condition.file = comparison.file,
    out.dir= paste0("../intermediate_files/1.DMS_analysis_intermediate/", region, "_intermediate/combined_mfe/"),
    region = region)

  rm(combine_mutmfe)



 
}


#region = c("p1", "p2", "p3")

# To join all the per region files into a single master table 
join_master_table = function(
  region,
  out.dir = "../final_files/1.DMS_analysis/DMS_mfe_master_table/", 
  join_dels = FALSE){

  dir.create(out.dir, recursive = TRUE)
  joined_df = data.frame()

  if(join_dels == FALSE){
    for (r in seq_along(region)){
      # r=2
      df = read.csv(paste0("../intermediate_files/1.DMS_analysis_intermediate/", region[r], "_intermediate/combined_mfe/", region[r], "_mutmfe_collapsed.csv")) %>% 
        dplyr::rename(L1.control.mfe = "L1_control_fitness",
              L2.control.mfe = "L2_control_fitness", 
              L3.control.mfe = "L3_control_fitness", 
              L1.ifn.mfe = "L1_interferon_fitness", 
              L2.ifn.mfe = "L2_interferon_fitness", 
              L3.ifn.mfe = "L3_interferon_fitness")
      
      # Eliminates the overlaps of P2 and P3 to be able to join the three regions in a single df
      if (region[r] == "p2") {
        df = df %>%
          filter(!(site %in% c(847:851, 1430:1434)))
      }
      if (region[r] == "p3") {
        df = df %>%
          filter(!(site %in% c(1416:1429)))
      }
      
      # checks if the df is empty 
      if (nrow(joined_df) == 0) {
        joined_df = df
        } else {
        # Bind the columns of df to syn_df
        joined_df = bind_rows(joined_df, df)
      }
    }
      
    mfe_df = joined_df %>% mutate(precursor = case_when(
      site %in% 1:851 ~ "p1",
      site %in% 852:1429 ~ "p2",
      site %in% 1430:2185 ~ "p3")) |> 
      select(site, wtAA, mutAA, precursor, L1.control.mfe:L3.ifn.mfe, -wildtype,) %>% filter(wtAA != mutAA)
    
    rm(df, joined_df)


    ## Collect syn mutations

    # Get the list of syn mfe files 
    list_p1 = list.files(paste0("../intermediate_files/1.DMS_analysis_intermediate/p1_intermediate/mfe_syn/"), full.names = T)
    list_p2 = list.files(paste0("../intermediate_files/1.DMS_analysis_intermediate/p2_intermediate/mfe_syn/"), full.names = T)
    list_p3 = list.files(paste0("../intermediate_files/1.DMS_analysis_intermediate/p3_intermediate/mfe_syn/"), full.names = T)
    
    syn_df = NULL
    
    for (p1_file in list_p1){
    
      # Extract the core name by removing the "p1_" prefix and file extension
      core_name =  basename(p1_file)
      core_name = sub("_rel.enrich.csv$", "", core_name)
      
      # Find corresponding p2 and p3 files
      p2_file = list_p2[grepl(core_name, basename(list_p2))]
      p3_file = list_p3[grepl(core_name, basename(list_p3))]
      
      # Check if both p2 and p3 files are found
      if (length(p2_file) == 1 && length(p3_file) == 1) {
        
        # Read each file
        df1 = read.csv(p1_file, header = TRUE) 
        
        df2 = read.csv(p2_file, header = TRUE) %>% filter(!(site %in% c(847:851, 1430:1434)))
        
        df3 = read.csv(p3_file, header = TRUE) %>% filter(!(site %in% c(1416:1429)))
        
        # Combine the dataframes by rows
        combined_df = bind_rows(df1, df2, df3)
        
        # Add combined_df if syn_df is empty. 
        if (is.null(syn_df)) {
          syn_df = combined_df
        } else {
          syn_df = left_join(syn_df, combined_df, by =c("site", "wildtype", "wtAA", "mutAA"))
        }
      }
    }
    syn_df = select(syn_df, - wildtype) %>% 
      dplyr::rename(L1.control.mfe = "L1_control_fitness",
              L2.control.mfe = "L2_control_fitness", 
              L3.control.mfe = "L3_control_fitness", 
              L1.ifn.mfe = "L1_interferon_fitness", 
              L2.ifn.mfe = "L2_interferon_fitness", 
              L3.ifn.mfe = "L3_interferon_fitness") %>%
      mutate(precursor = case_when(
        site %in% 1:851 ~ "p1",
        site %in% 852:1429 ~ "p2",
        site %in% 1430:2185 ~ "p3"))

    rm(df1, df2, df3, df, combined_df, list_p1, list_p2, list_p3, 
    p1_file, p2_file, p3_file, core_name)

  # Now join mfe and syns into a single df
    
    final_df = bind_rows(mfe_df, syn_df) %>% arrange(site,mutAA)

    write.csv(final_df, paste0(out.dir, "/mfe_master_table.csv"), row.names = FALSE)

  }


  if(join_dels){

    for (r in seq_along(region)){
    # r=2
    df = read.csv(paste0("../intermediate_files/1.DMS_analysis_intermediate/", region[r], "_intermediate/combined_del_mfe/", region[r], "_mut_delmfe_collapsed.csv")) %>% 
      dplyr::rename(L1.control.mfe = "L1_control_fitness",
             L2.control.mfe = "L2_control_fitness", 
             L3.control.mfe = "L3_control_fitness", 
             L1.ifn.mfe = "L1_interferon_fitness", 
             L2.ifn.mfe = "L2_interferon_fitness", 
             L3.ifn.mfe = "L3_interferon_fitness")
    
    # Eliminates the overlaps of P2 and P3 to be able to join the three regions in a single df
    if (region[r] == "p2") {
      df = df %>%
        filter(!(site %in% c(847:851, 1430:1434)))
    }
    if (region[r] == "p3") {
      df = df %>%
        filter(!(site %in% c(1416:1429)))
    }
    
    # checks if the df is empty 
    if (nrow(joined_df) == 0) {
      joined_df = df
      } else {
      # Bind the columns of df to syn_df
      joined_df = bind_rows(joined_df, df)
    }
  }
    
  mfe_df = joined_df %>% mutate(precursor = case_when(
    site %in% 1:851 ~ "p1",
    site %in% 852:1429 ~ "p2",
    site %in% 1430:2185 ~ "p3")) |> 
    select(site, wildtype, precursor, L1.control.mfe:L3.ifn.mfe, -wildtype) 
  
  rm(df, joined_df)

    write.csv(mfe_df, paste0(out.dir, "/mfe_dels_table.csv"), row.names = FALSE)

  }


}







