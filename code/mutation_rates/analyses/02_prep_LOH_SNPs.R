#------------------------------------------------------------------------------#
# The 02_prep_LOH_SNPs.R file processes the .RData table of genotypes across
# clones in an experiment and filters sites to heterozygous markers for 
# detecting LOH events from a single experiment
# It also counts the number of unique sites and number of clones
#------------------------------------------------------------------------------#

# Script parameters -----
if(!exists("marker_consens")) {
  marker_consens <- 3
}

if(!exists("ini_script")) {
  cat("Must set object 'ini_script' to the path for the project 01_initialize.R script")
  
  # base_dir <- "./"
  # proj_id <- c("Overton", "Sui", "Pankajam", paste0("Dutta_H0", 1:9))[1]
  # proj_dir <- paste0(base_dir, proj_id, "/")
  # ini_script <- paste0(proj_dir, "code/01_initialize.R")
  
} else if(!exists(ref_type)) {
  cat("Must set object 'ref_type' to one of:\ntype, P1, P2, dual, or dualFilt")
} else if(!ref_type %in% c("type", "P1", "P2", "dual", "dualFilt")) {
  cat("Must set object 'ref_type' to one of:\ntype, P1, P2, dual, or dualFilt")
} else {
  
  #----------------------------------------------------------------------------#
  # Initialize
  source(ini_script)
  
  #----------------------------------------------------------------------------#
  # Load haploid parent .vcf files ----- 
  # filter to unique SNPs to obtain expected heterozygous marker sites
  if(P1 == "S288C") {
    P2xS288C_SNPs <- ParseParentVCF(P2xS288C_SNPs_file)
    P1xP2_SNPs <- P2xS288C_SNPs %>% 
      filter(nchar(REF) == 1, nchar(ALT) == 1) %>%
      arrange(POSi)
  } else {
    P1xS288C_SNPs <- ParseParentVCF(P1xS288C_SNPs_file) %>% 
      filter(nchar(REF) == 1, nchar(ALT) == 1) %>%
      mutate(Parent = "P1")
    P2xS288C_SNPs <- ParseParentVCF(P2xS288C_SNPs_file) %>% 
      filter(nchar(REF) == 1, nchar(ALT) == 1) %>%
      mutate(Parent = "P2")
    intersect_POSi <- intersect(P1xS288C_SNPs$POSi, P2xS288C_SNPs$POSi)
    P1xP2_SNPs <- rbind(P1xS288C_SNPs %>% filter(!POSi %in% intersect_POSi), 
                        P2xS288C_SNPs %>% filter(!POSi %in% intersect_POSi)) %>%
      arrange(POSi)
  }
  
  #----------------------------------------------------------------------------#
  # Load genotypes object 'SNPs_merge_finalGT' -----
  if(grepl("dual", ref_type)){
    SNPs_file <- dual_ref_callset
    load(SNPs_file)
    
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
      filter(QUAL_P1call >= qual_thrsh | QUAL_P2call >= qual_thrsh)
  } else {
    SNPs_file <- type_ref_callset
    load(SNPs_file)
    
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
      filter(QUAL >= qual_thrsh)
  }
  
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
    select(-contains("QUAL"))
  
  if(!any(colnames(SNPs_merge_finalGT) == "f_Alt")) {
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>% AddDPinfo()
  }
  
  if(!any(colnames(SNPs_merge_finalGT) == "Line") |
     !any(colnames(SNPs_merge_finalGT) == "Rep")) {
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
      CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 
  }
  
  low_coverage_IDs <- SNPs_merge_finalGT %>%
    count(ID) %>% 
    filter(n < min_genotypedSites_perClone) %>%
    pull(ID)
  
  if(length(low_coverage_IDs > 0)) {
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
      filter(!ID %in% low_coverage_IDs)
  }
  
  if(proj_id == "Overton") {
    SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
      filter(!ID %in% c(contaminated, bad_seq),
             !Line %in% c(triploid_Lines, no_Anc))
    
    anc_ID <- anc_ID[!substr(anc_ID, 1, 3) %in% c(triploid_Lines, no_Anc)]
    
    if(grepl(P2, SNPs_file)) {
      SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
        filter(GT %in% GT_levels) %>%
        mutate(Ref_DP_P2call = Ref_DP_final, Alt_DP_P2call = Alt_DP_final) %>%
        select(!contains("final")) %>%
        merge(., P2xS288C_SNPs %>% select(c(1:5, GT)), 
              by = c("CHROM", "POS", "POSi"), 
              suffixes = c("_P2call", "_P1call"), all.x = T, sort = F) %>%
        mutate(GT_P1call = "0/1") %>% 
        arrange(ID, POSi) %>%
        SwapCrossedAlleles(., annotated_POSi = P2xS288C_SNPs$POSi) %>% 
        select(-contains("P1call")) %>%
        mutate(REF = REF_P2call, ALT = ALT_P2call, 
               Ref_DP_final = Ref_DP_P2call, Alt_DP_final = Alt_DP_P2call,
               Sum_DP_final = Ref_DP_final + Alt_DP_final,
               f_Alt = Ref_DP_final/Sum_DP_final,
               GT = GT_P2call) %>%
        select(-contains("P2call"))
    }
  }
  
  SNPs_merge_finalGT$Anc <- SNPs_merge_finalGT$ID %in% anc_ID
  
  #----------------------------------------------------------------------------#
  # Filter genotypes to heterozygous marker sites ----
  
  final_cols <- c("CHROM", "POS", "POSi", "Line", "Rep", "ID", 
                  "GT", "GQ", "Ref_DP_final", "Alt_DP_final", 
                  "Sum_DP_final", "f_Alt", "Anc")
  
  if(any(grepl("filt", ref_type, ignore.case = T))) {
    LOH_SNPs <- SNPs_merge_finalGT %>%
      MarkTelomeres(., chrom_bounds = chrom_bounds_Ref, 
                    telo_length = telo_length) %>%
      filter(!telo) %>% select(-telo) %>%
      DetectAneuploids(.) %>%
      filter(!aneuploid) %>% select(-aneuploid) %>%
      filter(POSi %in% P1xP2_SNPs$POSi) %>%
      filter(!BB_reject) %>%
      select(all_of(final_cols)) %>%
      AncGTsites(anc_GT = "0/1", .anc_id = anc_ID, n_consens = marker_consens)
  } else {
    LOH_SNPs <- SNPs_merge_finalGT %>%
      MarkTelomeres(., chrom_bounds = chrom_bounds_Ref, 
                    telo_length = telo_length) %>%
      filter(!telo) %>% select(-telo) %>%
      DetectAneuploids(.) %>%
      filter(!aneuploid) %>% select(-aneuploid) %>%
      filter(POSi %in% P1xP2_SNPs$POSi) %>%
      select(all_of(final_cols)) %>% 
      AncGTsites(anc_GT = "0/1", .anc_id = anc_ID, n_consens = het_consens)
  }
  
  #----------------------------------------------------------------------------#
  # Get clone IDs and marker positions ----
  IDs_wAnc <- SNPs_merge_finalGT %>% distinct(ID) %>% 
    arrange(ID) %>% pull(ID) %>% as.character()
  IDs <- LOH_SNPs %>% distinct(ID) %>% filter(!ID %in% anc_ID) %>% 
    arrange(ID) %>% pull(ID)
  markers <- LOH_SNPs %>% distinct(POSi) %>% arrange(POSi) %>% pull(POSi)
  
  #----------------------------------------------------------------------------#
  # Save tables and objects ----
  save(LOH_SNPs, file = LOH_SNPs_file)
  save(IDs_wAnc, file = gsub("LOH_SNPs", "IDs_wAnc", LOH_SNPs_file))
  save(IDs, file = gsub("LOH_SNPs", "IDs", LOH_SNPs_file))
  save(markers, file = gsub("LOH_SNPs", "SNP_markers", LOH_SNPs_file))
}
