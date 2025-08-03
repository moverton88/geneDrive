# 04_get_LOH_bounds.R ----
#------------------------------------------------------------------------------#
# The 04_get_LOH_bounds.R file takes the 'LOH_SNPs' object, detects the set
# of genotype tracts for each clone of a given hybrid. From these tracts,
# it marks LOH tracts within 10kb, merges them, marks terminal events, and
# saves .RData files for the LOH tracts and events
#   The script has the option to remove HCHB markers prior to LOH event
# detection. This option was only applied to the Overton etal. dataset, 
# since this was the only experiment which we could Sanger sequence to confirm 
# the accuracy of this filter. It detects HCHB markers by first detecting
# significantly biased windows from the 'win_df_tract' object generated with
# the 05_HCHB_windows.R script. HCHB markers are detected within HCHB windows
# by calculating the binomial test for each and applying B-H multiple testing
# correction. Markers that are significantly biased with this test are removed
#------------------------------------------------------------------------------#
# Inputs required from ini_script ------
## LOH_SNPs_file ----
## win_tract_file ----

#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)
BH_fdr <- 0.05

# LOHbounds_noHCHB_file <- gsub("_LOHbounds", "_LOHbounds_noHCHB", LOHbounds_file)

#------------------------------------------------------------------------------#
# Script parameters ----- 
filter_HCHBs <- grepl("Overton", proj_id) & ref_type == "dualFilt"

#------------------------------------------------------------------------------#
# Load LOH_SNPs ----- 
load(LOH_SNPs_file)

#------------------------------------------------------------------------------#
# Filter HCHBs ----- 
if(filter_HCHBs) {
  cat("Attempting to detect HCHB markers")
  load(win_tract_file)
  
  sig_HCHBwins <- win_df_tract %>% filter(rejectNull_BH) %>% select(CHROM, start, end)
  if(nrow(sig_HCHBwins) > 0) {
    HCHB_markers <- data.frame(NULL)
    for(i in 1:nrow(sig_HCHBwins)) {
      HCHB_CHROM <- sig_HCHBwins$CHROM[i]
      HCHB_start <- sig_HCHBwins$start[i]
      HCHB_end <- sig_HCHBwins$end[i]
      win_HCHB_markers <- LOH_SNPs %>% 
        filter(CHROM == HCHB_CHROM, POS >= HCHB_start, POS <= HCHB_end) %>% 
        group_by(POSi) %>%
        summarize(P1_conv = sum(GT == "0/0"),
                  P2_conv = sum(GT == "1/1"),
                  nConv = sum(GT != "0/1"),
                  p_binom = pbinom(ifelse(P1_conv > P2_conv, P2_conv, P1_conv), nConv, 0.5))
      HCHB_markers <- rbind(HCHB_markers, win_HCHB_markers)
    }
    
    HCHB_markers <- HCHB_markers %>% 
      BHcorrection(., p_col = "p_binom", FDR = BH_fdr) %>%
      ungroup() %>%
      mutate(neg_log_p = -log10(p_binom),
             f_P1 = P1_conv/nConv)
    
    HCHB_markers_remove <- HCHB_markers %>% filter(rejectNull_BH) %>% pull(POSi)
    n_HCHB_markers <- length(HCHB_markers_remove)
    
    LOH_SNPs <- LOH_SNPs %>% filter(!POSi %in% HCHB_markers_remove)
    cat(glue("{n_HCHB_markers} HCHB markers detected and removed")
    
  } else {
    cat("No HCHB markers detected, LOHbounds filename will still include 'noHCHB' tag")
  }
  
}

IDs <- LOH_SNPs %>%
  filter(!ID %in% anc_ID) %>%
  distinct(ID) %>% arrange(ID) %>%
  pull(ID) %>% as.character()

all_GT_bounds <- LOH_SNPs %>%
  filter(!ID %in% anc_ID) %>%
  arrange(ID, POSi) %>%
  mutate(ID = factor(ID, levels = IDs)) %>%
  EstDataBounds(., rm_noData = T)

# Mark LOH regions belonging to complex events
all_GT_bounds <- all_GT_bounds %>% 
  MarkLOHcomplexes(., gap = 10000)

all_GT_bounds$start_POS <- ConvertPosIndicies(all_GT_bounds, 
                                              pos_col = "start_POSi", index_out = "POS")
all_GT_bounds$end_POS <- ConvertPosIndicies(all_GT_bounds, 
                                            pos_col = "end_POSi", index_out = "POS")
all_GT_bounds$est_start_POS <- ConvertPosIndicies(all_GT_bounds, 
                                            pos_col = "est_start", index_out = "POS")
all_GT_bounds$est_end_POS <- ConvertPosIndicies(all_GT_bounds, 
                                          pos_col = "est_end", index_out = "POS")

all_GT_bounds <- all_GT_bounds %>% CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 

all_GT_bounds <- all_GT_bounds %>%
  mutate(ID = factor(ID, IDs))

all_LOH_tracts <- all_GT_bounds %>% 
  filter(GT != "0/1")

all_LOHbounds_merge <- all_GT_bounds %>%
  MergeComplexLOHs() %>%
  MarkTerminalLOHs(ancHet = LOH_SNPs) %>%
  filter(GT != "0/1") %>%
  mutate(ID = factor(ID, IDs))

save(all_GT_tracts, file = LOH_tracts_file)
save(all_LOH_tracts, file = LOH_tracts_file)

if(filter_HCHBs) {
  save(all_LOHbounds_merge, file = LOHbounds_noHCHB_file)
} else {
  save(all_LOHbounds_merge, file = LOHbounds_file)
}

