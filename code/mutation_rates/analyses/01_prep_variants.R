###############################################################################
# Uses objects from 01_initialize_analyses and functions from 
# import_functions.R and analysis_functions.R to load in VCF files and 
# convert to data.frames.

###############################################################################

# Script parameters -----
if(!exists("marker_consens")) {
  marker_consens <- 3
}

if(!exists("ini_script")) {
  cat("Must set object 'ini_script' to the path for the project 01_initialize.R script")
  
  # proj_dir <- "./"
  # ini_script <- paste0(proj_dir, "code/01_initialize.R")
  
}


#----------------------------------------------------------------------------#
# Initialize
source(ini_script)

#----------------------------------------------------------------------------#
# Load haploid parent .vcf files ----- 
# filter to unique SNPs to obtain expected heterozygous marker sites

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


#----------------------------------------------------------------------------#
# Load SNP variant file ----- 
SNPs_file <- dual_ref_callset
load(SNPs_file)

SNPs_merge_finalGT <- SNPs_merge_finalGT %>%
  filter(QUAL_P1call >= qual_thrsh | QUAL_P2call >= qual_thrsh,
         !(POSi >= HCHB_POSi_range[1] & POSi <= HCHB_POSi_range[2]))

if(!any(colnames(SNPs_merge_finalGT) == "f_Alt")) {
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% AddDPinfo()
}

if(!any(colnames(SNPs_merge_finalGT) == "Line") |
   !any(colnames(SNPs_merge_finalGT) == "Rep")) {
  SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
    CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) 
}

SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
  mutate(existing_SNP = POSi %in% P1xP2_SNPs$POSi)

# Impute genotypes of missing ancestors from end-point clone data
SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
  filter(!ID %in% paste0(no_Anc, "00")) %>%
  InferMissingFounders(missing_founders = no_Anc,
                       het_support = het_consensus,
                       hom_support = hom_consensus)

SNPs_merge_finalGT <- SNPs_merge_finalGT %>% 
  MarkTelomeres(., telo_length = telo_length) %>%
  filter(!telo) %>% select(-telo) %>%
  DetectAneuploids(.) %>%
  filter(!aneuploid) %>% select(-aneuploid)

# save(SNPs_merge_finalGT, file = paste0(data_int_dir, "all_BYxRM_SNPs_wInfAnc.RData"))

# Get sites that are het in the founders for LOH detection
#######################################################################

final_cols <- c("CHROM", "POS", "POSi", "Line", "Rep", "ID", 
                "GT", "GQ", "Ref_DP_final", "Alt_DP_final", 
                "Sum_DP_final", "f_Alt", "Anc")

# For each founder group, collect calls in all clones that are Het in the founder
LOH_SNPs <- SNPs_merge_finalGT %>%
  filter(POSi %in% P1xP2_SNPs$POSi) %>%
  filter(!BB_reject) %>%
  select(all_of(final_cols)) %>%
  AncGTsites(anc_GT = "0/1", .anc_id = anc_ID, n_consens = marker_consens)

# Make vectors of all sites for all clones and all LOH sites for all clones
LOH_rows <- paste0(LOH_SNPs$ID, "_", LOH_SNPs$POSi)
SNP_rows <- SNPs_merge_finalGT %>% 
  mutate(rows = paste0(ID, "_", POSi)) %>%
  pull(rows)

# loh_rows <- SNP_rows %in% LOH_rows

existing_SNP <- P1xP2_SNPs$POSi

# Find sites for each clone not included in the LOH set. 
# After excluding annotated SNPs, the remainder are putative de novo mutations
denovo_rows <- !SNP_rows %in% LOH_rows
denovo_SNPs <- SNPs_merge_finalGT %>% 
  filter(denovo_rows, !POSi %in% existing_SNP, 
         !BB_reject) %>% 
  select(all_of(c(final_cols, "REF_P1call", "ALT_P2call"))) 

# Write table files -----
# save(LOH_SNPs, file = LOH_SNPs_file)
# save(denovo_SNPs, file = denovo_SNPs_file)
