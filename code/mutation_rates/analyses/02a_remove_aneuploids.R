#------------------------------------------------------------------------------#
# The 02a_remove_aneuploids.R file processes the LOH_SNPs.RData table
# to detect aneuploid chromosomes among clones. If remove_aneu == TRUE, removes 
# aneuploids.
#
# Determination of aneuploids:
# If there is loss of one homolog, but the other remains intact,
# we expect relative depth to be ~0 for the lost homolog,
# ~1 for the intact, and a complete LOH. If there is amplification of one homolog and
# the other remains intact, we expect ~2 and ~1 for their relative
# depths respectively, and a high proportion of heterozygosity. 
# If there are gene conversions, we expect an inverse
# relationship between relative depths with slope = -1, up to the points 
# (0,2) and (2,0), which indicate complete loss or single amplification. If there is
# relative depth ~2 and ~0.5, it probably indicates extensive LOH and
# possible CNV. 
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

# Script parameters -----
# Following values are mean fraction of reads across each chromosome
max_depth_lost_chr <- 0.05
single_copy_depth_range <- c(0.75, 1.75)
dbl_copy_depth_range <- c(1.75, 8/3)
fract_het_nonloss <- 0.75

#------------------------------------------------------------------------------#
# Load LOH_SNPs ----- 
load(LOH_SNPs_file)

# Calculate mean read depths for each Chr and clone
all_chr_DP <- LOH_SNPs %>%
  dplyr::group_by(Line, Rep, ID, CHROM) %>% 
  dplyr::summarise(Ref_DP = mean(Ref_DP_final, na.rm = T),
                   Alt_DP = mean(Alt_DP_final, na.rm = T),
                   mean_DP = mean(Sum_DP_final, na.rm = T),
                   f_Het = sum(GT == "0/1")/sum(GT != "./.")) %>%
  mutate(ID_CHROM = paste0(ID, "_", CHROM))

# Normalize read depths at each site by the mean genome read depth by clone
# Notice, this does not weight Chr by length
all_chr_DP <- all_chr_DP %>% 
  group_by(ID) %>% 
  mutate(f_Ref_DP = Ref_DP/mean(mean_DP),
         f_Alt_DP = Alt_DP/mean(mean_DP),
         f_Sum_DP = mean_DP/mean(mean_DP))


# Calculate the fractional difference between the fractional depth of each Chr in each clone
# and the mean depth of that chromosome
all_chr_DP <- all_chr_DP %>% 
  group_by(CHROM) %>% 
  mutate(f_CHROM_Ref_DP = f_Ref_DP/mean(f_Ref_DP),
         f_CHROM_Alt_DP = f_Alt_DP/mean(f_Alt_DP),
         f_CHROM_Sum_DP = f_Sum_DP/mean(f_Sum_DP))

all_chr_DP <- all_chr_DP %>%
  mutate(aneu_state = case_when(
            f_CHROM_Ref_DP < max_depth_lost_chr & 
              f_CHROM_Alt_DP > single_copy_depth_range[1] & f_CHROM_Alt_DP <= single_copy_depth_range[2] ~ 
              "BYloss_RMsame",
            f_CHROM_Ref_DP < max_depth_lost_chr & 
              f_CHROM_Alt_DP > single_copy_depth_range[2] & f_CHROM_Alt_DP < dbl_copy_depth_range[2] ~ 
              "BYloss_RMgain1",
            f_CHROM_Alt_DP < max_depth_lost_chr & 
              f_CHROM_Ref_DP > single_copy_depth_range[1] & f_CHROM_Ref_DP <= single_copy_depth_range[2] ~ 
              "BYsame_RMloss",
            f_CHROM_Alt_DP < max_depth_lost_chr & 
              f_CHROM_Ref_DP > single_copy_depth_range[2] & f_CHROM_Ref_DP < dbl_copy_depth_range[2] ~ 
              "BYgain1_RMloss",
            f_Het > fract_het_nonloss & 
              f_CHROM_Alt_DP > single_copy_depth_range[1] & f_CHROM_Alt_DP < single_copy_depth_range[2] & 
              f_CHROM_Ref_DP > dbl_copy_depth_range[1] & f_CHROM_Ref_DP < dbl_copy_depth_range[2] ~ 
              "BYgain1_RMsame",
            f_Het > fract_het_nonloss & 
              f_CHROM_Ref_DP > single_copy_depth_range[1] & f_CHROM_Ref_DP < single_copy_depth_range[2] & 
              f_CHROM_Alt_DP > dbl_copy_depth_range[1] & f_CHROM_Alt_DP < dbl_copy_depth_range[2] ~ 
              "BYsame_RMgain1",
            f_CHROM_Ref_DP >= dbl_copy_depth_range[2] ~ 
              "BYgain_multi",
            f_CHROM_Alt_DP >= dbl_copy_depth_range[2] ~ 
              "RMgain_multi",
            .default = "none")) %>%
  mutate(CHROM_state = case_when(grepl("loss", aneu_state) & !grepl("gain", aneu_state) ~ "loss",
                                 grepl("gain", aneu_state) & !grepl("loss", aneu_state) ~ "gain",
                                 grepl("loss", aneu_state) & grepl("gain", aneu_state) ~ "swap",
                                 .default = "none"))

aneuCounts <- all_chr_DP %>%
  filter(CHROM_state != "none") %>%
  dplyr::ungroup() %>%
  dplyr::count(CHROM, CHROM_state) %>%
  complete(., CHROM, CHROM_state, fill = list(n = 0))

aneuploid_chr_DP <- all_chr_DP %>% filter(CHROM_state == "loss")

LOH_SNPs <- LOH_SNPs %>%
  ungroup() %>%
  mutate(ID_CHROM = paste0(ID, "_", CHROM),
         aneu = ID_CHROM %in% aneuploid_chr_DP$ID_CHROM)
  
if(remove_aneu) {
  LOH_SNPs <- LOH_SNPs %>%
    filter(!aneu) %>%
    select(-aneu)
}

save(LOH_SNPs, file = LOH_SNPs_file)

