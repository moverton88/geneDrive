# 05_count_and_correct_LOH_rates.R ----
#------------------------------------------------------------------------------#
# The 05_count_and_correct_LOH_rates.R script operates on the Reported and 
# Revised 'all_LOHbounds_merge' objects for each experiment, counts the 
# detected events among clones, calculates the number of undetected events 
# for each length bin, calculates the detected and corrected LOH event rates,
# and merges all experiments together for each output object.
#------------------------------------------------------------------------------#
# Inputs required from ini_script ------
## all_LOHbounds_merge -----
## n_gens -----

#------------------------------------------------------------------------------#
# Input parameters -----
# ref_type <- "dualFilt"
ds <- "Revised"

bin_width <- 1/3
bin_max <- 7
min_bin_n <- 0

## LOH length bins for survival bias correction -----
log_bins <- seq(-bin_width/2, bin_max + bin_width/2, bin_width)
log_bins_df <- data.frame(bin = log_bins, upper_bin = c(log_bins[-1], bin_max + 3 * bin_width/2))
log_bins_df$label <- paste0(round(log_bins_df$bin, 3), " - ", round(log_bins_df$upper_bin, 3))

#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

## Input files -----

## Output files -----

#------------------------------------------------------------------------------#
## Set objects to assemble -----
LOHbounds_Rev <- data.frame(NULL)
LOHbounds_crct_Rev <- data.frame(NULL)
BPrates_byClone_Rev <- data.frame(NULL)
BPrates_byHybrid_Rev <- data.frame(NULL)
BPrates_IvT_byClone_Rev <- data.frame(NULL)
BPrates_IvT_byHybrid_Rev <- data.frame(NULL)
LOHrates_byClone_Rev <- data.frame(NULL)
LOHrates_byHybrid_Rev <- data.frame(NULL)
LOHrates_IvT_byClone_Rev <- data.frame(NULL)
LOHrates_IvT_byHybrid_Rev <- data.frame(NULL)
LOHlengths_crct_IvT_Rev <- data.frame(NULL)

#------------------------------------------------------------------------------#
## Get project and hybrid info -----
#### names -----
.hybrid <- paste0(P1, "x", P2)

.proj_hybrid <- paste0(proj_id, "_", .hybrid)

#### number of generations and clones -----
.n_gens <- n_gens

load(markers_file)
n_markers <- length(markers)

load(file = gsub("LOH_SNPs", "IDs", LOH_SNPs_file))
#------------------------------------------------------------------------------#
## Load LOH bounds object -----
load(LOHbounds_file)

cols_rm <- c("value", "LOH_k", "est_conv_length")

all_LOHbounds_merge <- all_LOHbounds_merge %>%
  data.frame() %>%
  select(!any_of(cols_rm)) %>%
  select(Tx, Line, Rep, ID, CHROM, est_start, est_end, est_start_POS, est_end_POS, 
         est_length, GT, isTerm) %>%
  mutate(hybrid = Tx,
         proj_line = proj_id,
         proj_hybrid = .proj_hybrid,
         dataset = ds) 

Txs <- c("N", "H", "F")

for(tx in Txs) {
  .hybrid <- tx
  all_LOHbounds_merge_tx <- all_LOHbounds_merge_gd %>%
    filter(hybrid == .hybrid) %>%
    mutate(ID = factor(ID, grep(paste0(.hybrid, "_"), IDs, value = T)))
  
  .n_clones <- length(grep(paste0(.hybrid, "_"), IDs, value = T))
  
  # Calculate rates -----
  ### Fraction of genome affected by tLOH events -----
  mean_term_Conv <- all_LOHbounds_merge_tx %>%
    filter(isTerm) %>%
    group_by(ID) %>%
    summarize(conv_length = sum(est_length)) %>%
    ungroup() %>%
    mutate(f_Conv = conv_length/g_length_eff) %>%
    summarize(mean_Conv = mean(f_Conv)) %>%
    pull(mean_Conv)
  
  ## perClone iLOH event rate with correction -----
  iLOHcounts_normalized_byClone <- all_LOHbounds_merge_tx %>%
    filter(!isTerm) %>%
    mutate(ID = as.character(ID)) %>%
    reframe(CorrectLengthSurvivalBias(., .log_bins_df = log_bins_df, 
                                      .n_markers = n_markers_Rev,
                                      .g_length = g_length_eff)) %>% 
    filter(grepl("H_", ID)) %>%
    mutate(n_LOH_crct = n_LOH_crct / (1 - mean_term_Conv),
           event_per_gnm_rate = n_LOH / .n_gens / (1 - mean_term_Conv),
           event_per_gnm_crct = n_LOH_crct / .n_gens,
           isTerm = F) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  ### perHybrid iLOH event rate with correction -----
  iLOHcounts_normalized_byHybrid <- iLOHcounts_normalized_byClone %>% 
    rename(n_LOH_ID = n_LOH,
           n_LOH_crct_ID = n_LOH_crct) %>%
    ungroup() %>%
    # group_by(Tx) %>%
    summarize(isTerm = F,
              n_LOH = sum(n_LOH_ID),
              n_LOH_crct = sum(n_LOH_crct_ID),
              event_per_gnm_rate = mean(n_LOH_ID / .n_gens),
              event_per_gnm_se = se(n_LOH_ID / .n_gens),
              event_per_gnm_crct = mean(n_LOH_crct_ID / .n_gens),
              event_per_gnm_crct_se = se(n_LOH_crct_ID / .n_gens)) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  ### perArm tLOH event rate with correction -----
  # Calculate perClone tLOH count using P0 method
  # Lamda_arm = -ln(fraction of clones with 0 count on arm)
  tLOHcounts_normalized_perArm <- all_LOHbounds_merge_tx %>%
    GetLOHcoordinates() %>%
    filter(isTerm) %>% 
    mutate(CHROM_arm = factor(paste0(CHROM, "_", ifelse(dist_cent_mid < 0, "L", "R")))) %>%
    select(ID, CHROM_arm, est_length) %>%
    rbind(., data.frame(ID = "PC", 
                        CHROM_arm = paste0(rep(str_pad(1:16, 2, pad = "0"),
                                               each = 2), c("_L", "_R")),
                        est_length = 1E4)) %>%
    ungroup() %>%
    mutate(ID = factor(ID, levels = c(IDs, "PC"))) %>%
    count(ID, CHROM_arm, .drop = F) %>%
    group_by(CHROM_arm) %>%
    summarize(CHROM_arm_n = sum(n),
              CHROM_arm_P0 = -log(sum(n == 0)/n()) * (.n_clones + 1),
              CHROM_arm_mean = sum(n)/(.n_clones + 1),
              CHROM_arm_P0_rate = -log(sum(n == 0)/n()))
  
  #### tLOH rate correction factor -----
  tLOH_crctFactor <- tLOHcounts_normalized_perArm %>%
    ungroup() %>%
    summarize(isTerm = T,
              tot_LOH = sum(CHROM_arm_n),
              tot_LOH_crct = sum(CHROM_arm_P0),
              crct_factor = tot_LOH_crct/tot_LOH)
  
  tLOHcounts_normalized_byClone <- all_LOHbounds_merge_tx %>%
    filter(isTerm) %>%
    count(ID, .drop = F) %>%
    mutate(n_LOH = n,
           n_LOH_crct = n * tLOH_crctFactor$crct_factor,
           event_per_gnm_rate = n_LOH / .n_gens,
           event_per_gnm_crct = n_LOH_crct / .n_gens,
           isTerm = T) %>%
    select(-n) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  ### perHybrid tLOH event rate with correction -----
  tLOHcounts_normalized_byHybrid <- tLOHcounts_normalized_byClone %>% 
    rename(n_LOH_ID = n_LOH,
           n_LOH_crct_ID = n_LOH_crct) %>%
    ungroup() %>%
    # group_by(Tx) %>%
    summarize(isTerm = T,
              n_LOH = sum(n_LOH_ID),
              n_LOH_crct = sum(n_LOH_crct_ID),
              event_per_gnm_rate = mean(n_LOH_ID / .n_gens),
              event_per_gnm_se = se(n_LOH_ID / .n_gens),
              event_per_gnm_crct = mean(n_LOH_crct_ID / .n_gens),
              event_per_gnm_crct_se = se(n_LOH_crct_ID / .n_gens)) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  # Construct IvT corrected dataset tables -----
  LOHcounts_normalized_IvT_byClone <- rbind(iLOHcounts_normalized_byClone,
                                            tLOHcounts_normalized_byClone)
  
  LOHcounts_normalized_IvT_byHybrid <- rbind(iLOHcounts_normalized_byHybrid,
                                             tLOHcounts_normalized_byHybrid)
  
  # Construct overall corrected dataset tables -----
  # For total BPrates, sum iLOH and tLOH events for each clone
  LOHcounts_normalized_byClone <- rbind(iLOHcounts_normalized_byClone,
                                        tLOHcounts_normalized_byClone) %>%
    rename(n_LOH_ID = n_LOH,
           n_LOH_crct_ID = n_LOH_crct) %>%
    group_by(ID) %>%
    summarize(n_LOH = sum(n_LOH_ID),
              n_LOH_crct = sum(n_LOH_crct_ID),
              event_per_gnm_rate = sum(n_LOH_ID) / .n_gens,
              event_per_gnm_crct = sum(n_LOH_crct_ID) / .n_gens) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  # Overall BP rate for focal hybrid -----
  LOHcounts_normalized_byHybrid <- LOHcounts_normalized_byClone %>%
    rename(n_LOH_ID = n_LOH,
           n_LOH_crct_ID = n_LOH_crct) %>%
    group_by(Tx) %>%
    summarize(n_LOH = sum(n_LOH_ID),
              n_LOH_crct = sum(n_LOH_crct_ID),
              event_per_gnm_rate = mean(n_LOH_ID / .n_gens),
              event_per_gnm_se = se(n_LOH_ID / .n_gens),
              event_per_gnm_crct = mean(n_LOH_crct_ID / .n_gens),
              event_per_gnm_crct_se = se(n_LOH_crct_ID / .n_gens)) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  
  BPrates_byClone_Rev <- rbind(BPrates_byClone_Rev, LOHcounts_normalized_byClone)
  BPrates_byHybrid_Rev <- rbind(BPrates_byHybrid_Rev, LOHcounts_normalized_byHybrid)
  BPrates_IvT_byClone_Rev <- rbind(BPrates_IvT_byClone_Rev, LOHcounts_normalized_IvT_byClone)
  BPrates_IvT_byHybrid_Rev <- rbind(BPrates_IvT_byHybrid_Rev, LOHcounts_normalized_IvT_byHybrid)
  
  ## Construct corrected length histogram tables -----
  p_detect_IvT_gd <- all_LOHbounds_merge_tx %>%
    group_by(isTerm, .drop = F) %>%
    group_modify(.f = ~ CalcPrDetectLOH(.x, .n_markers = n_markers_Rev, 
                                        .log_bins_df = log_bins_df, 
                                        .min_bin_n = min_bin_n,
                                        .g_length = g_length_eff)) %>%
    mutate(n_undetect = round(n_crct) - n,
           hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  all_LOHbounds_crct_tx <- p_detect_IvT_gd %>%
    ungroup() %>%
    filter(Tx_ID == "D", !isTerm) %>%
    reframe(AddUndetectedLOHbounds(., all_LOHbounds_merge_tx %>% filter(Tx_ID == "D"))) %>%
    mutate(Tx_ID = "D",
           hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  # Calculate byClone conversion rates -----
  LOHrates_byClone_h <- all_LOHbounds_merge_tx %>%
    group_by(ID, .drop = F) %>%
    summarise(conv_length = sum(est_length)) %>%
    mutate(f_Conv = conv_length/g_length_eff,
           per_bp_rate = f_Conv/.n_gens,
           log_per_bp_rate = log10(per_bp_rate)) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  # Calculate byHybrid conversion rates -----
  LOHrates_byHybrid_h <- LOHrates_byClone_h %>%
    summarize(f_Conv = mean(f_Conv),
              per_bp_mean = mean(per_bp_rate),
              per_bp_se = se(per_bp_rate)) %>%
    mutate(hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  # Calculate byClone IvT conversion rates -----
  LOHrates_IvT_byClone_h <- all_LOHbounds_merge %>%
    group_by(isTerm, ID, .drop = F) %>%
    summarise(conv_length = sum(est_length)) %>%
    mutate(f_Conv = conv_length/g_length_eff,
           per_bp_rate = f_Conv/.n_gens,
           log_per_bp_rate = log10(per_bp_rate),
           hybrid = .hybrid,
           proj_line = proj_id,
           proj_hybrid = .proj_hybrid,
           dataset = ds)
  
  # Calculate byHybrid IvT conversion rates -----
  LOHrates_IvT_byHybrid_h <- LOHrates_IvT_byClone_h %>%
    group_by(isTerm) %>%
    summarize(f_Conv = mean(f_Conv),
              per_bp_mean = mean(per_bp_rate),
              per_bp_se = se(per_bp_rate),
              hybrid = .hybrid,
              proj_line = proj_id,
              proj_hybrid = .proj_hybrid,
              dataset = ds)
  
  # Bind together Revised objects -----
  LOHbounds_Rev <- rbind(LOHbounds_Rev, all_LOHbounds_merge_Rev)
  
  BPrates_IvT_byClone_Rev <- rbind(BPrates_IvT_byClone_Rev, LOHcounts_normalized_IvT_byClone)
  BPrates_IvT_byHybrid_Rev <- rbind(BPrates_IvT_byHybrid_Rev, LOHcounts_normalized_IvT_byHybrid)
  BPrates_byClone_Rev <- rbind(BPrates_byClone_Rev, LOHcounts_normalized_byClone)
  BPrates_byHybrid_Rev <- rbind(BPrates_byHybrid_Rev, LOHcounts_normalized_byHybrid)
  
  all_LOHbounds_crct <- rbind(all_LOHbounds_crct,
                              all_LOHbounds_crct_tx)
  
  LOHrates_IvT_byClone_Rev <- rbind(LOHrates_IvT_byClone_Rev, LOHrates_IvT_byClone_h)
  LOHrates_IvT_byHybrid_Rev <- rbind(LOHrates_IvT_byHybrid_Rev, LOHrates_IvT_byHybrid_h)
  
  LOHrates_byClone_Rev <- rbind(LOHrates_byClone_Rev, LOHrates_byClone_h)
  LOHrates_byHybrid_Rev <- rbind(LOHrates_byHybrid_Rev, LOHrates_byHybrid_h)
  
  LOHlengths_crct_IvT_Rev <- rbind(LOHlengths_crct_IvT_Rev, p_detect_IvT_Rev)
  LOHbounds_crct_Rev <- rbind(LOHbounds_crct_Rev, all_LOHbounds_crct)
  
}

# Save output files -----
# Revised tables -----
save(BPrates_byClone_Rev, file = BPrates_byClone_Rev_file)
save(BPrates_byHybrid_Rev, file = BPrates_byHybrid_Rev_file)

save(LOHrates_byClone_Rev, file = LOHrates_byClone_Rev_file)
save(LOHrates_byHybrid_Rev, file = LOHrates_byHybrid_Rev_file)

save(BPrates_IvT_byClone_Rev, file = BPrates_IvT_byClone_Rev_file)
save(BPrates_IvT_byHybrid_Rev, file = BPrates_IvT_byHybrid_Rev_file)

save(LOHrates_IvT_byClone_Rev, file = LOHrates_IvT_byClone_Rev_file)
save(LOHrates_IvT_byHybrid_Rev, file = LOHrates_IvT_byHybrid_Rev_file)

save(LOHlengths_crct_IvT_Rev, file = LOHlengths_crct_IvT_hist_Rev_file)

save(LOHbounds_Rev, file = LOHbounds_Rev_file)
save(LOHbounds_crct_Rev, file = LOHbounds_crct_Rev_file)

LOHbounds_gd_file <- paste0(data_int_dir, "all_LOHbounds_merge.tsv")
all_LOHbounds_merge %>%
  mutate(homolog = ifelse(GT == "0/0", "BY", "RM"),
         rom_CHROM = chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)],
         arm = substr(CHROM_arm, 4, 4)) %>%
  arrange(Tx_ID, ID, CHROM, start_POS) %>%
  select(Strain = Tx_ID, ID, Chr = rom_CHROM, arm, start_POS, end_POS, est_start_POS, est_end_POS,
         homolog, type, est_length, n_markers = length) %>%
  write_tsv(., file = LOHbounds_gd_file, col_names = T)
