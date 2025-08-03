
#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

#------------------------------------------------------------------------------#
# Load in data -----
load(denovo_SNPs_file)
load(gsub("LOH_SNPs", "IDs", LOH_SNPs_file))

#------------------------------------------------------------------------------#
# Probability of two mutations at the same position -----
diploid_g_length <- 2 * g_length
exp_n_PMs <- 1.67E-10 * n_gens * diploid_g_length

# tot_clones <- sum(tx_SNMrate$n_clones_SNM)
tot_clones <- 229
c_comb <- tot_clones*(tot_clones - 1)/2
p_match <- exp_n_PMs/(diploid_g_length)/4

p_dup_mut <- 1 - (1 - (p_match))^c_comb

p_dup_out <- c()
for(i in 1:100) {
  n_dup_muts <- 0
  j <- 0
  while(n_dup_muts == 0) {
    dup_muts <- anyDuplicated(as.vector(replicate(tot_clones, sample(1:(diploid_g_length), exp_n_PMs))))
    n_dup_muts <- sum(dup_muts > 0)
    j <- i + 1
  }
  p_dup_out <- c(p_dup_out, j)
  if(i %% 10 == 0) {
    print(paste0("Iteration", i, "/100"))
  }
}
mean(p_dup_out)

exp_n_indels <- 5E-12 * n_gens * diploid_g_length
c_comb <- tot_clones*(tot_clones - 1)/2
p_match <- exp_n_indels/(diploid_g_length)

p_dup_indel <- 1 - (1 - (p_match))^c_comb

#------------------------------------------------------------------------------#
# Get set of SNP mutations -----
denovo_SNPs <- denovo_SNPs %>%
  CategoriesFromID(., "T_Lxx", line_incl_tx = T)

dn_GT_vals <- denovo_SNPs %>% SiteGenotypeStats()

# Get sitewise genotype stats for each founder group
dn_Line_GT_vals <- data.frame(NULL)
for(l in levels(denovo_SNPs$Line)) {
  # l <- "N_C"
  line_SNPs <- denovo_SNPs %>% filter(Line == l)
  line_SNPs$Line <- droplevels(line_SNPs$Line)
  line_GT_vals <- line_SNPs %>% SiteGenotypeStats()
  line_GT_vals$Line <- l
  dn_Line_GT_vals <- rbind(dn_Line_GT_vals, line_GT_vals)
}

# Sites for which most founders are homozygous reference
anc_hom_POSi <- dn_GT_vals %>% filter(nRef_anc >= 3, nHet_anc == 0, nAlt_anc == 0) %>% pull(POSi) %>% unique()

evo_homState_Line_POSi <- dn_Line_GT_vals %>% 
  filter((nRef_anc == 1 & nRef_evo >= 3) | nRef_evo >= 6) %>% select(Line, POSi)

dn_Line_GT_vals <- dn_Line_GT_vals %>%
  group_by(Line) %>%
  mutate(homState_evo = POSi %in% evo_homState_Line_POSi$POSi[evo_homState_Line_POSi$Line == Line[1]])

# Find sites for which there is a single polymorphism among all end-point clones and get postions
evo_single_mut_POSi <- dn_GT_vals %>% 
  filter((nHet_evo == 1 & nAlt_evo == 0) | (nHet_evo == 0 & nAlt_evo == 1)) %>%
  pull(POSi) %>% unique()

final_muts_L_POSi <- dn_Line_GT_vals %>% 
  filter((POSi %in% anc_hom_POSi | POSi %in% evo_homState_Line_POSi$POSi), POSi %in% evo_single_mut_POSi) %>% 
  select(Line, POSi) %>%
  mutate(L_POSi = paste0(Line, "_",  POSi))

final_mut_set <- denovo_SNPs %>%
  mutate(L_POSi = paste0(Line, "_",  POSi)) %>% 
  group_by(Line) %>%
  mutate(valid = POSi %in% final_muts_L_POSi$POSi[final_muts_L_POSi$Line == Line[1]]) %>%
  filter(valid, Rep != "00", GT %in% c("0/1", "1/1")) %>% select(-valid) %>% arrange(ID, POSi)

final_mut_set$ID <- factor(final_mut_set$ID, levels = IDs)

final_mut_set <- final_mut_set %>% 
  group_by(ID) %>%
  mutate(diff = POSi - lag(POSi),
         lead_diff = lead(POSi) - POSi)
final_mut_set$diff[is.na(final_mut_set$diff)] <- g_length
final_mut_set$lead_diff[is.na(final_mut_set$lead_diff)] <- g_length

# All clustered SNPs are in Ty LTRs and other types of repeats
final_mut_set_merge <- final_mut_set %>% filter(diff > 100 & lead_diff > 100)
final_mut_set_merge$CHROM <- factor(final_mut_set_merge$CHROM, levels = str_pad(1:16, width = 2, pad = "0"))
n_complex <- nrow(final_mut_set) - nrow(final_mut_set_merge)

#------------------------------------------------------------------------------#
# Mutation rate
n_SNMs <- nrow(final_mut_set)

n_clones <- length(IDs)
SNM_rate <- n_SNMs / (n_clones*n_gens*g_length_eff*2)

SNM_rate

save(final_mut_set, file = paste0(dataIntDir, "SNMs_final_set.RData"))

#------------------------------------------------------------------------------#
# Construct table of SNM counts -----
SNMs_final_counts <- final_mut_set_merge %>%
  ungroup() %>%
  count(ID, .drop = F) %>% 
  CategoriesFromID(., "T_Lxx", line_incl_tx = T) %>% 
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

mean_SNMrate <- SNMs_final_counts %>% 
  ungroup() %>%
  summarise(n_clones = n(), 
            n_SNM = sum(n), 
            mean_rate = mean(n) / n_gens / g_length_eff)

tx_SNMrate <- SNMs_final_counts %>% 
  group_by(Tx_ID) %>% 
  summarise(n_clones = n(), total_SNM = sum(n), 
           SNM_rate = mean(n) / n_gens / (g_length_eff * 2))

tx_SNMrate_CI <- SNMs_final_counts %>% 
  group_by(Tx_ID) %>%
  group_modify(~ data.frame(boot.ci(boot(.x$n,
                                         statistic = mean.fun, R = 1000), 
                                    type = "perc")$percent[4:5] %>% t())) %>%
  mutate(SNM_CIlo = X1 / n_gens / (g_length_eff * 2), 
         SNM_CIup = X2 / n_gens / (g_length_eff * 2)) %>%
  select(SNM_CIlo, SNM_CIup)

tx_SNMrate <- cbind(tx_SNMrate %>% select(-contains("CI")), tx_SNMrate_CI[, c("SNM_CIlo", "SNM_CIup")])

# Output table as .png
png(paste0(outIntDir, "SNM_rate_table.png"), height = 50*nrow(tx_SNMrate), width = 100*ncol(tx_SNMrate))
grid.table(mean_SNMrate, theme = ttheme_minimal(), rows = NULL)
dev.off()


SNMs_final_counts_stats <- SNMs_final_counts %>% 
  group_by(Tx_ID) %>% 
  summarize(n_clones = n(),
            mean_n_SNM = mean(n), 
            se_n_SNM = se(n), 
            meanCI95lo = (mean(n) - se(n)*1.96), 
            meanCI95hi = (mean(n) + se(n)*1.96),
            per_bp_rate = mean(n)/n_gens/(g_length_eff*2), 
            per_bp_rate_CI95lo = (mean(n) - se(n)*1.96)/n_gens/(g_length_eff*2), 
            per_bp_rate_CI95hi = (mean(n) + se(n)*1.96)/n_gens/(g_length_eff*2))

SNMs_final_counts_table <- SNMs_final_counts %>% 
  mutate(n_SNMs = n) %>%
  group_by(Tx_ID) %>% 
  count(n_SNMs, name = "n_clones", .drop = F) %>% 
  arrange(Tx_ID)

SNMs_final_counts_table <- FillZeros(SNMs_final_counts_table, group_col = "Tx_ID", factor_col = "n_SNMs", fill_col = "n_clones")

SNMs_final_counts_table <- SNMs_final_counts_table %>%
  group_by(Tx_ID) %>%
  mutate(density = n_clones/sum(n_clones)) %>% ungroup()

SNMs_means <- SNMs_final_counts %>% group_by(Tx_ID) %>% summarize(m = mean(n), s = sd(n))

mut_WT_Cas9_perm <- perm_test(SNMs_final_counts, 
                              cat_var = "Tx_name", cat_names = c("WT", "Cas9"), 
                              response_var = "n", .alpha = 0.01)

mut_WT_Drive_perm <- perm_test(SNMs_final_counts, 
                              cat_var = "Tx_name", cat_names = c("WT", "Drive"), 
                              response_var = "n", .alpha = 0.01)

SNM_counts_label <- paste0("Total SNMs = ", n_SNMs, 
                           "\nPermutation test \n  WT - Cas9 p = ", round(mut_WT_Cas9_perm$p_value, 3),
                           "\n  WT - Drive p = ", round(mut_WT_Drive_perm$p_value, 3))


lab_df <- data.frame(Tx_name = factor("Drive", levels = c("WT", "Cas9", "Drive")), 
                     n_SNMs = 5, n_muts = 20)

#------------------------------------------------------------------------------#
# Construct table of SNM counts -----

# Plot center-out histogram of point mutation count !!!!!!!####################
SNMs_final_counts_table <- SNMs_final_counts_table %>%
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name"))

n_Tx <- SNMs_final_counts_table %>%
  group_by(Tx_name) %>% summarize(n_clones = sum(n_clones))
n_muts_lim <- max(SNMs_final_counts_table$n_clones) + 1
y_gap <- 0.05

SNMs_final_counts_table$x_left <- -SNMs_final_counts_table$n_clones/2
SNMs_final_counts_table$x_right <- SNMs_final_counts_table$n_clones/2
SNMs_final_counts_table$y_bot <- SNMs_final_counts_table$n_SNMs - 1/2 + y_gap
SNMs_final_counts_table$y_top <- SNMs_final_counts_table$n_SNMs + 1/2 - y_gap

SNMs_final_counts_table$text_pos <- ifelse(SNMs_final_counts_table$n_clones == 0 |
                                             SNMs_final_counts_table$n_clones > 2, 
                                           0, SNMs_final_counts_table$x_right + 2)

SNMs_final_counts_table$text_color <- ifelse(SNMs_final_counts_table$n_clones > 2, 
                                             "white",
                                           txPal[as.numeric(SNMs_final_counts_table$Tx_name)])

text_backing <- SNMs_final_counts_table %>% 
  filter(text_color != "white") %>% select(Tx_name, n_SNMs, text_pos)
text_backing$x_min <- text_backing$text_pos - 1.75
text_backing$x_max <- text_backing$text_pos + 1.75
text_backing$y_min <- text_backing$n_SNMs - 0.3
text_backing$y_max <- text_backing$n_SNMs + 0.3

text_backing_2 <- SNMs_final_counts_table %>% 
  filter(Tx_name == "Cas9", n_SNMs == 1) %>% select(Tx_name, n_SNMs, text_pos)
text_backing_2$x_min <- text_backing_2$text_pos - 2.5
text_backing_2$x_max <- text_backing_2$text_pos + 2.5
text_backing_2$y_min <- text_backing_2$n_SNMs - 0.45
text_backing_2$y_max <- text_backing_2$n_SNMs + 0.45


SNMs_means <- SNMs_final_counts %>% group_by(Tx_name) %>% summarize(m = mean(n), s = sd(n))

SNM_n_rect_plot <- SNMs_final_counts_table %>%
  arrange(Tx_name, n_SNMs) %>%
  ggplot() + 
  # geom_hline(data = SNMs_final_counts_stats, aes(yintercept = mean_n, color = Tx_name), size = 0.75) +
  geom_rect(data = text_backing, aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max), fill = "white") +
  geom_rect(aes(xmin = x_left, xmax = x_right, ymin = y_bot, ymax = y_top, fill = Tx_name)) +
  geom_rect(data = text_backing_2, aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max), fill = txPal[2]) +
  geom_crossbar(data = SNMs_means, aes(x = 0, y = m, ymin = m, ymax = m), linewidth = 0.5, width = n_muts_lim, color = "white") +
  geom_crossbar(data = SNMs_means, aes(x = 0, y = m, ymin = m, ymax = m), linewidth = 0.25, width = n_muts_lim) +
  geom_text(aes(x = text_pos, y = n_SNMs, 
                label = n_clones), color = SNMs_final_counts_table$text_color, size = 6) +
  scale_x_continuous(breaks = 0, label = NULL, limits = c(-n_muts_lim/2 - 2, n_muts_lim/2 + 2)) +
  scale_y_continuous(breaks = seq.int(0, max(SNMs_final_counts_table$n_SNMs, 1)), 
                     name = "Number of Point Mutations") +
  scale_fill_manual(values = txPal) + 
  scale_color_manual(values = txPal)  +
  labs(title = "Point mutations") +
  facet_grid(.~Tx_name, switch = "x") +
  theme(legend.position = "none",
        panel.grid.minor.y = element_blank(),
        plot.margin = unit(c(t = 1, r = 5, b = 1, l = 8), "mm"),
        plot.title.position = "plot",
        axis.title.x = element_blank(),
        axis.title.y =  element_blank(),
        strip.text = element_blank(),
        # strip.text.x = element_blank(),
        text = element_text(size = 18))

SNM_n_rect_plot

ggsave(file.path(outIntDir, "SNMcount_freq_2025_04.pdf"), 
       plot = SNM_n_rect_plot,
       device = "pdf",
       width = 8.5, height = 6, 
       units = "in")

#------------------------------------------------------------------------------#
# Prepare tables for indel analyses -----
## Indels present between haploid ancestors -----
P1xS288C <- ParseParentVCF(P1xS288C_SNPs_file) %>% 
  # filter(nchar(REF) == 1, nchar(ALT) == 1) %>%
  mutate(Parent = "P1")
P2xS288C <- ParseParentVCF(P2xS288C_SNPs_file) %>% 
  # filter(nchar(REF) == 1, nchar(ALT) == 1) %>%
  mutate(Parent = "P2")

P1xS288C_SNPs <- P1xS288C %>% 
  filter(nchar(REF) == 1, nchar(ALT) == 1)
P2xS288C_SNPs <- P2xS288C %>% 
  filter(nchar(REF) == 1, nchar(ALT) == 1)

intersect_POSi <- intersect(P1xS288C_SNPs$POSi, P2xS288C_SNPs$POSi)
P1xP2_SNPs <- rbind(P1xS288C_SNPs %>% filter(!POSi %in% intersect_POSi), 
                    P2xS288C_SNPs %>% filter(!POSi %in% intersect_POSi)) %>%
  arrange(POSi)

rm(P1xS288C_SNPs)
rm(P2xS288C_SNPs)

P1xS288C_indels <- P1xS288C %>% 
  filter(nchar(REF) > 1 | nchar(ALT) > 1)
P2xS288C_indels <- P2xS288C %>% 
  filter(nchar(REF) > 1 | nchar(ALT) > 1)

intersect_POSi <- intersect(P1xS288C_indels$POSi, P2xS288C_indels$POSi)
P1xP2_indels <- rbind(P1xS288C_indels %>% filter(!POSi %in% intersect_POSi), 
                      P2xS288C_indels %>% filter(!POSi %in% intersect_POSi)) %>%
  arrange(POSi)


rm(P1xS288C_indels)
rm(P2xS288C_indels)
rm(intersect_POSi)

#------------------------------------------------------------------------------#
## Prepare variant files from each parent -----
### BY indels -----
BY_indel_file <- paste0(data_int_dir, "all_BY.RData")
RM_indel_file <- paste0(data_int_dir, "all_RM.RData")

load(BY_indel_file)
indels_BY <- VCF_df %>% 
  filter(nchar(REF) > 1 | nchar(ALT) > 1) %>% 
  filter(Sum_DP >= 6, QUAL >= 100) 

indels_BY <- indels_BY %>% 
  CategoriesFromID(., "T_Lxx", line_incl_tx = T) %>%
  filter(!ID %in% c(bad_seq, contaminated),
         !Line %in% c(triploid_Lines))

alleles_BY_raw <- indels_BY %>% select(REF, ALT)
for(a in 1:length(alleles_BY_raw)) {
  # a <- 1
  a_BY <- alleles_BY_raw[, a]
  repeats_allele <- sapply(a_BY, function(x) find_indel_repeats(x), USE.NAMES = FALSE)
  repeats_BY <- repeats_allele
}

indels_BY_valid <- indels_BY[!repeats_BY, ]
rm(indels_BY)

# Liftover positions BY positions to S288C reference
indels_BY_valid <- indels_BY_valid %>% 
  ConstructLiftover(.,  chain_df = P1toRef_chain_df)

indels_BY_valid$repeats <- indels_BY_valid %>% MarkRepeats()

indels_BY_valid$BB_reject <- indels_BY_valid %>% 
  select(GT, Alt_DP, Sum_DP) %>% 
  BB_rejectHets(., error_beta = 0.002094, FE_rate = 0.05)

indels_BY_POSi <- indels_BY_valid %>% 
  ungroup() %>%
  filter(GT == "0/1", GQ >= 50, !BB_reject) %>% 
  count(POSi) %>% filter(n == 1) %>% pull(POSi)

indels_BY_valid <- indels_BY_valid %>% 
  ungroup() %>%
  filter(GT == "0/1", GQ >= 50, !BB_reject, Sum_DP >= 6, 
         POSi %in% indels_BY_POSi, !grepl("00", ID), !repeats) %>%
  MarkTelomeres(., chrom_bounds_Ref, telo_length = telo_length) %>% 
  filter(!telo) %>% select(-telo)

sitewise_GTs_indels_BY <- indels_BY_valid %>% 
  filter(GQ >= 50, !BB_reject, Sum_DP >= 6, !repeats) %>%
  MarkTelomeres(., chrom_bounds_Ref, telo_length = telo_length) %>% 
  filter(!telo) %>% select(-telo) %>% 
  CategoriesFromID(., "T_Lxx", line_incl_tx = T) %>%
  SiteGenotypeStats()

indels_BY_valid$ID <- factor(indels_BY_valid$ID, levels = IDs)

indels_BY_valid <- indels_BY_valid %>%
  arrange(ID, POSi) %>%
  group_by(ID, CHROM) %>%
  mutate(diff = POS - lag(POS),
         lead_diff = lead(POS) - POS) %>%
  mutate(diff = ifelse(is.na(diff), chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM[1]], diff),
         lead_diff = ifelse(is.na(lead_diff), chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM[1]], lead_diff))

# All clustered SNPs are in Ty LTRs and other types of repeats
indels_BY_valid_merge <- indels_BY_valid %>% filter(diff > 100 & lead_diff > 100)
indels_BY_valid_merge$CHROM <- factor(indels_BY_valid_merge$CHROM, levels = str_pad(1:16, width = 2, pad = "0"))
n_complex_indel_BY <- nrow(indels_BY_valid) - nrow(indels_BY_valid_merge)

#------------------------------------------------------------------------------#
### RM indels -----
load(RM_indel_file)
indels_RM <- VCF_df %>% 
  filter(nchar(REF) > 1 | nchar(ALT) > 1) %>% 
  filter(Sum_DP >= 6, QUAL >= 100)

rm(VCF_df)

indels_RM <- indels_RM %>% 
  CategoriesFromID(., "T_Lxx", line_incl_tx = T) %>%
  filter(!ID %in% c(bad_seq, contaminated),
         !Line %in% c(triploid_Lines))

alleles_RM_raw <- indels_RM %>% select(REF, ALT)
for(a in 1:length(alleles_RM_raw)) {
  # a <- 1
  a_RM <- alleles_RM_raw[, a]
  repeats_allele <- sapply(a_RM, function(x) find_indel_repeats(x), USE.NAMES = FALSE)
  repeats_RM <- repeats_allele
}

indels_RM_valid <- indels_RM[!repeats_RM, ]
rm(indels_RM)

# Liftover positions RM positions to RM callset
indels_RM <- indels_RM_nonCNV %>% 
  ConstructLiftover(.,  chain_df = P2toRef_chain_df)

indels_RM_valid$repeats <- indels_RM_valid %>% MarkRepeats()

indels_RM_valid$BB_reject <- indels_RM_valid %>% 
  select(GT, Alt_DP, Sum_DP) %>% 
  BB_rejectHets(., error_beta = 0.002094, FE_rate = 0.05)

indels_RM_POSi <- indels_RM_valid %>% 
  ungroup() %>%
  filter(GT == "0/1", GQ >= 50, !BB_reject) %>% 
  count(POSi) %>% filter(n == 1) %>% pull(POSi)

indels_RM_valid <- indels_RM_valid %>% 
  ungroup() %>%
  filter(GT == "0/1", GQ >= 50, !BB_reject, Sum_DP >= 6, 
         POSi %in% indels_RM_POSi, !grepl("00", ID), !repeats) %>%
  MarkTelomeres(., chrom_bounds_P2, telo_length = 7500) %>% 
  filter(!telo) %>% select(-telo) %>% 
  CategoriesFromID(., "T_Lxx", line_incl_tx = T) %>%
  arrange(ID, POSi)

sitewise_GTs_indels_RM <- indels_RM_lo %>% 
  filter(GQ >= 50, !BB_reject, Sum_DP >= 6, POSi %in% indels_RM_POSi, !repeats) %>%
  MarkTelomeres(., chrom_bounds_P2, telo_length = 7500) %>% 
  filter(!telo) %>% select(-telo) %>% 
  CategoriesFromID(., "T_Lxx", line_incl_tx = T) %>%
  SiteGenotypeStats()

indels_RM_valid$ID <- factor(indels_RM_valid$ID, levels = evo_IDs)

indels_RM_valid <- indels_RM_valid %>%
  arrange(ID, POSi) %>%
  group_by(ID, CHROM) %>%
  mutate(diff = POS - lag(POS),
         lead_diff = lead(POS) - POS) %>%
  mutate(diff = ifelse(is.na(diff), chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM[1]], diff),
         lead_diff = ifelse(is.na(lead_diff), chrom_bounds_Ref$length[chrom_bounds_Ref$CHROM == CHROM[1]], lead_diff))

# All clustered SNPs are in Ty LTRs and other types of repeats
indels_RM_valid_merge <- indels_RM_valid %>% filter(diff > 100 & lead_diff > 100)
indels_RM_valid_merge$CHROM <- factor(indels_RM_valid_merge$CHROM, levels = str_pad(1:16, width = 2, pad = "0"))
n_complex_indel_RM <- nrow(indels_RM_valid) - nrow(indels_RM_valid_merge)


indels_BY_valid_merge <- indels_BY_valid_merge %>% mutate(ID_CHROM = paste0(ID, "_", CHROM))

indels_RM_valid_merge <- indels_RM_valid_merge %>% mutate(ID_CHROM = paste0(ID, "_", CHROM))

#------------------------------------------------------------------------------#
## Merge BY and RM indel set -----
indels_merge <- merge(indels_BY_valid_merge %>% select(ID_CHROM, Tx, ID, CHROM, POS, POSi, REF, ALT, GQ), 
                      indels_RM_valid_merge %>% select(ID_CHROM, Tx, ID, CHROM, POS, POSi, REF, ALT, GQ), 
                      by = c("ID_CHROM", "Tx", "ID", "CHROM"), suffixes = c("_BY", "_RM"), all = T)



final_indel_set_merge <- indels_merge %>%
  filter(!is.na(POS_BY), !is.na(POS_RM)) %>%
  mutate(diff = POS_BY - POS_RM) %>%
  filter(abs(diff) < 500) %>%
  select(Tx, ID, CHROM, POS = POS_BY, POSi = POSi_BY, REF = REF_BY, ALT = ALT_BY, GQ = GQ_BY)

final_indel_set_POSi <- final_indel_set_merge %>% 
  mutate(ID_POSi = paste0(ID, POSi)) %>%
  select(ID, POSi, ID_POSi)

sitewise_GTs_indels_BY %>% 
  filter(POSi %in% final_indel_set_POSi$POSi) %>%
  count(nAlt_anc)

indel_final_counts <- final_indel_set_merge %>% 
  count(ID, .drop = F) %>% filter(!is.na(ID)) %>% 
  CategoriesFromID(., "T_Lxx", T) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"))

# evo_zeros <- data.frame(ID = union_evo_IDs[!union_evo_IDs %in% indel_final_counts$ID], n = 0)
# indel_final_counts <- rbind(evo_zeros, indel_final_counts) %>% arrange(ID)

indel_final_counts %>% 
  ggplot() + geom_histogram(aes(x = n), binwidth = 1) + facet_grid(Tx~.)
indel_final_counts %>% group_by(Tx_ID) %>% summarize(m = mean(n), s = sd(n))

indel_final_counts_table <- indel_final_counts %>% 
  group_by(Tx_ID) %>% 
  count(n, name = "n_muts") %>% 
  arrange(Tx_ID)

indel_final_counts_table <- FillZeros(indel_final_counts_table, 
                                      group_col = "Tx_ID", 
                                      factor_col = "n", 
                                      fill_col = "n_muts")

indel_final_counts_table <- indel_final_counts_table %>% 
  group_by(Tx_ID) %>%
  mutate(density = n_muts/sum(n_muts)) %>% ungroup()

tx_indelRate <- indel_final_counts %>% 
  group_by(Tx_ID) %>% 
  summarize(n_clones = n(), 
            total_indels = sum(n),
            indel_rate = sum(n)/ n() / n_gens / (g_length_eff * 2))

tx_indelRate_CI <- indel_final_counts %>% 
  group_by(Tx_ID) %>%
  group_modify(~ data.frame(boot.ci(boot(.x$n,
                                         statistic = mean.fun, R = 1000), 
                                    type = "perc")$percent[4:5] %>% t())) %>%
  mutate(CI_95lo = X1 / n_gens / (g_length_eff * 2), 
         CI_95up = X2 / n_gens / (g_length_eff * 2)) %>%
  select(CI_95lo, CI_95up)

tx_indelRate$indel_CIlo <- tx_indelRate_CI$CI_95lo
tx_indelRate$indel_CIup <- tx_indelRate_CI$CI_95up


indel_WT_Cas9_perm <- perm_test(indel_final_counts, 
                                cat_var = "Tx_ID", cat_names = c("W", "C"), 
                                response_var = "n", .alpha = 0.05)

indel_WT_Drive_perm <- perm_test(indel_final_counts, 
                                 cat_var = "Tx_ID", cat_names = c("W", "D"), 
                                 response_var = "n", .alpha = 0.05)


#------------------------------------------------------------------------------#
# Merge SNMs and indels -----
final_muts_all <- rbind(final_indel_set_merge %>% 
                          mutate(GT = "0/1", mut_type = "indel") %>%
                          select(Tx, ID, CHROM, POS, POSi, REF, ALT, GT, complex, mut_type),
                        final_mut_set_merge %>% 
                          mutate(mut_type = "SNM") %>% 
                          select(Tx, ID, CHROM, POS, POSi, 
                                 REF = REF_P1call, ALT = ALT_P2call, GT, complex, mut_type) %>% 
                          data.frame()) %>%
  arrange(Tx, ID, POSi)

final_muts_file <- paste0(data_int_dir, "final_muts_all.RData")
save(final_muts_all, file = final_muts_file)
final_muts_all %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Chr = chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)]) %>%
  select(Strain = Tx_ID, ID, Chr, POS, REF, ALT, GT, mut_type, complex) %>%
  write_tsv(., file = gsub(".RData", ".tsv", final_muts_file))

muts_final_counts <- final_muts_all %>% 
  count(ID, .drop = F) %>% 
  filter(!is.na(ID)) %>% 
  CategoriesFromID(., "T_Lxx", T) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"))

muts_final_counts_table <- muts_final_counts %>% 
  group_by(Tx_ID) %>% 
  count(n, name = "n_muts") %>% 
  arrange(Tx_ID)

muts_final_counts_table <- FillZeros(muts_final_counts_table, 
                                     group_col = "Tx_ID", 
                                     factor_col = "n", 
                                     fill_col = "n_muts")

muts_final_counts_table <- muts_final_counts_table %>% 
  group_by(Tx_ID) %>%
  mutate(density = n_muts/sum(n_muts)) %>% ungroup()

tx_mutRate <- muts_final_counts_table %>% 
  group_by(Tx_ID) %>% 
  summarize(n_clones = n(), 
            total_indels = sum(n),
            indel_rate = sum(n)/ n() / n_gens / (g_length_eff * 2))

tx_mutRate_CI <- muts_final_counts_table %>% 
  group_by(Tx_ID) %>%
  group_modify(~ data.frame(boot.ci(boot(.x$n,
                                         statistic = mean.fun, R = 1000), 
                                    type = "perc")$percent[4:5] %>% t())) %>%
  mutate(CI_95lo = X1 / n_gens / (g_length_eff * 2), 
         CI_95up = X2 / n_gens / (g_length_eff * 2)) %>%
  select(CI_95lo, CI_95up)

tx_mutRate$indel_CIlo <- tx_mutRate_CI$CI_95lo
tx_mutRate$indel_CIup <- tx_mutRate_CI$CI_95up


muts_WT_Cas9_perm <- perm_test(muts_final_counts, 
                               cat_var = "Tx_ID", cat_names = c("W", "C"), 
                               response_var = "n", .alpha = 0.05)

muts_WT_Drive_perm <- perm_test(muts_final_counts, 
                                cat_var = "Tx_ID", cat_names = c("W", "D"), 
                                response_var = "n", .alpha = 0.05)

## Plot center-out histogram of mutation counts -----
n_Tx <- muts_final_counts_table %>% 
  group_by(Tx_ID) %>% summarize(n_clones = sum(n_muts))
n_muts_lim <- max(muts_final_counts_table$n_muts)
y_gap <- 0.05

muts_count_means <- muts_final_counts %>% 
  group_by(Tx_ID) %>% 
  summarize(m = mean(n), s = sd(n)) %>%
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name"))

muts_final_counts_table$x_left <- muts_final_counts_table$n_muts/2
muts_final_counts_table$x_right <- muts_final_counts_table$n_muts/2
muts_final_counts_table$y_bot <- muts_final_counts_table$n - 1/2 + y_gap
muts_final_counts_table$y_top <- muts_final_counts_table$n + 1/2 - y_gap

muts_final_counts_table$text_pos <- ifelse(muts_final_counts_table$n_muts == 0 |
                                             muts_final_counts_table$n_muts > 2, 
                                           0, muts_final_counts_table$x_right + 2)

muts_final_counts_table$text_color <- ifelse(muts_final_counts_table$n_muts > 2, 
                                             "white",
                                             txPal[as.numeric(muts_final_counts_table$Tx_ID)])

text_backing <- muts_final_counts_table %>% 
  filter(text_color != "white") %>% 
  select(Tx_ID, n, text_pos)
text_backing$x_min <- text_backing$text_pos - 1.75
text_backing$x_max <- text_backing$text_pos + 1.75
text_backing$y_min <- text_backing$n - 0.3
text_backing$y_max <- text_backing$n + 0.3

muts_final_counts_table <- muts_final_counts_table %>% arrange(Tx_ID, n)

#------------------------------------------------------------------------------#
# Figure 4B Mutation rates -----
muts_n_rect_plot <- muts_final_counts_table %>%
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name")) %>%
  ggplot() + 
  # geom_hline(data = SNMs_final_counts_stats, aes(yintercept = mean_n, color = Tx_name), size = 0.75) +
  geom_rect(data = text_backing, aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max), fill = "white") +
  geom_rect(aes(xmin = x_left, xmax = x_right, ymin = y_bot, ymax = y_top, fill = Tx_ID)) +
  geom_crossbar(data = muts_count_means, aes(x = 0, y = m, ymin = m, ymax = m), linewidth = 0.5, width = n_muts_lim, color = "white") +
  geom_crossbar(data = muts_count_means, aes(x = 0, y = m, ymin = m, ymax = m), linewidth = 0.25, width = n_muts_lim) +
  geom_text(aes(x = text_pos, y = n, 
                label = n_muts), color = muts_final_counts_table$text_color, size = 5) +
  scale_x_continuous(breaks = 0,
                     labels = NULL,
                     limits = c(-n_muts_lim/2 - 2, n_muts_lim/2 + 2)) +
  scale_y_continuous(breaks = seq(0, max(muts_final_counts_table$n), 5)) +
  scale_fill_manual(values = txPal) + 
  scale_color_manual(values = txPal) +
  labs(title = "De novo mutations") +
  theme(text = element_text(size = 18),
        strip.text = element_text(size = 16),
        plot.title = element_text(size = 18),
        plot.title.position = "plot",
        legend.position = "none",
        panel.grid.minor.y = element_blank(),
        plot.margin = unit(c(t = 0.3, r = 0.3, b = 0.3, l = 0.3), "lines"),
        axis.title.x = element_blank(),
        axis.title.y = element_blank()) +
  facet_grid(.~Tx_ID, switch = "x")

muts_n_rect_plot

ggsave(file.path(figures_dir, "muts_count_plot.pdf"),
       plot = muts_n_rect_plot,
       device = "pdf",
       width = 7.5, height = 5,
       units = "in")

#------------------------------------------------------------------------------#
# Are SNM distributions from Poisson -----

# Poisson test for pooled data
nSNMs_freq <- SNMs_final_counts %>% count(n_SNMs = n)
mean_nSNMs <- mean(SNMs_final_counts$n)
# mean_nSNMs <- SNMs_final_counts %>% ungroup() %>% count(n, name = "nn") %>% mutate(f = nn/sum(nn)) %>% slice(1) %>% mutate(L = -log(f)) %>% pull(L)
pois_dist <- dpois(nSNMs_freq$n_SNMs, mean_nSNMs, log = F)
resid <- 1-sum(pois_dist)
resid_prop <- (pois_dist+resid/length(pois_dist))*resid
pois_dist_crct <- pois_dist + resid_prop

chi_pois_test <- chisq.test(nSNMs_freq$n, p=pois_dist_crct)
chi_posi_label <- paste0("Chi Sq. p = ", ifelse(chi_pois_test$p.value < 1E-15, "2.2e-16", 
                                                formatC(chi_pois_test$p.value, 2, format = "E")))


ggplot() + 
  geom_col(aes(x=nSNMs_freq$n_SNMs, y=nSNMs_freq$n/sum(nSNMs_freq$n))) +
  geom_line(aes(x=nSNMs_freq$n_SNMs, y=pois_dist_crct), color="red") +
  geom_label(aes(x = 4, y = 0.3, label = chi_posi_label), label.size = 0) +
  xlab("Number of SNMs") + ylab("Fraction of clones")

# Poisson test for Tx data
# Generate Poisson dist for plotting 
pois_dist_tx_crct <- list()
for (t in 1:3) {
  # t = 1
  tx <- c("D", "C", "W")[t]
  idx <- SNMs_final_counts_table$Tx_ID == tx
  idx2 <- SNMs_final_counts$Tx_ID == tx
  pois_dist_tx <- dpois(0:(max(SNMs_final_counts_table$n_SNMs)), mean(SNMs_final_counts$n[idx2]), log = F)
  resid <- 1-sum(pois_dist_tx)
  resid_prop <- (pois_dist_tx+resid/length(pois_dist_tx))*resid
  pois_dist_tx_crct[[t]] <- pois_dist_tx + resid_prop
}

data_len <- max(SNMs_final_counts_table$n_SNMs)

pois_df <- data.frame(Tx_ID = c(rep("D", data_len + 1), 
                                  rep("C", data_len + 1), 
                                  rep("W",data_len + 1)), 
                      value = rep(0:(data_len), 3), 
                      prop = unlist(pois_dist_tx_crct))

pois_df$Tx_ID <- factor(pois_df$Tx_ID, levels = c("D", "C", "W"))

# Estimate p-values for null hyp of equal variances by Tx ------
nTrials <- 10000
var_list <- list()
var_sample <- list()
p_vals <- data.frame(NULL)
for (t in 1:3) {
  tx <- c("D", "C", "W")[t]
  idx2 <- SNMs_final_counts$Tx_ID == tx
  var_sample[t] <- var(SNMs_final_counts$n[idx2])
  var_pois <- c()
  for (r in 1:nTrials) {
    pois_sample <- rpois(length(SNMs_final_counts$n[idx2]), 
                         mean(SNMs_final_counts$n[idx2]))
    var_pois[r] <- var(pois_sample)
  }
  var_list[[t]] <- var_pois
  p_vals <- rbind(p_vals, c(Tx_ID = tx, p_var = signif(sum(var_list[[t]] > var_sample[[t]])/nTrials, 3)))
  # p_vals <- c(p_vals, sum(var_list[[t]] > var_sample[[t]])/nTrials)
  # names(p_vals[[t]]) <- tx
}

colnames(p_vals) <- c("Tx_ID", "p_var")
p_vals$Tx_ID <- Recode_Tx_ID(p_vals$Tx_ID, "Tx_ID")
p_vals$varLabels <- c(paste0(ifelse(p_vals$p_var != 0,  "Var. p = ",  "Var. p < "), 
                             ifelse(p_vals$p_var != 0, p_vals$p_var, 1/nTrials)))

Chi_pois_tx <- list()
for (t in 1:3) {
  # t=2
  tx <- levels(SNMs_final_counts_table$Tx_ID)[t]
  idx <- SNMs_final_counts_table$Tx_ID == tx
  idx2 <- SNMs_final_counts$Tx_ID == tx
  # pois_dist <- dpois(SNMs_final_counts_table$n_muts[idx], mean(SNMs_final_counts$n[idx2]), log = F)
  pois_dist <- pois_df %>% filter(Tx_ID == tx, value < 16) %>% pull(prop)
  resid <- 1 - sum(pois_dist)
  resid_prop <- (pois_dist + resid/length(pois_dist)) * resid
  pois_dist_crct <- pois_dist + resid_prop
  Chi_pois_tx[[t]] <- chisq.test(x = SNMs_final_counts_table$n_muts[idx], p = pois_dist_crct)
}

p_vals$chi_p <- c(round(Chi_pois_tx[[1]]$p.value, 3), 
                  Chi_pois_tx[[2]]$p.value, 
                  round(Chi_pois_tx[[3]]$p.value, 3))

p_vals$chiLabels <- c(paste0(ifelse(p_vals$chi_p > 1/nTrials,  "Chi Sq. p = ",  "Chi Sq. p < "), 
                             ifelse(p_vals$chi_p > 1/nTrials, p_vals$chi_p, 1/nTrials)))

pois_df$Tx_ID <- Recode_Tx_ID(pois_df$Tx_ID, "Tx_ID")
n_clones_LOH_xTx$Tx_ID <- Recode_Tx_ID(n_clones_LOH_xTx$Tx_ID, "Tx_ID")

n_SNMs_xTx <- SNMs_final_counts %>% group_by(Tx_ID) %>% summarize(n = sum(n))

nSNMs_isPois <- SNMs_final_counts_table %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name")) %>%
  ggplot() + 
  geom_col(aes(x = n_SNMs, y = density), fill = "grey40") +
  geom_line(data = pois_df, aes(x = value, y = prop), color = "brown3", size = 0.25) +
  geom_point(data = pois_df, aes(x = value, y = prop), color = "brown3", size = 4) +
  # geom_label(data = p_vals, x = data_len * 0.8, y = 0.1, label.size = 0,
  #            size = 7, label.padding = unit(0.5, "lines"), hjust = 0,
  #            aes(label = paste0(chiLabels, "\n", varLabels))) +
  # geom_label(data = n_clones_LOH_xTx, 
  #            aes(x = data_len, y = 0.16, label = Tx_ID),
  #            label.size = 0, size = 10) +
  geom_label(aes(x = 4.75, y = 0.85, label = Tx_name),
             label.size = 0, size = 10, fill = "white", hjust = 0) +
  geom_label(data = n_SNMs_xTx,
             aes(x = 4.75, y = 0.65, label = paste0("N = ", n)),
             label.size = 0, size = 8, fill = "white", hjust = 0) +
  ylim(0, 1) +
  theme(text = element_text(size = 22),
        strip.text.y = element_blank()) +
  #annotate(geom = "text", x = 25, y = 0.10, label=p_vals$p) +
  xlab("Number of point mutations") + ylab("Proportion of Clones") +
  facet_grid(Tx_ID~.)

nSNMs_isPois

ggsave(file.path(outIntDir, "SNMcount_isPois.png"), 
       plot = nSNMs_isPois,
       device = "png",
       width = 11, height = 8.5, 
       units = "in",
       dpi = 600)

