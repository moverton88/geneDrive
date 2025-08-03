#------------------------------------------------------------------------------#
# Compare the genomic distribution of LOH events across treatments

#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

#------------------------------------------------------------------------------#
# Load in counts table -----
load(LOHbounds_file)
load(BPrates_byClone_Rev_file)
load(LOHrates_byClone_Rev_file)


#------------------------------------------------------------------------------#
chrom_bounds_Ref$centrom <- centrom_df$POS
chrom_arm_lengths <- chrom_bounds_Ref %>%
  mutate(L = centrom,
         R = length - centrom) %>%
  select(CHROM, L, R) %>%
  pivot_longer(cols = -CHROM, names_to = "arm", values_to = "length") %>%
  mutate(CHROM_arm = factor(paste0(CHROM, "_", arm)),
         f_length = length / g_length)

n_clones_Tx <- BPrates_byClone_Rev %>% count(Tx)
n_clones_Tx <- n_clones_Tx %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

#------------------------------------------------------------------------------#
# Prepare LOH position data ------
# Calculated as n_LOH_events/n_clones/gens

BPrate_CHROMarm_IvT_perClone <- all_LOHbounds_merge %>% 
  GetLOHcoordinates() %>% 
  mutate(CHROM_arm = factor(paste0(CHROM, "_", ifelse(dist_cent_mid < 0, "L", "R"))),
         isTerm = factor(ifelse(isTerm, "T", "I"))) %>%
  ungroup() %>%
  count(ID, isTerm, CHROM_arm, .drop = F) %>%
  CategoriesFromID(., "T_Lxx", T) %>%
  rowwise() %>%
  mutate(n_clones = n_clones_Tx$n[n_clones_Tx$Tx == Tx],
         n_gens_ID = n_gens,
         arm_length = chrom_arm_lengths$length[chrom_arm_lengths$CHROM_arm == CHROM_arm],
         arm_length_f = arm_length/g_length) %>%
  group_by(ID, isTerm) %>%
  mutate(CHROM_arm_count = n,
         CHROM_arm_rate = n  / n_gens_ID) %>%
  CategoriesFromID(., "T_Lxx", T) %>%
  group_by(Tx, ID, isTerm) %>%
  ungroup() %>%
  select(isTerm, Tx, ID, CHROM_arm, n_gens_ID, 
         n_clones, arm_length_f, CHROM_arm_count, CHROM_arm_rate)

BPrate_CHROMarm_IvT_perClone_pseudocount <- BPrate_CHROMarm_IvT_perClone %>%
  filter(isTerm == "T") %>%
  group_by(Tx, n_gens_ID, CHROM_arm, arm_length_f, isTerm) %>%
  summarize(ID = paste0(ID[1], "_pc"),
            CHROM_arm_count = 1,
            CHROM_arm_rate = 1 / n_gens_ID[1]) %>%
  rowwise() %>%
  mutate(n_clones = n_clones_Tx$n[n_clones_Tx$Tx == Tx],
         CHROM_arm_lenNorm_rate = CHROM_arm_rate / arm_length_f * g_length) %>% 
  ungroup() %>%
  select(isTerm, Tx, ID, CHROM_arm, n_gens_ID, 
         n_clones, arm_length_f, CHROM_arm_count, CHROM_arm_rate)

BPrate_CHROMarm_IvT_perClone <- BPrate_CHROMarm_IvT_perClone %>%
  rbind(., BPrate_CHROMarm_IvT_perClone_pseudocount) %>%
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"),
         CHROM_arm = factor(CHROM_arm)) %>% 
  arrange(isTerm, Tx, ID, CHROM_arm)


#------------------------------------------------------------------------------#
# Chromosome arm rates by Tx -----
## Interstitial events -----
iLOHcounts_ID_CHROMarm <- BPrate_CHROMarm_IvT_perClone %>% 
  filter(isTerm == "I")

iLOHcounts_ID_CHROMarm <- iLOHcounts_ID_CHROMarm %>%
  CategoriesFromID(., "T_Lxx", T) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"))

iLOHcounts_Tx_CHROMarm_mean <- iLOHcounts_ID_CHROMarm %>% 
  group_by(Tx_name, CHROM_arm) %>% 
  summarize(n = n(),
            total_LOH = sum(CHROM_arm_count), 
            mean_LOH = mean(CHROM_arm_count), 
            se_LOH = se(CHROM_arm_count), 
            mean_rate = sum(CHROM_arm_count)/n(), 
            se_rate = se(CHROM_arm_count)/n(), 
            CI_rate = 1.96*se(CHROM_arm_count)/n())

iLOH_CHROMarm_CI_list <- iLOHcounts_ID_CHROMarm %>% 
  group_by(Tx_name, CHROM_arm) %>%
  group_modify(~ data.frame(boot.ci(boot(.x$CHROM_arm_count,
                                         statistic = sum.fun, R = 1000), 
                                    type = "perc")$percent[4:5] %>% t())) %>%
  rename(CI_95lo = X1, CI_95up = X2) %>% 
  select(CI_95lo, CI_95up)

iLOHcounts_Tx_CHROMarm_mean <- merge(iLOHcounts_Tx_CHROMarm_mean, 
                                     iLOH_CHROMarm_CI_list,
                                     by = c("Tx_name", "CHROM_arm"))

iLOHcounts_Tx_CHROMarm_mean$arm_length <- rep(chrom_arm_lengths$length, 3)

iLOHcounts_Tx_CHROMarm_mean <- iLOHcounts_Tx_CHROMarm_mean %>% 
  group_by(Tx_name, CHROM_arm) %>%
  mutate(bp_rate = total_LOH/arm_length,
         bp_CI_lo = CI_95lo/arm_length,
         bp_CI_up = CI_95up/arm_length)

iLOHcounts_Tx_CHROMarm_mean$per_gen_rate <- OperateByFactorMatch(
  n_clones_Tx[, c("Tx_name", "n")],
  iLOHcounts_Tx_CHROMarm_mean[, c("Tx_name", "total_LOH")],
  .fun = function(x, y) y/x/n_gens)

iLOHcounts_Tx_CHROMarm_mean$per_gen_CI_lo <- OperateByFactorMatch(
  n_clones_Tx[, c("Tx_name", "n")],
  iLOHcounts_Tx_CHROMarm_mean[, c("Tx_name", "CI_95lo")],
  .fun = function(x, y) y/x/n_gens)

iLOHcounts_Tx_CHROMarm_mean$per_gen_CI_up <- OperateByFactorMatch(
  n_clones_Tx[, c("Tx_name", "n")],
  iLOHcounts_Tx_CHROMarm_mean[, c("Tx_name", "CI_95up")],
  .fun = function(x, y) y/x/n_gens)

iLOHcounts_Tx_CHROMarm_mean <- iLOHcounts_Tx_CHROMarm_mean %>% 
  mutate(bp_rate = per_gen_rate/arm_length,
         bp_CI_lo = per_gen_CI_lo/arm_length,
         bp_CI_up = per_gen_CI_up/arm_length)


# Permutation test for each chromosome and combo of strains
# Measures the difference in means, so normalized to n clones
Tx_combo <- data.frame(Tx_1 = c("WT", "WT"), Tx_2 = c("Cas9", "Drive"))
iLOHrate_CHROMarm_perm <- data.frame(NULL)
for(tx in 1:nrow(Tx_combo)){
  # tx = 1
  all_ChrArm_perm <- data.frame(Combo = with(Tx_combo[tx, ], paste(Tx_1, Tx_2, sep = "-")), 
                                CHROM_arm = chrom_arm_lengths$CHROM_arm, 
                                obsvStat = 0, critVal = 0, pVal = 0, rejectNull = 0)
  
  for(c in seq_along(chrom_arm_lengths$CHROM_arm)) {
    # c = 1
    chr = chrom_arm_lengths$CHROM_arm[c]
    CHROMarm_LOHcounts_ID <- iLOHcounts_ID_CHROMarm %>% filter(CHROM_arm == chr)
    CHROMarm_perm <- perm_test(CHROMarm_LOHcounts_ID, 
                               cat_var = "Tx_name", 
                               cat_names = with(Tx_combo[tx, ], c(Tx_1, Tx_2)), 
                               response_var = "CHROM_arm_count", 
                               .alpha = 0.05,
                               n_perms = 10000, alt_hyp = "two-tailed",
                               rtrn = "all", include_matrix = F)
    all_ChrArm_perm[c, 3:6] <- unlist(CHROMarm_perm[1:4])
  }
  iLOHrate_CHROMarm_perm <- rbind(iLOHrate_CHROMarm_perm, all_ChrArm_perm)
}

iLOHrate_CHROMarm_perm <- iLOHrate_CHROMarm_perm %>%
  group_by(Combo) %>% BHcorrection() %>% 
  mutate(p_adjust = p.adjust(pVal, method = "BH"))

iLOHrate_CHROMarm_perm %>%
  arrange(pVal) %>% head()

iLOH_WvsC_CHROMarm_chisq <- chisq.test(matrix(c(iLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "WT") %>% pull(total_LOH),
                    iLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "Cas9") %>% pull(total_LOH)), ncol = 2))

iLOH_WvsD_CHROMarm_chisq <- chisq.test(matrix(c(iLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "WT") %>% pull(total_LOH),
                    iLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "Drive") %>% pull(total_LOH)), ncol = 2))

iLOH_CHROMarm_chisq_P <- c(signif(iLOH_WvsC_CHROMarm_chisq$p.value, 3),
                      signif(iLOH_WvsD_CHROMarm_chisq$p.value, 3))

iLOH_CHROMarm_perm_P <- signif(iLOHrate_CHROMarm_perm %>% group_by(Combo) %>% 
                       summarize(mn = min(p_adjust)) %>% pull(mn), 3)


iLOHcounts_Tx_CHROMarm_mean$n_CHROM_arm <- as.numeric(iLOHcounts_Tx_CHROMarm_mean$CHROM_arm)
iLOHcounts_Tx_CHROMarm_mean$Tx_n <- as.numeric(iLOHcounts_Tx_CHROMarm_mean$Tx_name)

point_diff <- 0.2

P_label_y <- 3.35e-9

arm_labels <- data.frame(.x = rep(seq(1, 32, 1), 2), arm = rep(c("L", "R"), 16)) %>% 
  mutate(chr_arm = paste0(rep(rep(1:16, each = 2), 2), arm),
         .color = c(rep("transparent", 32), rep(c("grey70", "grey85", "grey70", "grey85"), 8)),
         isTerm = c(rep("Interstitial", 32), rep("Terminal", 32)))

iLOHcounts_inter_data_lines <- iLOHcounts_Tx_CHROMarm_mean %>% 
  group_by(Tx_name) %>%
  mutate(.x = n_CHROM_arm + 0.2,
         .xend =  n_CHROM_arm + 0.8,
         .y = bp_rate,
         .yend = lead(bp_rate)) %>%
  slice(1:(n() - 1)) %>%
  select(Tx_name, .x, .xend, .y, .yend)

#------------------------------------------------------------------------------#
# Figure 3A iLOH rates by Chr arm -----
iLOHrate_CHROMarm_line <- iLOHcounts_Tx_CHROMarm_mean %>% 
  ungroup() %>%
  # filter(Tx_name != "Cas9") %>%
  ggplot() + 
  annotate(geom = "rect", xmin = seq(1.5, 32.5, 2), xmax = seq(2.5, 33.5, 2),
           ymin = -Inf, ymax = Inf, fill = "grey70", color = "transparent", alpha = 0.05) +
  geom_vline(data = data.frame(.x = seq(0.5, 30.5, 2)), aes(xintercept = .x),
             color = "grey50", linewidth = 0.01) +
  geom_text(data = arm_labels,
            aes(x = .x, y = -0.5e-10, label = arm), 
            color = arm_labels$.color, inherit.aes = F, size = 2.5) +
  annotate(geom = "label", x = 18, y = P_label_y * 1, 
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("C strain ", chi^2, " P = ", 0.0467))) +
  annotate(geom = "label", x = 18, y = P_label_y * 0.92,  
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("C strain Perm. P > ", 0.345))) +
  annotate(geom = "label", x = 18, y = P_label_y * 0.84,  
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("D strain ", chi^2, " P = ", 0.0357))) +
  annotate(geom = "label", x = 18, y = P_label_y * 0.76,  
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("D strain Perm. P > ", 0.192))) +
  geom_line(aes(x = n_CHROM_arm + (Tx_n - 2) * point_diff,
                y = bp_rate, color = Tx_name, group = Tx_name),
            alpha = 1, linewidth = 0.5) +
  geom_errorbar(aes(x = n_CHROM_arm + (Tx_n - 2) * point_diff,
                    ymin = bp_CI_lo,
                    ymax = bp_CI_up, color = Tx_name),
                width = 0, alpha = 1, linewidth = 0.33) +
  geom_point(aes(x = n_CHROM_arm + (Tx_n - 2) * point_diff,
                 y = bp_rate,
                color = Tx_name, fill = Tx_name),
                alpha = 0.5, size = 2, shape = 21, stroke = 1) +
  scale_color_manual(values = txPal) +
  scale_fill_manual(values = txPal) +
  scale_y_continuous(labels = function(x) scientific_10(x, 2),
                     breaks = c(0, seq(1e-9, 5e-9, 1e-9)),
                     expand = c(0.0125, 0)) +
  scale_x_continuous(labels = roman_chr, expand = c(0, 0), 
                     limits = c(0, 33),
                     breaks = seq(1.5, 31.5, 2)) +
  # ylim(c(0, NA)) +
  ylab(bquote("iLOH event rate (b"*p^-1 ~gen^-1*")")) + 
  xlab("Chromosome arm") +
  theme(axis.text.x = element_text(vjust = 1),
        panel.grid.major.y = element_line(linewidth = 0.25),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        # panel.background = element_rect(color = "grey80"),
        text = element_text(size = 12),
        legend.title = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.9, 0.9),
        legend.background = element_rect(fill = "white", color = "white"),
        plot.margin = margin(0.5, 1, 0.1, 0.2, "lines"))

iLOHrate_CHROMarm_line

ggsave(file.path(figures_dir, "iLOHrate_CHROMarm_segment_2025_06.pdf"), 
       plot = iLOHrate_CHROMarm_line,
       device = "pdf",
       width = 7.5, height = 3.5, 
       units = "in")


## Terminal events -----
tLOHcounts_ID_CHROMarm <-  BPrate_CHROMarm_IvT_perClone %>% 
  filter(isTerm == "T")

tLOHcounts_ID_CHROMarm <- tLOHcounts_ID_CHROMarm %>%
  CategoriesFromID(., "T_Lxx", T) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

BPrate_CHROMarm_IvT_perClone %>%
  filter(isTerm == "T") %>%
  group_by(Tx_name, n_gens_ID, CHROM_arm, arm_length_f) %>%
  summarize(CHROM_arm_rate_mean = mean(CHROM_arm_rate),
            CHROM_arm_P0 = -log(sum(CHROM_arm_rate == 0)/n()))

tLOHcounts_Tx_CHROMarm_mean <- tLOHcounts_ID_CHROMarm %>% 
  group_by(Tx_name, CHROM_arm, arm_length_f) %>% 
  summarize(n = n() - 1,
            total_LOH = sum(CHROM_arm_count), 
            mean_LOH = mean(CHROM_arm_count), 
            se_LOH = se(CHROM_arm_count), 
            CHROM_arm_P0 = -log(sum(CHROM_arm_count == 0)/n()),
            mean_rate = sum(CHROM_arm_count)/n(), 
            se_rate = se(CHROM_arm_count)/n(), 
            CI_rate = 1.96*se(CHROM_arm_count)/n())

tLOH_CHROMarm_CI_list <- tLOHcounts_ID_CHROMarm %>% 
  group_by(Tx_name, CHROM_arm) %>%
  group_modify(~ data.frame(boot.ci(boot(.x$CHROM_arm_count,
                                         statistic = sum.fun, R = 1000), 
                                    type = "perc")$percent[4:5] %>% t())) %>%
  rename(CI_95lo = X1, CI_95up = X2) %>% 
  select(CI_95lo, CI_95up)

tLOHcounts_Tx_CHROMarm_mean <- merge(tLOHcounts_Tx_CHROMarm_mean, 
                                     tLOH_CHROMarm_CI_list,
                                     by = c("Tx_name", "CHROM_arm"))

tLOHcounts_Tx_CHROMarm_mean$arm_length <- rep(chrom_arm_lengths$length, 3)

tLOHcounts_Tx_CHROMarm_mean <- tLOHcounts_Tx_CHROMarm_mean %>% 
  group_by(Tx_name, CHROM_arm) %>%
  mutate(bp_rate = total_LOH/arm_length,
         bp_CI_lo = CI_95lo/arm_length,
         bp_CI_up = CI_95up/arm_length)

tLOHcounts_Tx_CHROMarm_mean$per_gen_rate <- OperateByFactorMatch(
  n_clones_Tx[, c("Tx_name", "n")],
  tLOHcounts_Tx_CHROMarm_mean[, c("Tx_name", "total_LOH")],
  .fun = function(x, y) y/x/n_gens)

tLOHcounts_Tx_CHROMarm_mean$per_gen_CI_lo <- OperateByFactorMatch(
  n_clones_Tx[, c("Tx_name", "n")],
  tLOHcounts_Tx_CHROMarm_mean[, c("Tx_name", "CI_95lo")],
  .fun = function(x, y) y/x/n_gens)

tLOHcounts_Tx_CHROMarm_mean$per_gen_CI_up <- OperateByFactorMatch(
  n_clones_Tx[, c("Tx_name", "n")],
  tLOHcounts_Tx_CHROMarm_mean[, c("Tx_name", "CI_95up")],
  .fun = function(x, y) y/x/n_gens)

tLOHcounts_Tx_CHROMarm_mean <- tLOHcounts_Tx_CHROMarm_mean %>% 
  mutate(bp_rate = per_gen_rate/arm_length,
         bp_CI_lo = per_gen_CI_lo/arm_length,
         bp_CI_up = per_gen_CI_up/arm_length)


# Permutation test for each chromosome and combo of strains
# Measures the difference in means, so normalized to n clones
Tx_combo <- data.frame(Tx_1 = c("WT", "WT"), Tx_2 = c("Cas9", "Drive"))
tLOHrate_CHROMarm_perm <- data.frame(NULL)
for(tx in 1:nrow(Tx_combo)){
  # tx = 1
  all_ChrArm_perm <- data.frame(Combo = with(Tx_combo[tx, ], paste(Tx_1, Tx_2, sep = "-")), 
                                CHROM_arm = chrom_arm_lengths$CHROM_arm, 
                                obsvStat = 0, critVal = 0, pVal = 0, rejectNull = 0)
  
  for(c in seq_along(chrom_arm_lengths$CHROM_arm)) {
    # c = 1
    chr = chrom_arm_lengths$CHROM_arm[c]
    CHROMarm_LOHcounts_ID <- tLOHcounts_ID_CHROMarm %>% filter(CHROM_arm == chr)
    CHROMarm_perm <- perm_test(CHROMarm_LOHcounts_ID, 
                               cat_var = "Tx_name", 
                               cat_names = with(Tx_combo[tx, ], c(Tx_1, Tx_2)), 
                               response_var = "CHROM_arm_count", 
                               .alpha = 0.05,
                               n_perms = 10000, alt_hyp = "two-tailed",
                               rtrn = "all", include_matrix = F)
    all_ChrArm_perm[c, 3:6] <- unlist(CHROMarm_perm[1:4])
  }
  tLOHrate_CHROMarm_perm <- rbind(tLOHrate_CHROMarm_perm, all_ChrArm_perm)
}

tLOHrate_CHROMarm_perm <- tLOHrate_CHROMarm_perm %>%
  group_by(Combo) %>%
  BHcorrection() %>%
  mutate(p_adjust = p.adjust(pVal, "BH"))

tLOHrate_CHROMarm_perm %>%
  arrange(p_adjust) %>% head()

tLOH_WvsC_CHROMarm_chisq <- chisq.test(matrix(c(tLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "WT") %>% pull(total_LOH),
                                                tLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "Cas9") %>% pull(total_LOH)), ncol = 2))

tLOH_WvsD_CHROMarm_chisq <- chisq.test(matrix(c(tLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "WT") %>% pull(total_LOH),
                                                tLOHcounts_Tx_CHROMarm_mean %>% filter(Tx_name == "Drive") %>% pull(total_LOH)), ncol = 2))

tLOH_CHROMarm_chisq_P <- c(signif(tLOH_WvsC_CHROMarm_chisq$p.value, 3),
                           signif(tLOH_WvsD_CHROMarm_chisq$p.value, 3))

tLOH_CHROMarm_perm_P <- signif(tLOHrate_CHROMarm_perm %>% group_by(Combo) %>% 
                                 summarize(mn = min(p_adjust)) %>% pull(mn), 3)

tLOHcounts_Tx_CHROMarm_mean$n_CHROM_arm <- as.numeric(tLOHcounts_Tx_CHROMarm_mean$CHROM_arm)
tLOHcounts_Tx_CHROMarm_mean$Tx_n <- as.numeric(tLOHcounts_Tx_CHROMarm_mean$Tx_name)

tLOHcounts_inter_data_lines <- tLOHcounts_Tx_CHROMarm_mean %>% 
  group_by(Tx_name) %>%
  mutate(.x = n_CHROM_arm + 0.2,
         .xend =  n_CHROM_arm + 0.8,
         .y = bp_rate,
         .yend = lead(bp_rate)) %>%
  slice(1:(n() - 1)) %>%
  select(Tx_name, .x, .xend, .y, .yend)

P_label_y <- 1.95E-9
P_label_x <- 6

#------------------------------------------------------------------------------#
# Figure S6A tLOH rates by Chr arm -----
tLOHrate_CHROMarm_line <- tLOHcounts_Tx_CHROMarm_mean %>% 
  ggplot() + 
  annotate(geom = "rect", xmin = seq(1.5, 32.5, 2), xmax = seq(2.5, 33.5, 2),
           ymin = -Inf, ymax = Inf, fill = "grey70", color = "transparent", alpha = 0.05) +
  geom_vline(data = data.frame(.x = seq(0.5, 30.5, 2)), aes(xintercept = .x),
             color = "grey50", linewidth = 0.01) +
  geom_text(data = arm_labels,
            aes(x = .x, y = -0.5e-10, label = arm), 
            color = arm_labels$.color, inherit.aes = F, size = 2.5) +
  annotate(geom = "label", x = P_label_x, y = P_label_y * 1, 
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("C strain ", chi^2, " P = ", 0.473))) +
  annotate(geom = "label", x = P_label_x, y = P_label_y * 0.92,  
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("C strain Perm. P > ", 0.357))) +
  annotate(geom = "label", x = P_label_x, y = P_label_y * 0.84,  
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("D strain ", chi^2, " P = ", 0.669))) +
  annotate(geom = "label", x = P_label_x, y = P_label_y * 0.76,  
           label.size = 0, label.padding = unit(0.25, "lines"), hjust = 0, size = 3,
           label = expression(paste("D strain Perm. P > ", 0.832))) +
  geom_line(aes(x = n_CHROM_arm + (Tx_n - 2) * point_diff,
                y = bp_rate, color = Tx_name, group = Tx_name),
            alpha = 1, linewidth = 0.5) +
  geom_errorbar(aes(x = n_CHROM_arm + (Tx_n - 2) * point_diff,
                    ymin = bp_CI_lo,
                    ymax = bp_CI_up, color = Tx_name),
                width = 0, alpha = 1, linewidth = 0.33) +
  geom_point(aes(x = n_CHROM_arm + (Tx_n - 2) * point_diff,
                 y = bp_rate,
                 color = Tx_name, fill = Tx_name),
             alpha = 0.5, size = 2, shape = 21, stroke = 1) +
  scale_color_manual(values = txPal) +
  scale_fill_manual(values = txPal) +
  scale_y_continuous(labels = function(x) scientific_10(x, 2),
                     breaks = c(0, seq(5e-10, 5e-9, 5e-10)),
                     expand = c(0.0125, 0)) +
  scale_x_continuous(labels = roman_chr, expand = c(0, 0), 
                     limits = c(0, 33),
                     breaks = seq(1.5, 31.5, 2)) +
  # ylim(c(0, NA)) +
  ylab(bquote("tLOH event rate ("*bp^-1 ~gen^-1*")")) + 
  xlab("Chromosome arm") +
  theme(axis.text.x = element_text(vjust = 1),
        panel.grid.major.y = element_line(linewidth = 0.25),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        # panel.background = element_rect(color = "grey80"),
        text = element_text(size = 12),
        legend.title = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.9, 0.9),
        legend.background = element_rect(fill = "white", color = "white"),
        plot.margin = margin(0.5, 1, 0.1, 0.2, "lines"))

tLOHrate_CHROMarm_line

ggsave(file.path(figures_dir, "tLOHrate_CHROMarm_segment_2025_06.pdf"), 
       plot = tLOHrate_CHROMarm_line,
       device = "pdf",
       width = 7.5, height = 3.5, 
       units = "in")

#------------------------------------------------------------------------------#
# Breakpoint /bp/gen rate 50kb windows -----
# Interstitial events ---- 
all_LOHbounds_merge <- all_LOHbounds_merge %>% 
  GetLOHcoordinates()

LOH_BPrate_SW <- all_LOHbounds_merge %>%
  mutate(bp = 1) %>%
  mutate(POSi = est_mid) %>%
  SliderCalc(data_col = "bp", index_col = "POSi", 
             window_size = 50000, slide_interval = 10000,
             summary_stat = sum, factor_col = "Tx", chrom_win = T, telo_exclude = 7500) %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

LOH_BPrate_SW$per_clone <- OperateByFactorMatch(n_clones_Tx[, c("Tx_name", "n")], 
                                                   LOH_BPrate_SW[, c("Tx_name", "bp")],
                                                    .fun = function(x, y) y/x)
LOH_BPrate_SW$start_POS <- LOH_BPrate_SW %>% ConvertPosIndicies(pos_col = "start", index_out = "POS")
LOH_BPrate_SW$end_POS <- LOH_BPrate_SW %>% ConvertPosIndicies(pos_col = "end", index_out = "POS")

LOH_BPrate_SW <- LOH_BPrate_SW %>% 
  mutate(length = end - start,
         bp_rate = per_clone/length/n_gens,
         mid_POS = round((start_POS + end_POS)/2),
         mid_POSi = (start + end)/2,
         mid_POS_kb = mid_POS/1000, 
         mid_POSi_kb = (start + end)/2000,
         rom_CHROM = factor(chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)], levels = roman_chr))

iLOH_BPrate_SW <- all_LOHbounds_merge %>%
  mutate(bp = 1) %>%
  filter(!isTerm) %>%
  mutate(POSi = est_mid) %>%
  SliderCalc(data_col = "bp", index_col = "POSi", 
             window_size = 50000, slide_interval = 10000,
             summary_stat = sum, factor_col = "Tx", chrom_win = T, telo_exclude = 7500) %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"))


iLOH_BPrate_SW$per_clone <- OperateByFactorMatch(n_clones_Tx[, c("Tx_name", "n")], 
                                                    iLOH_BPrate_SW[, c("Tx_name", "bp")],
                                                    .fun = function(x, y) y/x)
iLOH_BPrate_SW$start_POS <- iLOH_BPrate_SW %>% ConvertPosIndicies(pos_col = "start", index_out = "POS")
iLOH_BPrate_SW$end_POS <- iLOH_BPrate_SW %>% ConvertPosIndicies(pos_col = "end", index_out = "POS")

iLOH_BPrate_SW <- iLOH_BPrate_SW %>% 
  mutate(length = end - start,
         bp_rate = per_clone/length/n_gens,
         mid_POS = round((start_POS + end_POS)/2),
         mid_POSi = (start + end)/2,
         mid_POS_kb = mid_POS/1000, 
         mid_POSi_kb = (start + end)/2000,
         rom_CHROM = factor(chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)], levels = roman_chr))

iLOH_ID_SW <- all_LOHbounds_merge %>% 
  mutate(bp = 1,
         POSi = est_mid) %>%
  filter(!isTerm) %>%
  # filter(!cross_h_term) %>% 
  SliderCalc(data_col = "bp", index_col = "POSi", 
             window_size = 50000, slide_interval = 10000, telo_exclude = telo_length,
             summary_stat = sum, factor_col = "ID", chrom_win = T) %>%
  mutate(Tx = substr(ID, 1, 1),
         Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

Tx_name_levels <- c("WT", "Cas9", "Drive")

BootCIs_SW <- function(df, .n_clones_Tx = n_clones_Tx,
                            reps = 1000, alpha = 0.05) {
  # df <- LOH_ID_SW
  t_lo <- floor(reps * (alpha/2))
  t_up <- ceiling(reps * (1 - (alpha/2)))
  CI_df <- data.frame(NULL)
  Tx_levels <- .n_clones_Tx$Tx_name
  for(tx in Tx_levels) {
    # tx <- "Cas9"
    n_id <- .n_clones_Tx %>% filter(Tx_name == tx) %>% pull(n)
    tx_CI_df <- data.frame(NULL)
    for(chr in chrom_bounds_Ref$CHROM) {
      # chr <- "01"
      sub_df <- df %>% filter(Tx_name == tx, CHROM == chr)
      s_POSi <- sub_df %>% distinct(start) %>%
        arrange(start) %>% pull(start)
      n_s <- length(s_POSi)
      fract_m <- matrix(nrow = n_s, ncol = reps)
      for(rep in 1:reps) {
        # rep <- 1
        sample_df <- sub_df %>% group_by(start) %>% sample_n(size = n_id, replace = T)
        n_loh <- sum(sample_df$bp)
        n_loh <- ifelse(n_loh == 0, 1, n_loh)
        rep_v <- sample_df %>% group_by(start) %>% summarize(f = sum(bp)/n_id) %>% pull(f)
        fract_m[, rep] <- rep_v
        
      }
      fract_m_sort <- t(apply(fract_m, 1, sort))
      chrom_CI_df <- data.frame(Tx_name = tx, CHROM = chr, start = s_POSi, 
                                CI_lo = fract_m_sort[, t_lo], CI_up = fract_m_sort[, t_up])
      tx_CI_df <- rbind(tx_CI_df, chrom_CI_df)
    }
    CI_df <- rbind(CI_df, tx_CI_df)
  }
  CI_df$Tx_name <- factor(CI_df$Tx_name, levels = Tx_name_levels)
  CI_df <- CI_df %>% arrange(Tx_name, start)
  return(CI_df)
}

iLOH_SW_CIs <- iLOH_ID_SW %>% BootCIs_SW(., reps = 1000)

iLOH_BPrate_SW <- merge(iLOH_BPrate_SW, iLOH_SW_CIs, 
                        by = c("Tx_name", "CHROM", "start")) %>%
  arrange(Tx_name, CHROM, start)

iLOH_BPrate_SW <- iLOH_BPrate_SW %>% 
  mutate(bpCI_lo = CI_lo/length/n_gens,
         bpCI_up = CI_up/length/n_gens)


Tx_ID_combo <- data.frame(Tx_1 = c("W", "W"), Tx_2 = c("C", "D"))
all_LOHbounds_merge <- all_LOHbounds_merge %>% mutate(Tx_ID = Recode_Tx_ID(Tx, tx_type = "Tx_ID"))
# Wasserstein test for all chromosomes and treatment combos !!!!#####
all_CHROM_iLOHprop_AD <- data.frame(NULL)
for(tx in 1:nrow(Tx_ID_combo)){
  # tx = 1
  Tx_1 <- Tx_ID_combo$Tx_1[tx]
  Tx_2 <- Tx_ID_combo$Tx_2[tx]
  Combo_Chr_AD <- data.frame(Combo = with(Tx_ID_combo[tx, ], paste(Tx_1, Tx_2, sep = "-")),
                             Tx_1 = Tx_1, Tx_2 = Tx_2,
                             CHROM = chrom_bounds_Ref$CHROM, 
                             ADstat = 0, pVal = 0)
  LOH_1 <- all_LOHbounds_merge %>% 
    filter(Tx_ID == Tx_1) %>% 
    filter(!isTerm) %>%
    select(Tx_ID, ID, CHROM, est_mid_POS)
  LOH_2 <- all_LOHbounds_merge %>% 
    filter(Tx_ID == Tx_2) %>% 
    filter(!isTerm) %>%
    select(Tx_ID, ID, CHROM, est_mid_POS)
  # AD_LOHcounts$Tx_ID <- droplevels(AD_LOHcounts$Tx_ID)
  for(ch in seq_along(chrom_bounds_Ref$CHROM)) {
    # ch = 8
    chr = chrom_bounds_Ref$CHROM[ch]
    Chr_LOH_1 <- LOH_1 %>% filter(CHROM == chr)
    Chr_LOH_2 <- LOH_2 %>% filter(CHROM == chr)
    Chr_AD <- wass_test(Chr_LOH_1$est_mid_POS, Chr_LOH_2$est_mid_POS, nboots = 5000)
    Combo_Chr_AD[ch, c(5, 6)] <- Chr_AD[1:2]
  }
  all_CHROM_iLOHprop_AD <- rbind(all_CHROM_iLOHprop_AD, Combo_Chr_AD)
}

all_CHROM_iLOHprop_AD <- all_CHROM_iLOHprop_AD %>% 
  group_by(Combo) %>%
  BHcorrection() %>%
  mutate(p_adjust = p.adjust(pVal))

all_CHROM_iLOHprop_AD %>% arrange(pVal) %>% head()

max_rate <- max(iLOH_BPrate_SW$bp_rate) * 1.2
y_scale <- ceiling(log10(max_rate)) - 1
# y_max <- 10^y_scale
y_max <- 6*10^(y_scale)
y_incr <- 2.5*10^(y_scale)

scale_bar <- data.frame(rom_CHROM = chrom_bounds_Ref$rom_CHROM, scale = 50, 
                        .x = 7.5, .xend = 57.5, .y = -2E-10, .yend = -2E-10)


#------------------------------------------------------------------------------#
# Figure 3B iLOH rates across genome windows -----
iBPrate_SW_plot <- iLOH_BPrate_SW %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name")) %>%
  ggplot() + 
  geom_label(data = chrom_bounds_Ref, aes(x = 0, y = y_max, label = rom_CHROM), 
             label.size = 0, hjust = 0, vjust = 1, size = 3) +
  geom_rect(data = chrom_arms,
            aes(xmin = 0, xmax = (abs(arm_1_cent) + arm_2_cent)/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = "white", color = "grey70") +
  geom_errorbar(data = scale_bar, 
               aes(xmin = .x, xmax = .xend, y = .y),
               linewidth = 0.35, color = "maroon4", width = 1.5E-10) +
  geom_vline(data = centrom_df, aes(xintercept = POS/1000), 
             linewidth = 0.5, color = "orange2", alpha = 0.5) +
  # geom_ribbon(aes(x = mid_POS/1000, y = bp_rate, ymin = bpCI_lo, ymax = bpCI_up, 
  #                 fill = Tx_name, color = Tx_name),
  #             linewidth = 0.05, alpha = 0.1) +
  geom_line(aes(x = mid_POS/1000, y = bp_rate, color = Tx_name), linewidth = 0.75) +
  scale_x_continuous(name = "Window position (kb)", 
                     limits = c(0, NA),
                     expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) scientific_10(x, 2),
                     breaks = c(0, seq(y_incr, y_max, y_incr)),
                     expand = c(0, 1E-10),
                     name = bquote("iLOH event rate (b" *p^-1 ~gen^-1*")")) +
  scale_color_manual(values = txPal, name = "Strain") + 
  scale_fill_manual(values = txPal, name = "Strain") + 
  facet_wrap(~rom_CHROM, ncol = 4, scales = "free_x") +
  theme(text = element_text(size = 12),
        strip.text = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 9),
        panel.grid.major.x = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "grey40", size = 0.1),
        panel.spacing.y = unit(0, "lines"),
        legend.position = "inside",
        legend.position.inside = c(0.95, 0.94),
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "lines"),
        legend.margin = margin(0.1, 0.1, 0.1, 0.1, "lines"),
        legend.background = element_rect(color = "grey30", fill = alpha("white", 0.5), 
                                         linewidth = 0.15),
        plot.margin = margin(0.5, 1, 0.1, 0.2, "lines"))

iBPrate_SW_plot

ggsave(file.path(figures_dir, "iBPrate_SW50x5_plot_2025_06.pdf"), 
       plot = iBPrate_SW_plot,
       device = "pdf",
       width = 7.5, height = 3.75, 
       units = "in")


## Terminal events -----
tLOH_BPrate_SW <- all_LOHbounds_merge %>%
  mutate(bp = 1) %>%
  filter(isTerm) %>%
  GetLOHcoordinates() %>%
  mutate(POSi = est_mid) %>%
  SliderCalc(data_col = "bp", index_col = "POSi", 
             window_size = 50000, slide_interval = 10000,
             summary_stat = sum, factor_col = "Tx", chrom_win = T, telo_exclude = 7500) %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

tLOH_BPrate_SW$per_clone <- OperateByFactorMatch(n_clones_Tx[, c("Tx_name", "n")], 
                                                    tLOH_BPrate_SW[, c("Tx_name", "bp")],
                                                    .fun = function(x, y) y/x)
tLOH_BPrate_SW$start_POS <- tLOH_BPrate_SW %>% ConvertPosIndicies(pos_col = "start", index_out = "POS")
tLOH_BPrate_SW$end_POS <- tLOH_BPrate_SW %>% ConvertPosIndicies(pos_col = "end", index_out = "POS")

tLOH_BPrate_SW <- tLOH_BPrate_SW %>% 
  mutate(length = end - start + 1,
         bp_rate = per_clone/length/n_gens,
         mid_POS = round((start_POS + end_POS)/2),
         mid_POSi = (start + end)/2,
         mid_POS_kb = mid_POS/1000, 
         mid_POSi_kb = (start + end)/2000,
         rom_CHROM = factor(chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)], levels = roman_chr))

tLOH_ID_SW <- all_LOHbounds_merge %>% 
  mutate(bp = 1,
         POSi = est_mid) %>%
  filter(isTerm) %>%
  # filter(!cross_h_term) %>% 
  SliderCalc(data_col = "bp", index_col = "POSi", 
             window_size = 50000, slide_interval = 10000, telo_exclude = telo_length,
             summary_stat = sum, factor_col = "ID", chrom_win = T) %>%
  mutate(Tx = substr(ID, 1, 1),
         Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

# tLOH_SW_CIs <- tLOH_ID_SW %>% BootCIs_SW(., reps = 1000)
# 
# tLOH_BPrate_SW <- merge(tLOH_BPrate_SW, tLOH_SW_CIs, by = c("Tx_name", "CHROM", "start")) %>%
#   arrange(Tx_name, CHROM, start)
# 
# tLOH_BPrate_SW <- tLOH_BPrate_SW %>% 
#   mutate(bpCI_lo = CI_lo/length/n_gens,
#          bpCI_up = CI_up/length/n_gens)

# Wasserstein test for all chromosomes and treatment combos !!!!#####
all_CHROM_tLOHprop_AD <- data.frame(NULL)
for(tx in 1:nrow(Tx_ID_combo)){
  # tx = 1
  Tx_1 <- Tx_ID_combo$Tx_1[tx]
  Tx_2 <- Tx_ID_combo$Tx_2[tx]
  Combo_Chr_AD <- data.frame(Combo = with(Tx_ID_combo[tx, ], paste(Tx_1, Tx_2, sep = "-")),
                             Tx_1 = Tx_1, Tx_2 = Tx_2,
                             CHROM = chrom_bounds_Ref$CHROM, 
                             ADstat = 0, pVal = 0)
  LOH_1 <- all_LOHbounds_merge %>% 
    filter(Tx_ID == Tx_1) %>% 
    filter(isTerm) %>%
    select(Tx_ID, ID, CHROM, est_mid_POS)
  LOH_2 <- all_LOHbounds_merge %>% 
    filter(Tx_ID == Tx_2) %>% 
    filter(!isTerm) %>%
    select(Tx_ID, ID, CHROM, est_mid_POS)
  # AD_LOHcounts$Tx_ID <- droplevels(AD_LOHcounts$Tx_ID)
  for(ch in seq_along(chrom_bounds_Ref$CHROM)) {
    # ch = 8
    chr = chrom_bounds_Ref$CHROM[ch]
    Chr_LOH_1 <- LOH_1 %>% filter(CHROM == chr)
    Chr_LOH_2 <- LOH_2 %>% filter(CHROM == chr)
    Chr_AD <- wass_test(Chr_LOH_1$est_mid_POS, Chr_LOH_2$est_mid_POS, nboots = 5000)
    Combo_Chr_AD[ch, c(5, 6)] <- Chr_AD[1:2]
  }
  all_CHROM_tLOHprop_AD <- rbind(all_CHROM_tLOHprop_AD, Combo_Chr_AD)
}

all_CHROM_tLOHprop_AD <- all_CHROM_tLOHprop_AD %>% 
  group_by(Combo) %>%
  BHcorrection() %>%
  mutate(p_adjust = p.adjust(pVal))

all_CHROM_tLOHprop_AD %>% arrange(pVal) %>% head()

max_rate <- max(tLOH_BPrate_SW$bp_rate) * 1.2
y_scale <- ceiling(log10(max_rate)) - 1
# y_max <- 10^y_scale
y_max <- 5*10^(y_scale)
y_incr <- 2.5*10^(y_scale)

#------------------------------------------------------------------------------#
# Figure S6B iLOH rates across genome windows -----
tBPrate_SW_plot <- tLOH_BPrate_SW %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name")) %>%
  ggplot() + 
  geom_label(data = chrom_bounds_Ref, aes(x = 0, y = y_max, label = rom_CHROM), 
             label.size = 0, hjust = 0, vjust = 1, size = 3) +
  geom_rect(data = chrom_arms,
            aes(xmin = 0, xmax = (abs(arm_1_cent) + arm_2_cent)/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = "white", color = "grey70") +
  geom_errorbar(data = scale_bar, 
                aes(xmin = .x, xmax = .xend, y = .y),
                linewidth = 0.35, color = "maroon4", width = 1.5E-10) +
  geom_vline(data = centrom_df, aes(xintercept = POS/1000), 
             linewidth = 0.5, color = "orange2", alpha = 0.5) +
  # geom_ribbon(aes(x = mid_POS/1000, y = bp_rate, ymin = bpCI_lo, ymax = bpCI_up, fill = Tx_name, color = Tx_name),
  #             size = 0.05, alpha = 0.1) +
  geom_line(aes(x = mid_POS/1000, y = bp_rate, color = Tx_name), linewidth = 0.75) +
  scale_x_continuous(name = "Window position (kb)", 
                     limits = c(0, NA),
                     expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) scientific_10(x, 2),
                     # labels = c(0, format(seq(y_incr, y_max, y_incr), scientific = T)),
                     breaks = c(0, seq(y_incr, y_max, y_incr)),
                     expand = c(0, 1E-10),
                     name = bquote("tLOH event rate (b" *p^-1 ~gen^-1*")")) +
  scale_color_manual(values = txPal, name = "Strain") + 
  scale_fill_manual(values = txPal, name = "Strain") + 
  facet_wrap(~rom_CHROM, ncol = 4, scales = "free_x") +
  theme(text = element_text(size = 12),
        strip.text = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 9),
        panel.grid.major.x = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "grey40", size = 0.1),
        panel.spacing.y = unit(0, "lines"),
        legend.position = "inside",
        legend.position.inside = c(0.95, 0.94),
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "lines"),
        legend.margin = margin(0.1, 0.1, 0.1, 0.1, "lines"),
        legend.background = element_rect(color = "grey30", fill = alpha("white", 0.5), 
                                         linewidth = 0.15),
        plot.margin = margin(0.5, 1, 0.1, 0.2, "lines"))

tBPrate_SW_plot

ggsave(file.path(figures_dir, "tBPrate_SW50x5_plot_2025_06.pdf"), 
       plot = tBPrate_SW_plot,
       device = "pdf",
       width = 7.5, height = 3.75, 
       units = "in")

#------------------------------------------------------------------------------#
# Plot Figures 3 and S6 -----
# Combine arm-wise and 50-kb rate plots

iLOHrate_CHROMarm_SW_combo <- iLOHrate_CHROMarm_line / iBPrate_SW_plot +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 16, face = 'bold'))

iLOHrate_CHROMarm_SW_combo

ggsave(file.path(figures_dir, "iLOHrate_CHROMarm_SW_combo_2025_06.pdf"), 
       plot = iLOHrate_CHROMarm_SW_combo,
       device = "pdf",
       width = 7.5, height = 7.5, 
       units = "in")

tLOHrate_CHROMarm_SW_combo <- tLOHrate_CHROMarm_line / tBPrate_SW_plot +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 16, face = 'bold'))

tLOHrate_CHROMarm_SW_combo

ggsave(file.path(figures_dir, "tLOHrate_CHROMarm_SW_combo_2025_06.pdf"), 
       plot = tLOHrate_CHROMarm_SW_combo,
       device = "pdf",
       width = 7.5, height = 7.5, 
       units = "in")

#------------------------------------------------------------------------------#
# LOH conversion rate 50kb windows -----

all_LOHrates_SW50k <- all_GT_bounds %>%
  LOHrateSW(by_GT = F, win = 50000, slide_dist = 50000, 
            telo_exclude = telo_length, chrom_df = chrom_bounds_Ref)

mean_LOHrates50k <- all_LOHrates_SW50k %>% 
  mutate(Tx = substr(ID, 1, 1),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"),
         POSi = start_POSi, POS = start_POS) %>%
  rateMeans_xTx(per_gen = T) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx_name, "Tx_ID"))

all_LOHrates_SW50k_CI <- all_LOHrates_SW50k %>% 
  mutate(Tx = substr(ID, 1, 1),
         Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"),
         POSi = start_POSi, POS = start_POS) %>%
  group_by(Tx_name, POSi) %>%
  summarize(CI_lo = boot.ci(boot(LOH_rate, mean.fun, 1000), type = "perc")$percent[4] / n_gens,
            CI_up = boot.ci(boot(LOH_rate, mean.fun, 1000), type = "perc")$percent[5] / n_gens)

mean_LOHrates50k <- merge(mean_LOHrates50k, all_LOHrates_SW50k_CI, by = c("Tx_name", "POSi")) %>% 
  mutate(rateCI_lo = CI_lo / n_gens)

mean_LOHrates50k <- mean_LOHrates50k %>%
  ChromosomeCoordinates(., chrom_bounds_Ref)

smooth_sw_in <- mean_LOHrates50k 

smooth_sw_in$end_POS <- ConvertPosIndicies(smooth_sw_in, pos_col = "end_POSi", index_out = "POS")

smooth_sw_in <- smooth_sw_in %>%
  mutate(per_gen_rate = rate,
         per_gen_se = std_err,
         plot_POS = (POS + end_POS)/2,
         rom_CHROM = factor(roman_chr[as.numeric(CHROM)], roman_chr))

chrom_arms <- chrom_arms %>%
  mutate(rom_CHROM = factor(roman_chr[as.numeric(CHROM)], roman_chr))

lims <- smooth_sw_in %>% 
  group_by(CHROM) %>% 
  summarise(xmin=min(POS), xmax=max(end_POS))

lims$breaks <- floor((lims$xmax - lims$xmin)/50000)

ylims <- c(0, NA)
y_max <- max(smooth_sw_in$CI_up)

scale_bar_LOH <- data.frame(rom_CHROM = chrom_bounds_Ref$rom_CHROM, scale = 50, 
                             .x = 7.5, .xend = 57.5, .y = -1E-5, .yend = -1E-5)

#------------------------------------------------------------------------------#
# Figure S7 LOH conversion rates across genome windows -----
SW_LOH_plot <- smooth_sw_in %>%
  ggplot() + 
  geom_label(data = chrom_bounds_Ref, aes(x = 0, y = y_max, label = rom_CHROM), 
             label.size = 0, hjust = 0, vjust = 1, size = 3) +
  geom_rect(data = chrom_arms,
            aes(xmin = 0, xmax = (abs(arm_1_cent) + arm_2_cent)/1000,
                ymin = -Inf, ymax = Inf),
            alpha = 0.2, fill = "white", color = "grey70") +
  geom_errorbar(data = scale_bar_LOH, 
                aes(xmin = .x, xmax = .xend, y = .y),
                linewidth = 0.25, color = "maroon4", width = 5E-6) +
  geom_vline(data = chrom_arms,
             aes(xintercept = abs(arm_1_cent)/1000), size = 0.5, color = "orange2", alpha = 0.5) +
  geom_ribbon(aes(x = plot_POS/1000, 
                  y = per_gen_rate,
                  xmin = plot_POS/1000, xmax = plot_POS/1000, 
                  ymin = ifelse(rate < std_err * 1.96, 0, rate - std_err * 1.96),
                  ymax = rate + std_err * 1.96,
                  # ymin = CI_lo,
                  # ymax = CI_up,
                  fill = Tx_name),
              alpha = 0.1) +
  geom_line(aes(x = plot_POS/1000, y = per_gen_rate, color = Tx_name),
            size = 0.35)  +
  scale_color_manual(values = txPal, name = "Strain") +
  scale_fill_manual(values = txPal, name = "Strain") +
  scale_x_continuous(expand = expansion(0, 0)) +
  scale_y_continuous(expand = expansion(0, 1E-5), 
                     labels = function(x) scientific_10(x, 1),
                     breaks = c(0, 2E-4, 4E-4, 6E-4)) +
  xlab("Window position (kbp)") + 
  ylab(bquote("LOH conv. rate (b"*p^-1 ~gen^-1*")"))  +
  facet_wrap(~rom_CHROM, ncol = 4, strip.position = "top", scales = "free_x") +
  theme(text = element_text(size = 12),
        strip.text = element_blank(),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 9),
        panel.grid.major.x = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "grey40", size = 0.1),
        panel.spacing.y = unit(0, "lines"),
        legend.position = "inside",
        legend.position.inside = c(0.075, 0.94),
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "lines"),
        legend.margin = margin(0.1, 0.1, 0.1, 0.1, "lines"),
        legend.background = element_rect(color = "grey30", fill = alpha("white", 0.5), 
                                         linewidth = 0.15),
        plot.margin = margin(0.5, 1, 0.1, 0.2, "lines"))

SW_LOH_plot

ggsave(file.path(figures_dir, "LOHrate_SW50x10.pdf"), 
       plot = SW_LOH_plot,
       device = "pdf",
       width = 7.5, height = 3.75, 
       units = "in",
       dpi = 600)

#------------------------------------------------------------------------------#
# Breakpoint rate vs gRNA similarity in Drive ----

DrivevsWT_breaks <- LOH_BPrate_SW %>% 
  select(Tx_name, CHROM, mid_POS_kb, mid_POSi_kb, per_clone) %>%
  filter(Tx_name != "Cas9") %>% 
  pivot_wider(names_from = Tx_name, values_from = per_clone) %>%
  mutate(rate_diff = (Drive - WT)/(Drive + WT + 0.00001),
         mid_POS_kb)


# From gRNA_seq_position_rate.R
genome_scores_50kb <- genome_scores_50kb %>%
  mutate(mid_POS_kb = mid_POS/1000, 
         # norm_score = (score - min_score)/(max(score) - min_score)
         )

DrivevsWT_POS_plot <- DrivevsWT_breaks %>% 
  # filter(CHROM == "05") %>%
  ggplot() + 
  geom_line(aes(x = mid_POS_kb, y = rate_diff)) +
  geom_line(data = genome_scores_50kb,
            aes(x = mid_POS_kb, y = score), color = "red3") +
  # geom_line(aes(x = mid_POS_kb, y = log(rate, 10), color = Tx_name)) +
  # geom_point(aes(x = mid_POS_kb, y = rate, color = Tx_name)) +
  # xlim(0, max(chrom_lengths_BY)) +
  xlab("Window Position (kbp)") + ylab("Number of Breakpoints / Clone") +
  xlim(0,NA) +
  # scale_y_continuous(limits = c(-1/3, 0.3), 
  #                    breaks = c(-1/3, -2/9, -1/9, seq(0, 0.3, 0.1)), 
  #                    labels = c(210, 140, 70, seq(0, 0.3, 0.1))) +
  # scale_color_manual(values = txPal, name = "Drive Type") + 
  facet_wrap(~CHROM, ncol = 4, scales = "free_x") +
  theme(text = element_text(size = 14), legend.position = "bottom")

DrivevsWT_POS_plot

DrivevsWT_breaks_scores <- cbind(DrivevsWT_breaks, norm_score = genome_scores_50kb$norm_score)

DrivevsWT_breaks_scores %>% 
  # filter(!(WT == 0 & Drive == 0)) %>%
  ggplot() + 
  geom_point(aes(x = rate_diff, y = norm_score)) +
  xlab("Breakpoint rate bias") + ylab("Normailzed gRNA similarity score") +
  ylim(0,1) +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), 
                     labels = c("WT only", "WT higher", "0", "Drive higher", "Drive only")) + 
  theme(panel.grid.minor.x = element_blank())

