#------------------------------------------------------------------------------#
# Compare the numbers of LOH events across treatments

#------------------------------------------------------------------------------#
# Initialize -----
require(webshot2)
source(ini_script)

#------------------------------------------------------------------------------#
# Load in counts table -----
load(BPrates_byClone_Rev_file)
load(LOHrates_byClone_Rev_file)

#------------------------------------------------------------------------------#
LOHcounts_in <- BPrates_byClone_Rev %>%
  mutate(n_LOH_crct = round(n_LOH_crct)) %>%
  CategoriesFromID(., ID_pattern, line_incl_tx = line_incl_tx) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name")) %>% 
  arrange(Tx_ID, ID)

# Mean n_LOH ea Tx --------
LOHcounts_in %>% 
  group_by(Tx_ID) %>%
  summarize(mean_nLOH = mean(n_LOH))

LOHcounts_in %>% 
  group_by(Tx_ID) %>% 
  summarize(mean_nLOH = mean(n_LOH_crct))

#------------------------------------------------------------------------------#
# LOH counts and rates for Table 1 -----
LOH_final_counts_stats <- LOHcounts_in %>% 
  group_by(Tx_ID) %>% 
  summarize(n_clones = n(),
            tot_LOH = sum(n_LOH_crct),
            # P1_LOH = sum(n_P1smpl + n_P1cmplx),
            mean_n_LOH = mean(n_LOH_crct),
            var_n_LOH = var(n_LOH_crct),
            se_n = se(n_LOH_crct),
            meanCI95lo = (mean(n_LOH_crct) - se(n_LOH_crct)*1.96), 
            meanCI95hi = (mean(n_LOH_crct) + se(n_LOH_crct)*1.96),
            genrate = mean(n_LOH_crct)/n_gens, 
            genrateCI95lo = (mean(n_LOH_crct) - se(n_LOH_crct)*1.96)/n_gens, 
            genrateCI95hi = (mean(n_LOH_crct) + se(n_LOH_crct)*1.96)/n_gens)

#------------------------------------------------------------------------------#
# Permutation tests of differences in mean LOH counts -----
W_C_mean_perm <- LOHcounts_in %>% 
  # filter(!Line %in% c("H_F", "H_H")) %>%
  perm_test(df = ., cat_var = "Tx_ID", cat_names = c("C", "W"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.1107

W_D_mean_perm <- LOHcounts_in %>% 
  perm_test(df=., cat_var ="Tx_ID", cat_names = c("D", "W"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.4203

C_D_mean_perm <- LOHcounts_in %>% 
  perm_test(df=., cat_var ="Tx_ID", cat_names = c("D", "C"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.0195

glm(n_LOH_crct ~ Tx_ID, data = LOHcounts_in) %>% summary()

mean_p <- c(round(W_D_mean_perm$p_value, 3),
            round(W_C_mean_perm$p_value, 3),
            round(C_D_mean_perm$p_value, 3))
mean_is_sig <- ifelse(mean_p <= 0.05/3, "*", "")

W_D_test_label <- paste0("mean p = ", mean_p[1], mean_is_sig[1])
W_C_test_label <- paste0("mean p = ", mean_p[2], mean_is_sig[2])
C_D_test_label <- paste0("mean p = ", mean_p[3], mean_is_sig[3])

LOHcounts_in$dot_color <- txPal[as.numeric(LOHcounts_in$Tx_ID)]
LOHcounts_in$fill_color <- txPal[as.numeric(LOHcounts_in$Tx_ID)]
LOHcounts_in$fill_color[LOHcounts_in$ID %in% DA_clones] <- NA
LOHcounts_in <- LOHcounts_in %>% arrange(Tx_ID, n_LOH)
LOH_final_counts_stats$fill_color <- rev(txPal[as.numeric(LOH_final_counts_stats$Tx_ID)])

lab_y <- max(LOHcounts_in$n_LOH_crct)
nudge <- c(2, 6, 10)
max_break <- ceiling(lab_y/5)*5
sr <- 1.1
x_diff <- (sr - 1)/50

#------------------------------------------------------------------------------#
## Figure 2B Corrected LOH counts across treatments -----
LOHcount_dotplot_mean <- LOHcounts_in %>%
  ggplot(aes(x = x_diff, y = n_LOH_crct)) + 
  geom_dotplot(aes(group = Tx_ID), 
               fill = LOHcounts_in$fill_color,
               color = LOHcounts_in$dot_color,
               stroke = 2,
               binwidth = 1, binaxis = "y", 
               stackdir = "center", binpositions = "all",
               dotsize = 0.7, stackratio = sr) +
  stat_summary(color = "white", fun = "mean", fun.min = "mean", fun.max= "mean",
               linewidth = 0.5, width = 0.9, geom = "crossbar") +
  stat_summary(color = "grey30", fun = "mean", fun.min = "mean", fun.max= "mean",
               linewidth = 0.25, width = 0.9, geom = "crossbar") +
  scale_fill_manual(values = txPal) +
  scale_y_continuous(breaks = seq(0, max_break, 5), limits = c(0, NA),
                     name = "Number of LOH events") +
  labs(title = "Detected LOH events") +
  scale_x_continuous(breaks = 0, name = "Number of Clones") +
  theme(axis.ticks.y = element_blank(), 
        plot.margin = unit(c(t = 1, r = 5, b = 5, l = 5), "mm"),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        text = element_text(size = 20), 
        strip.text = element_text(size = 22),
        legend.position = "none") +
  facet_grid(.~Tx_ID, switch = "x")

LOHcount_dotplot_mean

ggsave(file.path(figures_dir, "LOHcount_all_dotplot_2025_06.pdf"),
       plot = LOHcount_dotplot_mean,
       device = "pdf",
       width = 7.5, height = 5.5,
       units = "in")

#------------------------------------------------------------------------------#
## Figure S2 Uncorrected LOH counts across treatments -----
lab_y <- max(LOHcounts_in$n_LOH)
nudge <- c(2, 6, 10)
max_break <- ceiling(lab_y/5)*5
sr <- 1.1
x_diff <- (sr - 1)/50

LOHcount_dotplot_mean_uncrct <- LOHcounts_in %>%
  ggplot(aes(x = x_diff, y = n_LOH)) + 
  geom_dotplot(aes(group = Tx_ID), 
               fill = LOHcounts_in$fill_color,
               color = LOHcounts_in$dot_color,
               stroke = 2,
               binwidth = 1, binaxis = "y", 
               stackdir = "center", binpositions = "all",
               dotsize = 0.7, stackratio = sr) +
  stat_summary(color = "white", fun = "mean", fun.min = "mean", fun.max= "mean",
               linewidth = 0.5, width = 0.9, geom = "crossbar") +
  stat_summary(color = "grey30", fun = "mean", fun.min = "mean", fun.max= "mean",
               linewidth = 0.25, width = 0.9, geom = "crossbar") +
  scale_fill_manual(values = txPal) +
  scale_y_continuous(breaks = seq(0, max_break, 5), limits = c(0, NA),
                     name = "Number of LOH events") +
  labs(title = "Detected LOH events") +
  scale_x_continuous(breaks = 0, name = "Number of Clones") +
  theme(axis.ticks.y = element_blank(), 
        plot.margin = unit(c(t = 1, r = 5, b = 5, l = 5), "mm"),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        text = element_text(size = 20), 
        strip.text = element_text(size = 22),
        legend.position = "none") +
  facet_grid(.~Tx_ID, switch = "x")

LOHcount_dotplot_mean_uncrct

ggsave(file.path(figures_dir, "LOHcount_uncrct_all_dotplot_2025_06.pdf"),
       plot = LOHcount_dotplot_mean,
       device = "pdf",
       width = 7.5, height = 5.5,
       units = "in")

#------------------------------------------------------------------------------#
# Perm test of iLOH and tLOH events separately -----
BPrates_IvT_byClone_Rev <- BPrates_IvT_byClone_Rev %>% 
  CategoriesFromID(., id_pattern = ID_pattern, line_incl_tx = T) %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"))

W_C_iLOH_mean_perm <- BPrates_IvT_byClone_Rev %>%
  filter(!isTerm) %>%
  # filter(!Line %in% c("H_F", "H_H")) %>%
  perm_test(df = ., cat_var = "Tx_ID", cat_names = c("C", "W"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.0559

W_D_iLOH_mean_perm <- BPrates_IvT_byClone_Rev %>%
  filter(!isTerm) %>%
  perm_test(df=., cat_var ="Tx_ID", cat_names = c("D", "W"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.373

W_C_tLOH_mean_perm <- BPrates_IvT_byClone_Rev %>%
  filter(isTerm) %>%
  # filter(!Line %in% c("H_F", "H_H")) %>%
  perm_test(df = ., cat_var = "Tx_ID", cat_names = c("C", "W"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.0559

W_D_tLOH_mean_perm <- BPrates_IvT_byClone_Rev %>%
  filter(isTerm) %>%
  perm_test(df=., cat_var ="Tx_ID", cat_names = c("D", "W"), response_var = "n_LOH_crct", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.373

#------------------------------------------------------------------------------#
# Proportion of genome converted -----
prop_conv <- LOHrates_byClone_Rev %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name"))
prop_conv <- CategoriesFromID(prop_conv, id_pattern = "T_Lxx")
prop_conv_means <- prop_conv %>% 
  group_by(Tx_name, Tx_ID) %>% 
  summarize(f = median(f_Conv),
            mean_conv_rate = mean(per_bp_rate))


prop_test_WTvDrive <- prop_conv %>% 
  perm_test(cat_var = "Tx_name", cat_names = c("WT", "Drive"), 
            response_var = "f_Conv", test_stat = mean)
# 0.417

prop_test_WTvCas9 <- prop_conv %>% 
  perm_test(cat_var = "Tx_name", cat_names = c("WT", "Cas9"), 
            response_var = "f_Conv", test_stat = mean)
# 0.109

#------------------------------------------------------------------------------#
# Figure S3 Fraction of genome under LOH -----
prop_conv_plot <- prop_conv %>% ggplot() + 
  geom_histogram(aes(x = f_Conv*100, fill = Tx_name), center = 0, binwidth = 1) + 
  geom_vline(data = prop_conv_means, aes(xintercept = f*100), color = "white", linewidth = 1.25) +
  geom_vline(data = prop_conv_means, aes(xintercept = f*100), linewidth = 0.75) +
  scale_fill_manual(values = txPal) +
  scale_x_continuous(expand = c(0,0)) +
  xlab("% of genome under LOH") +
  ylab("Number of Clones") +
  facet_wrap(~Tx_ID, ncol = 1) +
  theme(text = element_text(size = 16),
        legend.position = "none",
        panel.grid.minor = element_blank(),
        strip.text = element_text(hjust = 0, size = 18))

prop_conv_plot

ggsave(file.path(figures_dir, "LOH_fConv_2025_06.pdf"), 
       plot = prop_conv_plot,
       device = "pdf",
       width = 7.5, height = 5, 
       units = "in")

## Permutation test of conversion rates -----
W_C_prop_perm <- prop_conv %>% 
  perm_test(df=., cat_var ="Tx_ID", cat_names = c("C", "W"), response_var = "f_Conv", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.1056

W_D_prop_perm <- prop_conv %>% 
  perm_test(df=., cat_var ="Tx_ID", cat_names = c("D", "W"), response_var = "f_Conv", 
            n_perms = 10000, .alpha = 0.01, alt_hyp = "two-tailed", test_stat = mean)
# 0.4214

prop_conv_Tx <- LOHrates_byHybrid_Rev %>%
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"),
         LOH_conv_rate = per_bp_mean, 
         LOH_conv_se = per_bp_se,
         LOH_conv_CIlo = LOH_conv_rate - 1.96 * LOH_conv_se,
         LOH_conv_CIup = LOH_conv_rate + 1.96 * LOH_conv_se) %>%
  arrange(Tx_name) %>%
  select(Tx_name, LOH_conv_rate, LOH_conv_se, LOH_conv_CIlo, LOH_conv_CIup)

## Bootstrap confidence intervals ------
LOH_CIs <- data.frame(NULL)
for(tx in Tx_ID_levels) {
  tx_n_LOH <- LOHcounts_in %>% filter(Tx_ID == tx) %>% pull(n_LOH_crct)
  tx_boot <- boot(tx_n_LOH, statistic = mean.fun, R = 10000)
  tx_boot_CI <- boot.ci(boot.out = tx_boot,
                        type = "basic")$basic[4:5]
  tx_CI <- data.frame(Tx_ID = tx, low95CI = tx_boot_CI[1], up95CI = tx_boot_CI[2])
  LOH_CIs <- rbind(LOH_CIs, tx_CI)
}

LOH_CIs$low95CI_rate <- LOH_CIs$low95CI / n_gens
LOH_CIs$up95CI_rate <- LOH_CIs$up95CI / n_gens

# n_clones_Tx <- BPrates_byClone_Rev %>% count(Tx)
n_clones_Tx_list <- setNames(as.list(n_clones_Tx$n), n_clones_Tx$Tx)

tx_LOHrate <- BPrates_byHybrid_Rev %>%
  mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name")) %>%
  arrange(Tx_ID) %>%
  # rowwise() %>%
  mutate(n_clones = unlist(n_clones_Tx_list[Tx]),
         total_LOH = n_LOH,
         total_LOH_corrected = round(n_LOH_crct),
         LOH_event_rate = signif(event_per_gnm_crct, 3),
         LOH_event_CIlo = signif(LOH_CIs$low95CI_rate, 3),
         LOH_event_CIup = signif(LOH_CIs$up95CI_rate, 3)) %>%
  select(Tx, Tx_ID, Tx_name, n_clones, total_LOH, total_LOH_corrected, 
         LOH_event_rate, LOH_event_CIlo, LOH_event_CIup) %>%
  arrange(Tx_ID)

tx_LOH_type <- BPrates_IvT_byHybrid_Rev %>%
  mutate(isTerm = ifelse(isTerm, "tLOH", "iLOH")) %>%
  select(Tx, isTerm, total = n_LOH_crct, BP_rate = event_per_gnm_crct) %>%
  pivot_wider(names_from = isTerm, values_from = c(total, BP_rate)) %>%
  mutate(total_iLOH = round(total_iLOH),
         total_tLOH = round(total_tLOH),
         f_iLOH = total_iLOH/(total_iLOH + total_tLOH),
         Tx_name = Recode_Tx_ID(Tx, "Tx_name")) %>%
  arrange(Tx_name)

tx_LOHrate_table <- merge(tx_LOHrate, tx_LOH_type[, -1], by = "Tx_name") %>%
  arrange(Tx_name) %>%
  select(-c(Tx)) %>%
  as.data.frame()

tx_LOHrate_table <- merge(tx_LOHrate_table, prop_conv_Tx, by = "Tx_name") %>%
  arrange(Tx_name)

LOH_rate_table_out <- htmlTable(tx_LOHrate_table)

save_kable(LOH_rate_table_out, file = paste0(outIntDir, "LOH_rate_table_2025_04.png"))

# Output table as .png
png(paste0(outIntDir, "LOH_rate_table.png"), 
    height = 50 * nrow(tx_LOHrate_table), width = 100 * ncol(tx_LOHrate_table))
grid.table(d = tx_LOHrate_table, theme = theme_minimal(), rows = NULL)
dev.off()

#------------------------------------------------------------------------------#
# Test whether LOH accumulation is from Poisson -----

# Poisson test for pooled data
nRuns_freq <- LOHcounts_in %>% count(n_LOH_crct)
complete_bins <- data.frame(n_LOH_crct = 0:max(nRuns_freq$n_LOH_crct))
nRuns_freq_complete <- merge(complete_bins, nRuns_freq, by = "n_LOH_crct", all.x = T) %>%
  mutate(n = replace_na(n, 0))
mean_nRuns <- mean(LOHcounts_in$n_LOH_crct)
pois_dist <- dpois(nRuns_freq_complete$n_LOH_crct, mean_nRuns)
resid <- 1 - sum(pois_dist)
resid_prop <- (pois_dist + resid/length(pois_dist)) * resid
pois_dist_crct <- pois_dist + resid_prop

chi_pois_test <- chisq.test(nRuns_freq_complete$n, p=pois_dist_crct)

nRuns_freq_complete %>%
  mutate(pois_dist_crct = pois_dist_crct) %>%
  ggplot() + 
  geom_col(aes(n_LOH_crct, n/sum(n))) +
  geom_line(aes(n_LOH_crct, pois_dist_crct), color="red") +
  geom_label(aes(x = 12, 
                 y = 0.18, 
                 label = paste0("X^2 p = ", signif(chi_pois_test$p.value, 3))), 
             label.size = 0)

#  Poisson test for Tx data
LOHcounts_in <- BPrates_byClone_Rev %>% mutate(Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"))
nRuns_freq_Tx <- LOHcounts_in %>% count(Tx_ID, n_LOH)
# colnames(nRuns_freq_Tx) <- c("Tx_ID", "value", "n_LOH")
complete_bins <- data.frame(n_LOH = 0:max(nRuns_freq_Tx$n_LOH))
nRuns_freq_Tx$Tx_ID <- factor(nRuns_freq_Tx$Tx_ID, levels = c("W", "C", "D"))
complete_bins <- nRuns_freq_Tx %>%
  group_by(Tx_ID) %>%
  summarize(max_cnt = max(n_LOH)) %>%
  group_by(Tx_ID) %>%
  reframe(data.frame(n_LOH = 0:(max_cnt + 1)))

nRuns_freq_Tx_complete <- merge(complete_bins, nRuns_freq_Tx, by = c("Tx_ID", "n_LOH"), all.x = T) %>%
  mutate(n = replace_na(n, 0)) %>% 
  group_by(Tx_ID) %>% 
  mutate(prop = n/sum(n))

# Generate Poisson dist for plotting 
pois_dist_tx_crct <- list()
for (t in 1:3) {
  # t = 1
  tx <- levels(nRuns_freq_Tx_complete$Tx_ID)[t]
  idx <- nRuns_freq_Tx_complete$Tx_ID == tx
  idx2 <- LOHcounts_in$Tx_ID == tx
  pois_dist_tx <- dpois(0:max(nRuns_freq_Tx_complete$n_LOH[idx]), 
                        mean(LOHcounts_in$n_LOH[idx2]), log = F)
  resid <- 1-sum(pois_dist_tx)
  resid_prop <- (pois_dist_tx+resid/length(pois_dist_tx))*resid
  pois_dist_tx_crct[[t]] <- pois_dist_tx + resid_prop
  names(pois_dist_tx_crct)[t] <- tx
}

nRuns_freq_Tx_complete <- nRuns_freq_Tx_complete %>%
  group_by(Tx_ID) %>%
  mutate(pois_d = unlist(pois_dist_tx_crct[Tx_ID[1]]))

# Estimate p-values for null hyp of equal variances by Tx ------
LOHcount_pois <- LOHcounts_in %>% 
  select(ID, n_LOH, Tx_ID) %>% 
  group_by(Tx_ID) %>% 
  mutate(pois = rpois(n = n(), lambda = mean(n_LOH)))

p_vals <- data.frame(NULL)
nTrials <- 1000
var_list <- list()
var_sample <- list()
p_vals <- data.frame(NULL)
for (t in 1:3) {
  tx <- levels(LOHcounts_in$Tx_ID)[t]
  idx2 <- LOHcounts_in$Tx_ID == tx
  var_sample[t] <- var(LOHcounts_in$n_LOH[idx2])
  var_pois <- c()
  for (r in 1:nTrials) {
    pois_sample <- rpois(length(LOHcounts_in$n_LOH[idx2]), 
                         mean(LOHcounts_in$n_LOH[idx2]))
    var_pois[r] <- var(pois_sample)
  }
  var_list[[t]] <- var_pois
  p_tx <- data.frame(Tx_ID = tx, 
                     p_var = signif(sum(var_list[[t]] > 
                                          var_sample[[t]])/nTrials, 3))
  p_vals <- rbind(p_vals, p_tx)
}

colnames(p_vals) <- c("Tx_ID", "p_var")
p_vals$varLabels <- c(paste0(ifelse(p_vals$p_var != 0,  "Var. P = ",  "Var. P < "), 
                             round(ifelse(p_vals$p_var != 0, p_vals$p_var, 1/nTrials), 3)))

Chi_pois_tx <- list()
for (t in 1:3) {
  # t=2
  tx <- levels(nRuns_freq_Tx_complete$Tx_ID)[t]
  idx <- nRuns_freq_Tx_complete$Tx_ID == tx
  idx2 <- LOHcounts_in$Tx_ID == tx
  tot_LOH <- sum(LOHcounts_in$n_LOH[idx2])
  pois_dist <- dpois(nRuns_freq_Tx_complete$n_LOH[idx], mean(LOHcounts_in$n_LOH[idx2]), log = F)
  resid <- 1-sum(pois_dist)
  resid_prop <- (pois_dist+resid/length(pois_dist))*resid
  pois_dist_crct <- pois_dist + resid_prop
  Chi_pois_tx[[t]] <- chisq.test(x=nRuns_freq_Tx_complete$n[idx], p=pois_dist_crct)
}

p_vals <- data.frame(Tx_ID = factor(Tx_ID_levels, levels = Tx_ID_levels))

p_vals$chi_p <- c(Chi_pois_tx[[1]]$p.value, 
                  Chi_pois_tx[[2]]$p.value, 
                  Chi_pois_tx[[3]]$p.value)

p_vals$chiLabels <- c(paste0(ifelse(p_vals$chi_p > 0.01,  "P = ",  "P < "), 
                             ifelse(p_vals$chi_p > 0.01, round(p_vals$chi_p, 3), 0.01)))

p_vals$chiLabels <- c("Mean = 7.0\nVar. = 10.8\nP = 0.0012", 
                      "Mean = 7.8\nVar. = 14.4\nP < 2.2E-16", 
                      "Mean = 6.6\nVar. = 7.0\nP = 0.78")

p_vals <- LOHcounts_in %>% 
  group_by(Tx_ID) %>% 
  summarize(m = mean(n_LOH), v = var(n_LOH)) %>%
  merge(p_vals, ., by = "Tx_ID")

#------------------------------------------------------------------------------#
# Figure S3 LOH counts from Poisson -----
LOHcount_isPois <- nRuns_freq_Tx_complete %>% 
  ungroup() %>%
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name")) %>%
  ggplot(aes(n_LOH)) + 
  geom_col(aes(y = prop, fill = Tx_name)) +
  geom_line(aes(y = pois_d), 
            color = "red3", linewidth = 0.5) +
  geom_point(aes(y = pois_d),
             color = "red3", size = 1) +
  geom_label(data = p_vals, x = 24, y = 0.12, label.size = 0,
             size = 4, label.padding = unit(0.5, "lines"), hjust = 0,
             aes(label = paste0(chiLabels))) +
  scale_fill_manual(values = txPal) +
  scale_x_continuous(expand = c(0.01, 0)) +
  xlab("Number of LOH events") + 
  ylab("Fraction of clones")  +
  facet_wrap(~Tx_ID, ncol = 1) +
  theme(text = element_text(size = 16),
        strip.text = element_text(hjust = 0, size = 18),
        legend.position = "none",
        panel.grid.minor = element_blank())

LOHcount_isPois

ggsave(file.path(figures_dir, "LOHcount_isPois_2025_06.pdf"), 
       plot = LOHcount_isPois,
       device = "pdf",
       width = 7.5, height = 5.5, 
       units = "in")

#------------------------------------------------------------------------------#
# Fraction of genome-wide iLOH and tLOH events -----
LOHcount_type_xTx <- LOHcounts_normalized_IvT_byHybrid_gd %>% 
  mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"),
         n_LOH_crct = round(n_LOH_crct)) %>%
  arrange(Tx_name, isTerm) %>%
  select(Tx_name, isTerm, n_LOH_crct) %>%
  pivot_wider(names_from = isTerm, names_prefix = "Term_", values_from = n_LOH_crct)

fisher.test(LOHcount_type_xTx[c(1, 3), 2:3])
fisher.test(LOHcount_type_xTx[c(1, 2), 2:3])

