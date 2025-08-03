# Determine whether there is enrichement for the gRNA sequence in the genome
#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)
require(crisprScore)

#------------------------------------------------------------------------------#
# Load in counts table -----
load(LOHbounds_file)

#------------------------------------------------------------------------------#
# Required functions and parameters ####

get_offTarget_score <- function(seq_in, gRNA_seq_in = gRNA_seq, pam) {
  seq_upper <- toupper(paste0(seq_in, collapse = ""))
  gRNA_seq_upper <- toupper(gRNA_seq_in)
  PAM <- toupper(pam)
  offTarget_score <- getMITScores(seq_upper, gRNA_seq_upper, PAM)
  return(offTarget_score)
}
# getMITScores(toupper(gRNA_seq), toupper(paste0(c(gRNA_seq_split[3:10], gRNA_seq_split[9:20]), collapse = "")), "GGG")

###############################################################################
# Prepare reference and calculate nucleotide frequencies ####
# seq_in <- BY4742_seq
# seq_v_in <- BY4742_seq_v
# seq_in <- RM_seq
# seq_v_in <- RM_seq_v

nuc_counts <- lapply(seq_v_in, function(x) seqinr::count(x, wordsize = 1))
nuc_df <- data.frame(a = 0, c = 0, g = 0, t = 0)
for(chr in 1:(length(nuc_counts) - 1)) {
  nuc_df <- nuc_counts[[chr]] + nuc_df
}

nuc_freq_df <- t(nuc_df) %>% as.data.frame() %>% rownames_to_column()
names(nuc_freq_df) <- c("nuc", "count")
nuc_freq_df <- nuc_freq_df %>% mutate(freq = count/sum(count))

#------------------------------------------------------------------------------#
# Calculate gRNA similarity scores for reference sequence ####

pams <- list("ngg" = "gg", "nag" = "ag", "ngg_rev" = "cc", "nag_rev" = "ct")
for(ref in c("BY", "RM")) {
  genome_scores <- data.frame(NULL)
  for(chr in 1:16) {
    # chr <- 10
    chr_seq <- as.character(seq_in[chr])
    # str_locate(chr_seq, gRNA_seq)
    chr_seq_v <- seq_v_in[[chr]]
    chrom_pams <- lapply(pams, function(x) str_locate_all(chr_seq, x)[[1]][, 2])
    chrom_pams <- lapply(chrom_pams, function(x) x[x > 22 & x < (chrom_bounds_Ref$length[chr] - 22)])
    chrom_scores <- list()
    for(p in 1:2) {
      # p <- 1
      # str_locate_all returns the index of the end of the PAM, 
      # indicies for target sequence are 3bp and 22bp upstream
      pam <- paste0("a", pams[[p]])
      align_scores <- sapply(chrom_pams[[p]], function(x) get_offTarget_score(chr_seq_v[(x - 22):(x - 3)], 
                                                                              gRNA_seq, pam)$score)
      # align_scores <- sapply(chrom_pams[[p]], function(x) get_score(chr_seq_v[(x - 22):(x - 3)]))
      chrom_scores[[p]] <- align_scores
    }
    for(p in 3:4) {
      # p <- 3
      # str_locate_all returns the index of the end of the PAM in the 
      # forward direction, which is the first position of the rev comp PAM
      # indicies for rev comp target sequence are 1bp and 20bp downstream
      # also, the seq and gRNA must be reversed to index correctly in get_score()
      pam <- paste0("a", pams[[p - 2]])
      align_scores <- sapply(chrom_pams[[p]], function(x) get_offTarget_score(rev(comp(chr_seq_v[(x + 2):(x + 21)])), 
                                                                              gRNA_seq, pam)$score)
      # align_scores <- sapply(chrom_pams[[p]], 
      #                        function(x) get_score(rev(comp(chr_seq_v[(x + 2):(x + 21)])),
      #                                              gRNA_seq = gRNA_seq_comp_split))
      chrom_scores[[p]] <- align_scores
    }
    names(chrom_scores) <- names(pams)
    chrom_scores_df <- stack(chrom_scores)
    colnames(chrom_scores_df) <- c("score", "pam")
    chrom_scores_df$POS <- unlist(chrom_pams,  use.names = FALSE)
    chrom_scores_df$CHROM <- chrom_bounds_Ref$CHROM[chr]
    genome_scores <- rbind(genome_scores, chrom_scores_df)
    print(chr)
  }
  if(ref == "BY") {
    genome_scores_BY <- genome_scores %>% mutate(ref = "BY")
  } else {
    genome_scores_RM <- genome_scores %>% mutate(ref = "RM")
  }

}

genome_scores_all <- merge(genome_scores_BY %>% mutate(diff = POS - lag(POS)), 
                           genome_scores_RM %>% mutate(diff = POS - lag(POS)), 
                           by = c("CHROM", "diff", "pam"), 
                           suffixes = c("_BY", "_RM"), 
                           all = T)

genome_scores_all$score_RM[is.na(genome_scores_all$score_RM)] <-
  genome_scores_all$score_BY[is.na(genome_scores_all$score_RM)]
genome_scores_all$score_BY[is.na(genome_scores_all$score_BY)] <-
  genome_scores_all$score_RM[is.na(genome_scores_all$score_BY)]

genome_scores_all$score_max <- apply(genome_scores_all[, c("score_BY", "score_RM")], 
                                     MARGIN = 1, 
                                     function(x) max(x))

save(genome_scores_all, file = paste0(data_int_dir, "genome_scores_all.RData"))

genome_scores_all %>% ggplot() + geom_histogram(aes(x = score_BY))
genome_scores_all %>% ggplot() + geom_histogram(aes(x = score_RM))
genome_scores_all %>% ggplot() + geom_histogram(aes(x = score_max))

#------------------------------------------------------------------------------#
# Test whether the similarity score is higher at D hotspots ####

i_hs1 <- genome_scores_all$CHROM == "05" & 
  genome_scores_all$POS >= 180000 & 
  genome_scores_all$POS <= 271000
genome_scores_all$hs1 <- ifelse(i_hs1, "y", "n")
genome_scores_all$hs1 <- factor(genome_scores_all$hs1)

i_hs2 <- genome_scores_all$CHROM == "02" & 
  genome_scores_all$POS >= 325000 & 
  genome_scores_all$POS <= 365000
genome_scores_all$hs2 <- ifelse(i_hs2, "y", "n")
genome_scores_all$hs2 <- factor(genome_scores_all$hs2)

group_SW_hotspots <- function(x, gap = 100000) {
  # x <- PM_BPrate_SW %>% filter(pm > 5, Tx_ID == "D") %>% pull(start)
  d_x <- x - c(x[1], x[1:(length(x) - 1)])
  i_new <- c(0, which(d_x > gap), length(x))
  g <- 1
  group <- rep(0, length(x))
  for(i in 2:length(i_new)) {
    # i <- 8
    group[(i_new[i - 1]):i_new[i]] <- g
    g <- g + 1
  }
  return(group)
}

pm_hs_POSi <- PM_BPrate_SW %>% 
  filter(pm > 5, Tx_ID == "D") %>% 
  mutate(hs = group_SW_hotspots(start)) %>%
  group_by(hs) %>%
  summarize(hs_start = min(start), hs_end = max(end))

genome_scores_all$hs_PM <- "n"
for(i in 1:nrow(pm_hs_POSi)) {
  i_hs <- genome_scores_all$POSi > pm_hs_POSi$hs_start[i] &
    genome_scores_all$POSi < pm_hs_POSi$hs_end[i]
  genome_scores_all$hs_PM[i_hs] <- "y"
}

genome_scores_all %>% ggplot() + geom_histogram(aes(x = score_max)) + facet_grid(hs~., scales = "free_y")
genome_scores_all %>% filter(score_max < 0) %>% group_by(hs) %>% summarize(m = max(score_max, na.rm = T))

hs1_perm_mean <- perm_test(genome_scores_all, 
                           cat_var = "hs1", cat_names = c("n", "y"), 
                           response_var = "score_max", 
                           test_stat = mean)

hs1_perm_max <- perm_test(genome_scores_all, 
                          cat_var = "hs1", cat_names = c("n", "y"), 
                          response_var = "score_max", 
                          test_stat = max)

hs2_perm_mean <- perm_test(genome_scores_all, 
                           cat_var = "hs2", cat_names = c("n", "y"), 
                           response_var = "score_max", 
                           test_stat = mean)

hs2_perm_max <- perm_test(genome_scores_all, 
                          cat_var = "hs2", cat_names = c("n", "y"), 
                          response_var = "score_max", 
                          test_stat = max)

hs_PM_perm_mean <- perm_test(genome_scores_all, 
                           cat_var = "hs_PM", cat_names = c("n", "y"), 
                           response_var = "score_max", 
                           test_stat = mean, n_perms = 100)

hs_PM_perm_max <- perm_test(genome_scores_all, 
                          cat_var = "hs_PM", cat_names = c("n", "y"), 
                          response_var = "score_max", 
                          test_stat = max, n_perms = 100)

#------------------------------------------------------------------------------#
# Test whether there is a higher density of PAMs at C hotspots ####
# min_score_g <- -10
min_score_g <- genome_scores_all %>% arrange(desc(score)) %>% slice(round(nrow(genome_scores_all) * 0.05)) %>% pull(score_max)
genome_scores_all$CHROM <- factor(genome_scores$CHROM)
genome_scores_all$POSi <- genome_scores %>% ConvertPosIndicies(pos_col = "POS", index_out = "POSi")

pam_density_50kb <- genome_scores_all %>% 
  filter(score_max >= min_score_g) %>%
  filter(pam == "ngg") %>%
  mutate(p = 1) %>%
  SliderCalc(data_col = "p", index_col = "POSi", window_size = 50000, 
             slide_interval = 50000, chrom_win = T, summary_stat = sum, telo_exclude = 7500)

LOH_mid_SW <- all_LOHbounds_merge %>%
  mutate(bp = 1) %>%
  GetLOHcoordinates() %>%
  # filter(!cross_h_term) %>% 
  # mutate(POS = fract_dist) %>%
  mutate(POSi = est_mid) %>%
  SliderCalc(data_col = "bp", index_col = "POSi", 
             window_size = 50000, slide_interval = 50000,
             summary_stat = sum, factor_col = "Tx", chrom_win = T, telo_exclude = 7500)

LOH_mid_SW <- LOH_mid_SW %>% mutate(Tx_name = Recode_Tx_ID(Tx, "Tx_name"))

LOH_mid_SW$start_POS <- LOH_mid_SW %>% ConvertPosIndicies(pos_col = "start", index_out = "POS")
LOH_mid_SW$end_POS <- LOH_mid_SW %>% ConvertPosIndicies(pos_col = "end", index_out = "POS")
LOH_mid_SW$mid_POS <- round((LOH_mid_SW$start_POS + LOH_mid_SW$end_POS)/2)
LOH_mid_SW$length <- LOH_mid_SW$end - LOH_mid_SW$start + 1
LOH_mid_SW$per_clone <- OperateByFactorMatch(n_clones_Tx[, c("Tx_name", "n")], 
                                                   LOH_mid_SW[, c("Tx_name", "bp")],
                                                    .fun = function(x, y) y/x)
LOH_mid_SW <- LOH_mid_SW %>% 
  mutate(bp_rate = per_clone/length/n_gens,
         Tx_ID = Recode_Tx_ID(Tx, "Tx_ID"))

LOH_mid_SW_C <- LOH_mid_SW %>% 
  filter(Tx_ID == "C")

LOH_mid_SW_C <- merge(LOH_mid_SW_C, pam_density_50kb[, c("start", "p")], by = "start", all = T)

LOH_mid_SW_C %>% 
  # filter(CHROM == "07") %>%
  ggplot(aes(x = p, y = bp)) + 
  geom_jitter(aes(color = CHROM)) +
  geom_smooth(method = "lm") +
  scale_color_manual(values = lineagePal)


i_C_hs <- LOH_mid_SW_C$bp > 10
# i_C_hs <- LOH_mid_SW_C$pm > 5
LOH_mid_SW_C$hs_C <- ifelse(i_C_hs, "y", "n")

# i_C_hs <- LOH_mid_SW_C$CHROM != "09" & LOH_mid_SW_C$bp > 5
# LOH_mid_SW_C$hs_C <- ifelse(i_C_hs, "y", "n")

hs2_perm_mean <- perm_test(LOH_BPrate_SW_C, 
                           cat_var = "hs_C", cat_names = c("n", "y"), 
                           response_var = "p", 
                           test_stat = mean)

hs2_perm_max <- perm_test(LOH_BPrate_SW_C, 
                           cat_var = "hs_C", cat_names = c("n", "y"), 
                           response_var = "p", 
                           test_stat = max)

genome_scores_all$CHROM <- factor(genome_scores_all$CHROM)
genome_scores_all$POSi <- genome_scores_all %>% ConvertPosIndicies(pos_col = "POS", index_out = "POSi")

genome_scores_50kb <- genome_scores_all %>%
  filter(score >= min_score_g,
         score < 1) %>%
  SliderCalc(data_col = "score", index_col = "POSi", window_size = 50000, 
             slide_interval = 50000, chrom_win = T, summary_stat = max, telo_exclude = 7500)

genome_scores_50kb$start_POS <- genome_scores_50kb %>% ConvertPosIndicies(pos_col = "start", index_out = "POS", add_chroms = F)
# genome_scores_50kb <- cbind(genome_scores_50kb, start_POS = genome_scores_POS$POS, CHROM = genome_scores_POS$CHROM)
genome_scores_50kb$end_POS <- genome_scores_50kb %>% ConvertPosIndicies(pos_col = "end", index_out = "POS")

genome_scores_50kb <- genome_scores_50kb %>% mutate(mid_POS = round((start_POS + end_POS)/2))

LOH_rate_SW_wide <- LOH_mid_SW %>% 
  filter(Tx_name != "Cas9") %>% 
  mutate(mid_POSi = (start + end)/2) %>%
  select(c(Tx_name, mid_POSi, bp_rate)) %>% 
  pivot_wider(names_from = Tx_name, values_from = bp_rate) %>% 
  mutate(rel_rate = (Drive - WT)/(Drive + WT))

LOH_rate_SW_wide$score <- genome_scores_50kb$score_max
LOH_rate_SW_wide$target <- F
LOH_rate_SW_wide$target[LOH_rate_SW_wide$score == 1] <- T

LOH_rate_SW_wide %>% 
  filter(WT > 0 | Drive > 0) %>%
  ggplot(aes(x = WT, y = Drive, color = score_max)) + 
  geom_abline(color = "grey30") + 
  geom_jitter(width = 1E-10, height = 1E-10) +
  scale_color_gradient2(low = "grey70", mid = "skyblue", high = "red3", midpoint = 1E-5)

score_lm <- lm(rel_rate ~ score_max, data = LOH_rate_SW_wide %>% filter(!is.na(rel_rate), 
                                                                    !target,
                                                                    !is.infinite(score)))
summary(score_lm)
r_sq <- summary(score_lm)$adj.r.squared %>% round(., 4)
p_val <- summary(score_lm)$coefficients[2, 4]
lm_b <- score_lm$coefficients[1]
lm_m <- score_lm$coefficients[2]

segment_coord <- c(x = min(LOH_rate_SW_wide$score), 
                   xend = max(LOH_rate_SW_wide$score), 
                   y = min(LOH_rate_SW_wide$score) * lm_m + lm_b, 
                   yend = max(LOH_rate_SW_wide$score) * lm_m + lm_b)

lm_eqn <- function(lm_in){
  eq <- substitute(italic(y) == a + b * italic(x)*","~~italic(r)^2~"="~r2, 
                   list(a = format(unname(coef(lm_in)[1]), digits = 2),
                        b = format(unname(coef(lm_in)[2]), digits = 2),
                        r2 = format(summary(lm_in)$adj.r.squared, digits = 3, scientific = T)))
  as.character(as.expression(eq))
}

#------------------------------------------------------------------------------#
# Figure S8A similarity score and rate of LOH in drive above WT -----
LOHrate_vs_seqScore <- LOH_rate_SW_wide %>%
  filter(!is.na(rel_rate), 
         !target,
         !is.infinite(score)) %>%
  ggplot(aes(x = score, y = rel_rate)) +
  geom_point() +
  geom_smooth(method = "lm") +
  annotate(geom = "label", x = 0.001, y = 0.9, label = deparse(bquote(r^2==1.6%*%10^-6)),
           parse = T, label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0, size = 3) +
  annotate(geom = "label", x = 0.001, y = 0.75, label = paste0("P = ", round(0.985, 3)),
           label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0, size = 3) +
  scale_color_manual(values = c("black", "red3"), guide = NULL) +
  labs(x = "Max gRNA similarity score",
       y = "Normalized LOH event rate",
       title = "Drive strain") +
  theme(text = element_text(size = 13),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(color = "grey70"))

LOHrate_vs_seqScore

ggsave(file.path(outIntDir, "LOHrate_vs_seqScore_plot.pdf"), 
       plot = LOHrate_vs_seqScore,
       device = "pdf",
       width = 8.5, height = 6, 
       units = "in")

#------------------------------------------------------------------------------#
# Figure S8B PAM density vs Cas9 LOH rate above WT -----
LOH_BPrate_SW %>% 
  filter(Tx_name != "Drive") %>%
  select(c(Tx_name, CHROM, start, end, bp_rate)) %>% 
  pivot_wider(names_from = Tx_name, values_from = bp_rate) %>% 
  mutate(rel_rate = (Cas9 - WT)/(Cas9 + WT)) %>%  
  merge(., genome_pams_50k %>% filter(seq == "NGG") %>% select(-n_elements),
        by = c("CHROM", "start", "end")) %>%
  lm(rel_rate ~ PAM_rate, data = .) %>%
  summary()

LOH_BPrate_SW %>% 
  filter(Tx_name != "Cas9") %>%
  select(c(Tx_name, CHROM, start, end, bp_rate)) %>% 
  pivot_wider(names_from = Tx_name, values_from = bp_rate) %>% 
  mutate(rel_rate = (Drive - WT)/(Drive + WT)) %>%  
  merge(., genome_pams_50k %>% filter(seq == "NGG") %>% select(-n_elements),
        by = c("CHROM", "start", "end")) %>%
  lm(rel_rate ~ p, data = .) %>%
  summary()

BPrate_vs_PAM_Cas9_plot <- LOH_BPrate_SW %>% 
  filter(Tx_name != "Drive") %>%
  select(c(Tx_name, CHROM, start, end, bp_rate)) %>% 
  pivot_wider(names_from = Tx_name, values_from = bp_rate) %>% 
  mutate(rel_rate = (Cas9 - WT)/(Cas9 + WT)) %>%  
  merge(., genome_pams_50k %>% filter(seq == "NGG") %>% select(-n_elements),
      by = c("CHROM", "start", "end")) %>%
  ggplot(aes(PAM_rate, rel_rate)) +
  annotate(geom = "label", x = 0.071, y = 0.9, label = deparse(bquote(r^2==-9.4%*%10^-4)),
           parse = T, label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0, size = 3) +
  annotate(geom = "label", x = 0.071, y = 0.725, label = paste0("P = ", round(0.933, 3)),
           label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0, size = 3) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm") +
  labs(x = bquote("PAM density ("*bp^-1*")"),
       y = "Normalized LOH event rate",
       title = "Cas9 strain") +
  theme(text = element_text(size = 13),
        plot.title.position = "plot",
        panel.background = element_rect(color = "grey70"))

BPrate_vs_PAM_Cas9_plot

#------------------------------------------------------------------------------#
# Figure S8C PAM density vs Drive LOH rate above WT -----
BPrate_vs_PAM_Drive_plot <- LOH_BPrate_SW %>% 
  filter(Tx_name != "Cas9") %>%
  select(c(Tx_name, CHROM, start, end, bp_rate)) %>% 
  pivot_wider(names_from = Tx_name, values_from = bp_rate) %>% 
  mutate(rel_rate = (Drive - WT)/(Drive + WT)) %>%  
  merge(., genome_pams_50k %>% filter(seq == "NGG") %>% select(-n_elements),
        by = c("CHROM", "start", "end")) %>%
  ggplot(aes(PAM_rate, rel_rate)) +
  annotate(geom = "label", x = 0.071, y = 0.9, label = deparse(bquote(r^2==-6.2%*%10^-4)),
           parse = T, label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0, size = 3) +
  annotate(geom = "label", x = 0.071, y = 0.725, label = paste0("P = ", round(0.559, 3)),
           label.size = 0, label.padding = unit(0.5, "lines"), hjust = 0, size = 3) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm") +
  labs(x = bquote("PAM density ("*bp^-1*")"),
       y = "Normalized LOH event rate",
       title = "Drive strain") +
  theme(text = element_text(size = 13),
        plot.title.position = "plot",
        panel.background = element_rect(color = "grey70"))

BPrate_vs_PAM_Drive_plot

#------------------------------------------------------------------------------#
# Figure S8 -----
BPrates_vs_PAM_gRNA_plot_combo <- (LOHrate_vs_seqScore + BPrate_vs_PAM_Cas9_plot + 
  BPrate_vs_PAM_Drive_plot) +
  plot_layout(ncol = 3, axes = "collect_y")

ggsave(file.path(outIntDir, "BPrates_vs_PAM_gRNA_plot_combo.pdf"), 
       plot = BPrates_vs_PAM_gRNA_plot_combo,
       device = "pdf",
       width = 8.5, height = 5, 
       units = "in")

