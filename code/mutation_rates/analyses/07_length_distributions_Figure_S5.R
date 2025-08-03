
#------------------------------------------------------------------------------#
# Initialize -----
source(ini_script)

#------------------------------------------------------------------------------#
# Load in counts table -----
load(LOHbounds_crct_file)

#------------------------------------------------------------------------------#
# Histograms of event lengths after undetected correction -----
iLOH_median_lengths_Tx <- all_LOHbounds_crct %>%
  filter(!isTerm) %>%
  group_by(Tx_ID) %>%
  summarize(md = median(est_length),
            m = log10(md)) %>%
  mutate(Tx_ID = factor(Tx_ID, c("W", "C", "D")))

iLOH_length_hist_crct_plot <- p_detect_IvT_gd %>% 
  filter(!isTerm) %>%
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name")) %>%
  ggplot() + 
  geom_label(data = n_clones_Tx, aes(1, 90, label = Tx_ID),
             label.size = 0, size = 6) +
  geom_col(aes(x = mids, y = n_crct, fill = Tx_ID),
           # position = position_dodge(preserve = "single"),
           position = "identity", alpha = 1,
           color = "grey20") +
  geom_vline(data = iLOH_median_lengths_Tx, aes(xintercept = m),
             color = "white", linewidth = 2) +
  geom_vline(data = iLOH_median_lengths_Tx,
             aes(xintercept = m, color = Tx_ID),
             linewidth = 1) +
  scale_fill_manual(values = txPal) +
  scale_color_manual(values = txPal) +
  scale_x_continuous(name = "Length (base pairs)", breaks = seq(2, 6, 1), 
                     labels = function(x) scientific_10(10^x)) +
  labs(title = "iLOH events") +
  facet_wrap(~Tx_ID, ncol = 1, strip.position = "top") +
  theme(text = element_text(size = 16),
        plot.title.position = "plot",
        legend.position = "none",
        strip.text = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_blank())

iLOH_length_hist_crct_plot

tLOH_median_lengths_Tx <- all_LOHbounds_crct %>%
  filter(isTerm) %>%
  group_by(Tx_ID) %>%
  summarize(md = median(est_length),
            m = log10(md)) %>%
  mutate(Tx_ID = factor(Tx_ID, c("W", "C", "D")))

tLOH_length_hist_crct_plot <- p_detect_IvT_gd %>% 
  filter(isTerm) %>%
  mutate(Tx_name = Recode_Tx_ID(Tx_ID, "Tx_name")) %>%
  ggplot() + 
  geom_col(aes(x = mids, y = n_crct, fill = Tx_ID),
           position = "identity", alpha = 1,
           color = "grey20") +
  geom_col(aes(x = mids, y = n_crct),
           position = "identity", alpha = 0.2,
           color = "grey20", fill =  "white") +
  geom_vline(data = tLOH_median_lengths_Tx, aes(xintercept = m),
             color = "white", linewidth = 2) +
  geom_vline(data = tLOH_median_lengths_Tx,
             aes(xintercept = m, color = Tx_ID),
             linewidth = 1) +
  scale_fill_manual(values = txPal) +
  scale_color_manual(values = txPal) +
  scale_x_continuous(name = "Length (base pairs)", breaks = seq(2, 6, 1), 
                     labels = function(x) scientific_10(10^x)) +
  labs(title = "tLOH events") +
  facet_wrap(~Tx_ID, ncol = 1, strip.position = "top") +
  theme(text = element_text(size = 16),
        plot.title.position = "plot",
        legend.position = "none",
        strip.text = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_blank())

tLOH_length_hist_crct_plot

#------------------------------------------------------------------------------#
# Figure S5 iLOH and tLOH event length distributions -----
length_hist_plot <- (iLOH_length_hist_crct_plot | tLOH_length_hist_crct_plot) +
  plot_layout(axis_titles = "collect_x")
length_hist_plot

ggsave(file.path(figures_dir, "length_hist_crct_plot_combo.pdf"), 
       plot = length_hist_plot,
       device = "pdf",
       width = 8.5, height = 7, 
       units = "in")

