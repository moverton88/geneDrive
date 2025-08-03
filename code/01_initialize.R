#------------------------------------------------------------------------------#
# The 01_initialize.R file loads all of the required packages, directories and
# filenames for detecting and analyzing LOH events from a single experiment
# This template file should be edited to indicate the base directory
# and parameters of the experiment, including project and hybrid identities
# number of generations, ect.

# Each script in the LOH_event_analyses directory will source this file for 
# a given experiment. For the 01_initialize.R script to operate, three variables 
# must be set in a session
#------------------------------------------------------------------------------#
# Inputs required ------
## base_dir -----
# The path to the LOH_methods directory
## proj_id -----
# The name of the experiment. The paper first author (+ Line ID)
## ref_type
# The reference used during genotyping, one of type, P1, P2, dual, or dualFilt

#------------------------------------------------------------------------------#
# Load required packages -----
# Packages are ordered such that required functions mask duplicates from other 
# packages
require(boot)
require(patchwork)
require(htmlTable)
require(kableExtra)
require(magick)
require(reshape2)
require(IRanges)
require(seqinr)
require(plyr)
require(pammtools)
require(slider)
require(cowplot)
require(RColorBrewer)
require(ggrepel)
require(coin)
require(ggpubr)
require(DescTools)
require(lsr)
require(rcompanion)
require(permute)
require(gridExtra)
require(bedr)
require(effsize)
require(foreach)
require(twosamples)
require(scales)
require(gt)
require(tidyverse)

#------------------------------------------------------------------------------#
# Set experiment parameters -----
# Set 'ref_type' according to the genotyping pipeline and reference(s) used
ref_type <- "dualFilt"

## Project IDs -----
proj_id <-  "geneDrive"

## Number of generations -----
n_gens <- 800

## Hybrid parents -----
P1 <- "BY"
P2 <- "RM"

## MA line ID -----
Line <- "all"
tag <- ""

# Input into function CategoriesFromID 
# to split clone IDs into Tx, Line, and Rep columns
ID_pattern <- "T_Lxx"
line_incl_tx <- T

## Names of ancestral clones ----
anc_ID <- c(paste0("N_", LETTERS[1:8], "00"), 
            paste0("H_", LETTERS[1:8], "00"),
            paste0("F_", LETTERS[1:7], "00"))

## Excluded clone and line IDs -----
triploid_Lines <- c("F_B", "F_E")
no_Anc <- c("H_F", "H_H", "N_F", "N_H", "F_D")
contaminated <- c("N_B08", "N_B12", "N_D08", "N_D10", "N_E09", "N_E10",
                  "N_G03", "H_D05", "H_E03", "H_G05", "H_G07")

bad_seq <- c("N_A01", "N_B01", "N_B02", "N_B09", "N_B10",
              "N_C03", "N_G11", "N_G12", "H_B12", "H_D11", "H_D12")

# n_clones_Tx <- data.frame(Tx = c("N", "H", "F"), 
#                           Tx_ID = c("W", "C", "D"),
#                           n = c(79, 83, 67))

## HCHB markers -----
filter_HCHBs <- F # Do not need to process HCHBs since already identified
# From LOH_methods analysis
HCHB_POSi_range <- c(7348682, 7348711)

## Analysis parameters -----
# Minimum number of sites in a clone successfully genotyped
# Removes low-coverage clones in 02_prep_LOH_SNPs.R
min_genotypedSites_perClone <- 0

# Filter to high-confidence variant sites with QUAL filter
qual_thrsh <- 1000

# Number of heterozygous calls in end-point clones to form consensus
# Used for identifying het markers
marker_consens <- 3
het_consensus <- 6
hom_consensus <- 6

# Minimum number of valid sites in a clone to be included
min_sites <- 1

# Whether to save images of figures
save_figures <- T

y_m <- Today() %>% 
  {str_split(., "-")[[1]][1:2]} %>% paste(., collapse = "_") %>%
  paste0("_", .)

#------------------------------------------------------------------------------#
# Define options and aesthetics -----
options(scipen = 3, max.print = 100)

theme_set(theme_minimal() + 
            theme(plot.background = element_rect(fill = "white", colour = NA)))

lineagePal <- c("#3C3C3C", "#E69F00", "#56B4E9", "#009C71", 
                "#F0E442", "#0057B2", "#D52000", "#CC79A7",
                "#D4B382", "#823DAF", "#0C5A5F", "#8EEC9F")

txPal <- c("#444444", "#BAD600", "#40B0A6")
# allelePal <- c("orange2", "grey20", "blue3")
allelePal <- c("#FFBB37", "grey30", "#00C0EE")
allelePal_gradient <- c("#10B0EE", "#00C0EE", 
                        "grey80", "#FFBB37", "#F3A000")

GT_levels <- c("0/0", "0/1", "1/1")

#------------------------------------------------------------------------------#
# Set directory paths -----

## Base directories -----
# !!! Must set base_dir to the path to geneDrive/ -----
base_dir <- "./"
codeDir <- paste0(base_dir, "code/mutation_rates/")
analyses_dir <- paste0(codeDir, "analyses/")
functions_dir <- paste0(codeDir, "functions/")
proj_dir <- base_dir
## Project directories -----
data_dir <- paste0(proj_dir, "data/")
data_int_dir <- paste0(data_dir, "int/") # Intermediate data directory

## Parental data directories -----
pSeq_dir <- paste0(proj_dir, "references/final/")
P1xP2_dir <- paste0(proj_dir, "references/construction/variants/")

## Output directories -----
out_dir <- paste0(proj_dir,"results/")
figures_dir <- paste0(out_dir, "figures/")

## Functions directories -----
fun_import <- paste0(functions_dir,"import_functions.R")
fun_analysis <- paste0(functions_dir,"analysis_functions.R")
fun_analysis_gd <- paste0(functions_dir,"analysis_functions_gd.R")

#------------------------------------------------------------------------------#
# Load import and analyses functions -----
source(fun_import)
source(fun_analysis)
source(fun_analysis_gd)

#------------------------------------------------------------------------------#
# File names for loading objects -----
## Parental chain files and vcf files -----
# P2xP1_file <- paste0(pSeq_dir, glue("{P2}/{P2}x{P1}.vcf"))
P1_chainFile <- paste0(pSeq_dir, glue("{P1}/{P1}xS288C.chain"))
P2_chainFile <- paste0(pSeq_dir, glue("{P2}/{P2}xS288C.chain"))

P1xS288C_SNPs_file <- paste0(P1xP2_dir, glue("{P1}xS288C.vcf"))
P2xS288C_SNPs_file <- paste0(P1xP2_dir, glue("{P2}xS288C.vcf"))

## Single and dual-reference callsets -----
dual_ref_callset <- paste0(data_int_dir, glue("{Line}_{P1}x{P2}_hetFilter_SNPs.RData"))

## Intermediate data files -----
### chrom_bounds_Ref -----
chrom_bounds_Ref_file <- paste0(data_int_dir, glue("chrom_bounds_Ref.RData"))

### Genotypes for LOH detection -----
LOH_SNPs_file <- paste0(data_int_dir, glue("{proj_id}_LOH_SNPs_{Line}_{ref_type}.RData"))

markers_file <- gsub("LOH_SNPs", "SNP_markers", LOH_SNPs_file)

LOHbounds_file <- paste0(data_int_dir, Line, "_LOHbounds_", ref_type, ".RData")
LOHbounds_Rev_file <- LOHbounds_file

LOHcounts_normalized_file <- paste0(data_dir, "int/", glue("{proj_id}_LOHcounts_normalized.RData"))
LOHcounts_normalized_perClone_file <- paste0(data_dir, "int/", glue("{proj_id}_LOHcounts_normalized_perClone.RData"))

BPrates_byClone_Rev_file <- paste0(data_int_dir, glue("BPrates_byClone_Rev.RData"))
BPrates_byHybrid_Rev_file <- paste0(data_int_dir, glue("BPrates_byHybrid_Rev.RData"))

LOHrates_byClone_Rev_file <- paste0(data_int_dir, glue("LOHrates_byClone_Rev.RData"))
LOHrates_byHybrid_Rev_file <- paste0(data_int_dir, glue("LOHrates_byHybrid_Rev.RData"))

BPrates_IvT_byClone_Rev_file <- paste0(data_int_dir, glue("BPrates_IvT_byClone_Rev.RData"))
BPrates_IvT_byHybrid_Rev_file <- paste0(data_int_dir, glue("BPrates_IvT_byHybrid_Rev.RData"))

LOHrates_IvT_byClone_Rev_file <- paste0(data_int_dir, glue("LOHrates_IvT_byClone_Rev.RData"))
LOHrates_IvT_byHybrid_Rev_file <- paste0(data_int_dir, glue("LOHrates_IvT_byHybrid_Rev.RData"))

LOHlengths_crct_hist_Rev_file <- paste0(data_int_dir, glue("LOHlengths_crct_hist_Rev.RData"))

LOHlengths_crct_IvT_hist_Rev_file <- paste0(data_int_dir, glue("LOHlengths_crct_IvT_hist_Rev.RData"))

denovo_SNPs_file <- paste0(data_int_dir, glue("denovo_SNPs.RData"))
SNMs_final_counts_file <- paste0(data_int_dir, glue("SNMs_final_counts.RData"))
SNMs_final_set_file <- paste0(dataIntDir, "SNMs_final_set.RData")

#------------------------------------------------------------------------------#
# Chromosome indexing objects ------

# Create liftover file for each parent -----
P1toRef_chain_list <- ChainToDFlist(P1_chainFile)
P2toRef_chain_list <- ChainToDFlist(P2_chainFile)

P1toRef_chain_df <- P1toRef_chain_list$chain
P2toRef_chain_df <- P2toRef_chain_list$chain

chrom_bounds_Ref <- P1toRef_chain_list$Ref_chrom
chrom_bounds_P1 <- P1toRef_chain_list$Qry_chrom
chrom_bounds_P2 <- P2toRef_chain_list$Qry_chrom

# Yeast genome parameters -----
centrom_POS <- c(151515, 238255, 114435, 449760,
                 152040, 148560, 496985, 105650,
                 355680, 436375, 440195, 150895,
                 268085, 628810, 326650, 556010)

centrom_POSi <- centrom_POS + chrom_bounds_Ref$start - 1

telo_length <- 7500
repeats_length <- 1534809 # Sum of regions excluded with RepeatMasker


centrom_df <- data.frame(CHROM = factor(str_pad(1:16, width = 2, pad = "0")), 
                         POS = centrom_POS, POSi = centrom_POSi)

centrom_df$rom_CHROM <- as.character(as.roman(1:16)[as.numeric(centrom_df$CHROM)])

chrom_arms <- data.frame(CHROM = centrom_df$CHROM,
                         rom_CHROM = factor(centrom_df$rom_CHROM, levels = centrom_df$rom_CHROM),
                         arm_1_cent = -centrom_POS,
                         arm_2_cent = chrom_bounds_Ref$length - centrom_POS)

g_length <- sum(chrom_bounds_Ref$length)
g_length_eff <- g_length - 32 * telo_length - repeats_length


BY_ref_fn <- paste0(pSeq_dir, "S288C/S288C_R64_refseq.fasta")
BY_seq <- read.fasta(BY_ref_fn, as.string = T)
BY_seq_v <- read.fasta(BY_ref_fn, as.string = F)

BY4742_ref_fn <- paste0(pSeq_dir, "BY/BY4742_refseq.fasta")
BY4742_seq <- read.fasta(BY4742_ref_fn, as.string = T)
BY4742_seq_v <- read.fasta(BY4742_ref_fn, as.string = F)

RM_ref_fn <- paste0(base_dir, "RM/RM_refseq.fasta")
RM_seq <- read.fasta(RM_ref_fn, as.string = T)
RM_seq_v <- read.fasta(RM_ref_fn, as.string = F)

gRNA_seq <- "acttgaagattctttagtgt"
gRNA_seq_split <- unlist(strsplit(gRNA_seq, split = ""))
gRNA_seq_comp_split <- rev(comp(gRNA_seq_split))
gRNA_seq_comp <- paste(gRNA_seq_comp_split, collapse = '')
target_POS <- list("start" = 565935, "end" = 565954)

