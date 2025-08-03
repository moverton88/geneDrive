
# Required packages -----
require(dplyr)
require(permute)
require(pammtools)

# Functions -----
se <- function(x, ...) {
  # Calculates standard error of the mean
  sqrt(var(x[!is.na(x)], ...)/length(x[!is.na(x)]))
}

mean.fun <- function(d, idx) {
  # Calculates the mean of d[idx] after removing NA values
  mean((d[idx]), na.rm = T)
}

scientific_10 <- function(x, digit = F) {
  # Formats numbers into scientific format, generally for axis text in ggplot calls
  if(is.numeric(digit)) {
    parse(text = ifelse(x == 0, 
                        "0", 
                        gsub("e\\+*", 
                             "%*%10^", 
                             scales::label_scientific(digits = digit, trim = F)(x))))
  } else if(digit) {
    parse(text = gsub("e\\+*", 
                      "%*%10^",
                      scales::label_scientific(digits = 2, trim = F)(x)))
  } else if(!digit) {
    parse(text = gsub("1e\\+*", 
                      "10^", 
                      scales::label_scientific(digits = 0)(x)))
  } else {
    "digit must be logical or numeric"
  }
}

LabelHybridIDs <- function(x) {
  lbl <- paste0(gsub(" ", "\n", x$hybrid), "\n(", x$proj_line, ")")
  return(lbl)
}

lmPlotLabels <- function(lm_summary, terms = 1:2) {
  # Creates plot labels from a lm() %>% summary() object
  # with indies of parameters starting with 1 = intercept
  # Currently only accommodates 2 parameter models (intercept and slope)
  if(length(terms > 2)) {
    return("Function can only handle up to 2 parameters")
  } else {
    lm_Rsq <- round(lm_summary$adj.r.squared, 3)
    lm_F <- lm_summary$fstatistic
    lm_Rsq_p <- as.numeric(signif(pf(lm_F[1], lm_F[2], lm_F[3], lower.tail = F), 2))
    lm_coeffs <- as.numeric(signif(lm_summary$coefficients[terms, "Estimate"], 3))
    
    label_out <- list(Rsq = as.character(deparse(bquote(R^2 == .(lm_Rsq)))),
                      Rsq_p = as.character(paste0("p == ", scientific_10(lm_Rsq_p, 2))),
                      expression = as.character(deparse(bquote(y == .(lm_coeffs[1]) + .(lm_coeffs[2])*x))))
    
    return(label_out)
  }
}

OperateByFactorMatch <- function(op_pair, trgt_pair, .fun) {
  # Each input is a pair of columns to operate over, with the first of 
  # each pair the levels and the second the operator and operand. 
  # .fun is a function of the form function(x, y) {x + y}
  
  # op_pair <- p_detect_B %>% select(bin, p_detect)
  # trgt_pair <- all_LOHbounds_merge_B %>% ungroup() %>% select(bin, p_detect)
  op_pair <- as.data.frame(op_pair)
  trgt_pair <- as.data.frame(trgt_pair)
  if(is.numeric(op_pair[, 1])) {
    op_pair[, 1] <- round(op_pair[, 1], 12)
    op_levels <- op_pair[, 1] %>% sort()
  } else {
    op_levels <- levels(op_pair[, 1])
  }
  if(is.numeric(trgt_pair[, 1])) {
    trgt_pair[, 1] <- round(trgt_pair[, 1], 12)
    trgt_levels <- unique(trgt_pair[, 1])
  } else {
    trgt_levels <- levels(trgt_pair[, 1])
  }
  trgt_pair$rn <- 1:nrow(trgt_pair)
  trgt_names <- colnames(trgt_pair)
  if(sum(trgt_levels %in% op_levels) == length(trgt_levels)) {
    # if(all(op_levels %in% trgt_levels)) {
      if(!is.numeric(op_pair[, 1]) & !is.numeric(trgt_pair[, 1])) {
      op_pair[, 1] <- factor(op_pair[, 1], trgt_levels)
      }
      trgt_out <- data.frame(NULL)
      for(lvl in trgt_levels) {
        # lvl <- trgt_levels[1]
        trgt_sub_in <- trgt_pair[trgt_pair[, 1] == lvl, 2:3]
        op_sub <- op_pair[op_pair[1] == lvl, 2]
        # .fun <- function(x, y) {x + y}
        trgt_sub_out <- .fun(op_sub, trgt_sub_in[, 1])
        trgt_sub_out <- data.frame(value = trgt_sub_out, trgt_sub_in[2])
        trgt_out <- rbind(trgt_out, trgt_sub_out)
      }
      trgt_out <- trgt_out[order(trgt_out[, 2]), 1]
      return(trgt_out)
    # } else {
    #   print("factor levels do not match")
    # }
  } else {
    print("factor levels are different lengths")
  }
}

CategoriesFromID <- function(df_in, id_pattern = "T_LLL_xx", line_incl_tx = F) {
  # requires variable "ID" in dataframe with the format that matches id_pattern
  # in which T represents the treatment Tx, L is the Line, 
  # and xx is the replicate Rep
  # Returns the same dataframe with Tx, Line, and Rep columns added
  
  # df_in <- all_SNPs_merge_byPOS %>% head()
  # id_pattern = "LLL_xx"
  
  pat_split <- strsplit(id_pattern, "")[[1]]
  pat_tx <- grep( "T", pat_split)
  pat_line <- grep( "L", pat_split) %>% range()
  pat_line[1] <- ifelse(line_incl_tx, pat_tx[1], pat_line[1])
  pat_rep <- grep( "x", pat_split) %>% range()
  # df_in$ID
  
  if(length(pat_tx) > 0) {
    pat_tx <- grep( "T", pat_split) %>% range()
    df_in$Tx <- factor(substr(df_in$ID, 1, 1))
    # df_in$Tx_ID <- RecodeTxID(df_in$Tx, tx_type = "Tx")
    # df_in$Tx_name <- RecodeTx(df_in$Tx)
    df_in$Line <- factor(substr(df_in$ID, pat_line[1], pat_line[2]))
    df_in$Rep <- factor(substr(df_in$ID, pat_rep[1], pat_rep[2]))

  } else {
    df_in$Line <- factor(substr(df_in$ID, pat_line[1], pat_line[2]))
    df_in$Rep <- factor(substr(df_in$ID, pat_rep[1], pat_rep[2]))
  }
  
  return(df_in)
}

BHcorrection <- function(p_df, p_col = "pVal", FDR = 0.05) {
  # Calculates significance threshold using Benjamini-Hochberg
  # multiple testing correction procedure with false-discovery rate 'FDR'
  
  # p_df <- hom_sites_mean_Alt_DP
  # p_col <- "Chi_p"
  rownames(p_df) <- NULL
  p_df$i_original <- 1:nrow(p_df)
  p_df_order <- p_df %>% arrange(across(contains(p_col)))
  n_tests <- nrow(p_df_order)
  p_df_order$i <- 1:n_tests
  p_df_order$p_crit_BH <- FDR * (p_df_order$i/n_tests)
  # p_df_order$p_adj <- p_df_order[, p_col] * n_tests / p_df_order$i
  iCritical <- p_df_order[, p_col] < p_df_order$p_crit_BH
  p_df_order$rejectNull_BH <- F
  if(sum(iCritical) > 0) {
    critical_row <- max(as.numeric(rownames(p_df_order[iCritical, ])))
    p_df_order$rejectNull_BH[1:critical_row] <- T
  }
  p_df_out <- p_df_order %>% arrange(i_original) %>% select(!c(i_original, i))
  return(p_df_out)
}

BoundsFromLengths <- function(lengths) {
  # Returns a dataframe of chromosome boundaries from a vector of their lengths
  # lengths <- chrom_lengths_P1$length
  chr_start <- c(1, cumsum(lengths[1:(length(lengths) - 1)]) + 1)
  chr_end <- cumsum(lengths)
  
  chr_bound <- data.frame(CHROM = factor(str_pad(1:length(lengths), width = 2, pad = "0")), 
                          start = as.numeric(chr_start), 
                          end = as.numeric(chr_end))
  return(chr_bound)
}

GetChromDF <- function(chrom_lengths) {
  # chrom_lengths <- chrom_lengths_Ref
  n_chroms <- nrow(chrom_lengths)
  roman_chr <- factor(as.character(as.roman(1:n_chroms)), 
                      levels = as.character(as.roman(1:n_chroms)))
  chrom_IDs <- data.frame(CHROM = factor(str_pad(1:n_chroms, 2, pad = "0")), 
                          rom_CHROM = roman_chr)
  chrom_lengths <- cbind(chrom_IDs, select(chrom_lengths, -CHROM))
  
  # chrom_indcs <- cumsum(chrom_lengths$length)
  
  chr_start <- cumsum(c(1, chrom_lengths$length[1:(n_chroms - 1)]))
  chr_end <- cumsum(chrom_lengths$length)
  
  chr_bound <- data.frame(start = chr_start, 
                          end = chr_end)
  
  # chrom_bounds <- BoundsFromLengths(chrom_lengths$length)
  # chrom_bounds <- cbind(chrom_lengths, chrom_bounds[c("start", "end")])
  chrom_bounds <- cbind(chrom_lengths, chr_bound)
  return(chrom_bounds)
}

ChainToDFlist <- function(chain_file, n_chrs = 16)  {
  ###########################################################################
  # A chain file is composed of a series of sections, one for each contig or 
  # chromosome. Within each section, there are three columns:
  # 1) block length, 
  # 2) difference between end of this block and start of next block in the 
  # reference sequence, 
  # 3) difference between end of this bloc and beginning of next query block
  # This function reads in the chain file and converts it to a data.frame 
  # capable of converting the position coordinates of the query vcf back to 
  # that of the coordinates of the Type reference sequence.
  # It also creates data.frames of the chromosome lengths
  
  # chain_file <- P1_chainFile
  chain_table <- readLines(chain_file) # read in chain file
  chain_table <- gsub(pattern = "\"", replacement = "", x = chain_table) # remove spurious "\" characters
  chain_table <- chain_table[!chain_table == ""] # remove new lines at end of each section
  chr_idx <- grep("chain", chain_table) # index section headers
  if(length(chr_idx) > n_chrs) {
    # remove extra chromosomes if present
    last_idx <- chr_idx[(n_chrs + 1)]
    chain_table <- chain_table[1:(last_idx - 1)]
    chr_idx <- chr_idx[1:n_chrs]
  } 
  end_idx <- length(chain_table)
  value_idx <- data.frame(from = chr_idx + 1, 
                          to = c(chr_idx[2:length(chr_idx)] - 1, end_idx)) # dataframe of section blocks
  chr_headers <- chain_table[chr_idx] # get section headers
  chr_info <- str_split(chr_headers, " ", simplify = T) %>% as.data.frame() # turn headers into dataframe
  col_names <- c("CHROM", "length", "strand", "start", "end") # rename dataframe colnames
  colnames(chr_info) <- c("null", "score", paste0("Ref_", col_names), paste0("Qry_", col_names), "ID")
  num_cols <- c(paste0("Ref_", col_names[c(2, 4:5)]), paste0("Qry_", col_names[c(2, 4:5)]))
  chr_info[, num_cols] <- sapply(chr_info[, num_cols], as.numeric)
  chrom_names <- str_pad(1:nrow(chr_info), width = 2, side = "left", pad = "0") # get chromosome names
  
  Ref_chrom_starts <- cumsum(c(1, chr_info$Ref_length[1:(nrow(chr_info) - 1)]))
  Qry_chrom_starts <- cumsum(c(1, chr_info$Qry_length[1:(nrow(chr_info) - 1)]))
  
  chain_df <- data.frame(NULL)
  for (ch in 1:nrow(chr_info)) {
    # ch = 1
    # subName <- chain_table[chr_idx[ch]]
    sub_chain <- chain_table[value_idx$from[ch]:value_idx$to[ch]]
    sub_df <- data.frame(sapply(ColSplit(sub_chain, " ", c("block", "Ref_diff", "Qry_diff")), as.numeric))
    sub_df[is.na(sub_df)] <- 0
    sub_df$cs_block <- cumsum(sub_df$block)
    sub_df$cs_Ref_diff <- cumsum(sub_df$Qry_diff) - cumsum(sub_df$Ref_diff)
    sub_df$cs_Qry_diff <- cumsum(sub_df$Ref_diff) - cumsum(sub_df$Qry_diff)
    sub_df$Ref_POS <- sub_df$cs_block + cumsum(sub_df$Ref_diff) + 1 # cs_block is 0 indexed, so add 1 for position
    sub_df$Qry_POS <- sub_df$cs_block + cumsum(sub_df$Qry_diff) + 1
    # sub_df$Ref_POS[1] <- sub_df$cs_block[1] + 1
    # sub_df$Qry_POS[1] <- sub_df$cs_block[1] + 1
    sub_df[1, c("Ref_POS", "Qry_POS")] <- sub_df$cs_block[1] + 1
    sub_df$Ref_POSi <- sub_df$Ref_POS + Ref_chrom_starts[ch] - 1 # chrom_starts is 1 indexed, so -1 to add intervening chroms
    sub_df$Qry_POSi <- sub_df$Qry_POS + Qry_chrom_starts[ch] - 1
    sub_df$CHROM <- chrom_names[ch]
    chain_df <- rbind(chain_df, sub_df)
  }
  chain_df$CHROM <- factor(chain_df$CHROM)
  
  chrom_info_Ref <- chr_info %>% 
    select(Ref_CHROM, Ref_length) %>% 
    dplyr::rename(CHROM_acc = Ref_CHROM, length = Ref_length) %>%
    mutate(CHROM = str_pad(1:nrow(chr_info), width = 2, pad = "0")) %>% 
    GetChromDF()
  
  chrom_info_Qry <- chr_info %>% 
    select(Qry_CHROM, Qry_length) %>% 
    dplyr::rename(CHROM_acc = Qry_CHROM, length = Qry_length) %>%
    mutate(CHROM = str_pad(1:nrow(chr_info), width = 2, pad = "0")) %>% 
    GetChromDF()
  
  chain_list <- list(chain = chain_df, Ref_chrom = chrom_info_Ref, Qry_chrom = chrom_info_Qry)
  
  return(chain_list)
}

SwapCrossedAlleles <- function(SNP_df, annotated_POSi = NULL, to_match = "P1call",
                               to_swap = "P2call") {
  # We expect crossed alleles at sites that differ between the two parental sequences.
  # This may be the same set of sites as is present in a vcf of variants between the 
  # two reference sequences
  # We can also simply swap alleles for parental variants present in the empirical data
  
  # SNP_df <- SNPs_merge_RM %>% filter(ID == "F_A00") %>%
  #   merge(., P2xS288C_SNPs %>% select(c(1:5, 7:9)), by = c("CHROM", "POS", "POSi"), suffixes = c("_P2call", "_P1call"), all.x = T) %>%
  #   mutate(GT_P1call = "0/1")
  # annotated_POSi <- P2xS288C_SNPs$POSi
  
  # Index columns to match and to swap by searching for keywords
  cnm <- colnames(SNP_df)
  
  # Columns referring to each parental reference
  i_match <- grep(to_match, cnm)
  i_swap <- grep(to_swap, cnm)
  
  # Columns referring to alleles
  i_ref_alel <- grep("REF", cnm)
  i_alt_alel <- grep("ALT", cnm)
  
  # Construct column index for each allele and parent
  i_alel_ord <- c(intersect(i_match, i_ref_alel), 
                  intersect(i_match, i_alt_alel),
                  intersect(i_swap, i_ref_alel),
                  intersect(i_swap, i_alt_alel))
  
  # Columns with allele depth
  i_ref_DP <- grep("Ref_DP", cnm)
  i_alt_DP <- grep("Alt_DP", cnm)
  i_DP_ord <- c(intersect(i_swap, i_ref_DP),
                intersect(i_swap, i_alt_DP))
  
  # Columns with genotypes
  i_GT <- grep("GT", cnm)
  i_GT_ord <- c(intersect(i_match, i_GT), 
                intersect(i_swap, i_GT))
  
  if(length(c(i_alel_ord, i_DP_ord, i_GT_ord)) != 8) {
    print("Table does not contain the correct columns")
  }
  
  # Index sites where the REF allele of one callset matches the ALT allele of the other
  # and vis-versa
  iCross_alleles <- SNP_df[, i_alel_ord[1]] == SNP_df[, i_alel_ord[4]] & 
    SNP_df[, i_alel_ord[2]] == SNP_df[, i_alel_ord[3]]
  
  # Do not include sites with NAs by assigning as FALSE
  i_na_alleles <- is.na(iCross_alleles)
  iCross_alleles[is.na(iCross_alleles)] <- F
  
  if(length(annotated_POSi) != 0) {
    i_Pvariants <- SNP_df$POSi %in% annotated_POSi
    # i_Pvariants[3:4] <- T
    
    # Record POSi for which the alleles are crossed but missing in the Pvariant df or
    # for which they are present in the Pvariant df but not crossed as expected
    i_dscd_source <- (!i_Pvariants & iCross_alleles) | (i_Pvariants & !iCross_alleles)
  }
  
  # The set of sites to swap alleles: Known from references or data and not 
  # missing in the P2 callset
  iSwap_alleles <- iCross_alleles & !is.na(SNP_df$REF_P2call)
  
  # Make copies of the allele columns to be edited and then perform swap
  SNP_df$REF_swap <- SNP_df[, i_alel_ord[3]]
  SNP_df$ALT_swap <- SNP_df[, i_alel_ord[4]]
  SNP_df[iSwap_alleles, i_alel_ord[4]] <- SNP_df$REF_swap[iSwap_alleles]
  SNP_df[iSwap_alleles, i_alel_ord[3]] <- SNP_df$ALT_swap[iSwap_alleles]
  
  SNP_df$Ref_DP_swap <- SNP_df[, i_DP_ord[1]]
  SNP_df$Alt_DP_swap <- SNP_df[, i_DP_ord[2]]
  SNP_df[iSwap_alleles, i_DP_ord[2]] <- SNP_df$Ref_DP_swap[iSwap_alleles]
  SNP_df[iSwap_alleles, i_DP_ord[1]] <- SNP_df$Alt_DP_swap[iSwap_alleles]
  
  # Copy GT column
  SNP_df$GT_swap <- SNP_df[, i_GT_ord[2]]
  
  # Index homozygous sites in P2 callset
  iAlt_P2call <- SNP_df[, i_GT_ord[2]] == "0/0"
  iRef_P2call <- SNP_df[, i_GT_ord[2]] == "1/1"
  
  # Edit original GT column to swap genotypes of crossed alleles
  SNP_df[iSwap_alleles & iAlt_P2call, i_GT_ord[2]] <- "1/1"
  SNP_df[iSwap_alleles & iRef_P2call, i_GT_ord[2]] <- "0/0"
  
  # Index matching alleles after swap
  iSame_het <- SNP_df[, i_alel_ord[1]] == SNP_df[, i_alel_ord[3]] & 
                SNP_df[, i_alel_ord[2]] == SNP_df[, i_alel_ord[4]]
  
  # Column of sites which still do not match correctly
  
  if(length(annotated_POSi) != 0) {
    SNP_df$bad_alleles <- !iSame_het | i_dscd_source | i_na_alleles
  } else {
    SNP_df$bad_alleles <- !iSame_het | i_na_alleles
  }
  
  SNP_df <- SNP_df %>% select(!contains("swap"))
  print(paste0(nrow(SNP_df), " rows processed, \n", 
               sum(iSwap_alleles), " loci swapped\n",
               sum(!iSame_het, na.rm = T), 
               " rows marked as bad_alleles due to persistent allele mismatches"))
  return(SNP_df)
}

CalcChromCoords <- function(df_in, POSi_col = "POSi", chrom_bound = chrom_bounds_Ref, .centrom_df = centrom_df) {
  # Takes a dataframe with chromosome column CHROM, a designated position column
  # POSi_col, chromosome boundaries dataframe chrom_bound object centromere 
  # positions dataframe .centrom_df
  # Returns the same dataframe with added columns for distances of each entry from 
  # chromosome centromere and telomeres
  
  # df_in <- all_LOHbounds_merge_Rev
  df_in <- as.data.frame(df_in)
  if(class(df_in$CHROM) != "factor") {
    df_in$CHROM <- factor(df_in$CHROM)
  }
  df_in$dist_cent <- 0
  df_in$dist_term_1 <- 0
  df_in$dist_term_2 <- 0
  for(chr in .centrom_df$CHROM){
    # chr <- "01"
    df_in$dist_cent[df_in$CHROM == chr] <-
      df_in[df_in$CHROM == chr, POSi_col] - 
      .centrom_df$POSi[.centrom_df$CHROM == chr]
    df_in$dist_term_1[df_in$CHROM == chr] <-
      df_in[df_in$CHROM == chr, POSi_col] - 
      chrom_bound$start[chrom_bound$CHROM == chr]
    df_in$dist_term_2[df_in$CHROM == chr] <-
      df_in[df_in$CHROM == chr, POSi_col] - 
      chrom_bound$end[chrom_bound$CHROM == chr]
  }
  df_in$dist_term <- ifelse(df_in$dist_cent < 0, df_in$dist_term_1, - df_in$dist_term_2)
  df_in$dist_fract <- abs(df_in$dist_cent) / (abs(df_in$dist_cent) + df_in$dist_term)
  df_in$abs_dist_fract <- abs(df_in$dist_cent) / (abs(df_in$dist_cent) + df_in$dist_term)
  return(df_in)
}

ConvertPosIndicies <- function(pos_df, pos_col = "POS", chrom_col = "CHROM", 
                                        index_out = "POSi", chrom_bound = chrom_bounds_Ref,
                               add_chroms = F) {
  # Takes in a dataframe with a position column pos_col, chromosome column
  # CHROM and a chrom_bounds dataframe. If index_out is designated "POSi",
  # pos_col will be converted to genome-wide position indicies. If index_out is 
  # designated "POS", pos_col is assumed to be the genome-wide position indicies
  # and will be converted to chromosome-specific indicies. The former will 
  # return a dataframe column POSi, the latter will return a list
  # of position indicies for each chromosome.
  
  # pos_df <- repeats_bed
  # pos_col = "start"
  # index_out = "POSi"
  pos_df <- data.frame(pos_df)
  pos_out <- pos_df[, pos_col]
  chrom_out <- rep("00", nrow(pos_df))
  if(index_out == "POSi") {
    for(ch in 1:nrow(chrom_bound)) {
      chrom <- chrom_bound$CHROM[ch]
      s <- chrom_bound$start[ch]
      i_sub <- pos_df[, chrom_col] == chrom
      pos_out[i_sub] <- pos_df[i_sub, pos_col] + s - 1
    }
  }
  if(index_out == "POS") {
    for(ch in 1:nrow(chrom_bound)) {
      # ch = 5
      s <- chrom_bound$start[ch]
      e <- chrom_bound$end[ch]
      i_sub <- pos_df[, pos_col] >= s & pos_df[, pos_col] <= e
      pos_out[i_sub] <- pos_df[i_sub, pos_col] - s + 1
      if(add_chroms) {
        chrom_out[i_sub] <- as.character(chrom_bound$CHROM[ch])
      }
    }
  }
  if(add_chroms) {
    list_out <- list(pos_out, chrom_out)
    names(list_out) <- c(index_out, "CHROM")
    return(list_out)
  } else {
    return(pos_out)
  }
}

MarkRepeats <- function(df_in, repeats_in = repeats_bed) {
  # Takes in a bed-style table (https://genome.ucsc.edu/FAQ/FAQformat.html#format1)
  # that is processed by MaskedFastaToBed in the file repeats_from_masked_fasta.R, 
  # which contains the positions of detected repeat regions in a masked reference 
  # genome, identified by RepeatMasker (https://repeatmasker.org). 
  # This function returns a logical vector with TRUE for the positions in df_in
  # column POSi that lie within the ranges of each row in repeats_in
  
  # df_in <- SNPs_merge_finalGT
  # repeats_in <- as.data.frame(repeats_in)
  # repeats_in$start_POSi <- ConvertPosIndicies(repeats_in, pos_col = "start_POS")
  # repeats_in$end_POSi <- ConvertPosIndicies(repeats_in, pos_col = "end_POS")
  # 
  rpt <- rep(F, nrow(df_in))
  posi <- df_in$POSi
  # for(i in 1:nrow(repeats_in)) {
  #   # i <- 10
  #   rpt_start <- repeats_in$start_POSi[i]
  #   rpt_end <- repeats_in$end_POSi[i]
  #   i_rpt <- posi >= rpt_start & posi <= rpt_end
  #   rpt[i_rpt] <- T
  #   if(i %% 1000 == 0) {
  #     print(paste0(round(i/nrow(repeats_in)*100, 2), "%"))
  #   }
  # }
  repeats_seq <- mapply(FUN = function(x, y) seq(x, y, 1), 
                        x = repeats_bed$start_POSi, 
                        y = repeats_bed$end_POSi) %>% 
                  unlist()
  rpt <- df_in$POSi %in% repeats_seq
  return(rpt)
}

MarkTelomeres <- function(SNPs_df, chrom_bounds = chrom_bounds_Ref, telo_length = 7500) {
  # Returns the input data frame appended with the logical 'telo' column
  # indicating whether that position lies within a telomere
  
  # SNPs_df <- SNPs_merge_S288C %>% slice_sample(n = 100)
  # chrom_bounds <- chrom_bounds_Ref
  SNPs_df$telo <- F
  for(ch in chrom_bounds$CHROM) {
    # ch <- "01"
    end_telo <- chrom_bounds$length[chrom_bounds$CHROM == ch] - telo_length
    i_telo <- SNPs_df$CHROM == ch & (SNPs_df$POS <= telo_length | SNPs_df$POS >= end_telo)
    SNPs_df$telo[i_telo] <- T
  }
  return(SNPs_df)
}

CalcGenoStats <- function(df_in, group = c("all", "anc", "evo")[1], anc_id = NA) {
  # Takes in a dataframe df_in with positions and genotypes
  # of each clone. For each position, counts the numbers of each genotype 
  # (0/0, 0/1, and 1/1) and missing calls across clones. The option 'group' indicates
  # whether all, ancestor, or end-point clones should be included. 'anc_id' provides 
  # the IDs of the ancestral clones
  
  # df_in <- SNPs_merge_finalGT
  
  n_clones <- df_in %>% select(ID) %>% distinct(ID) %>% nrow()
  
  allGT_wide <- df_in %>% 
    ungroup() %>% 
    distinct(ID, POSi, .keep_all = T) %>%
    select(CHROM, POS, POSi, ID, GT) %>% 
    pivot_wider(names_from = ID, values_from = GT)
  
  if(group %in% c("anc", "all")) {
    anc_wide <- allGT_wide %>% select(CHROM, POS, POSi, any_of(anc_id))
    
    n_anc <- ncol(anc_wide) - 3
    n_het <- apply(anc_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("0/1", "het"), na.rm = T))
    n_Ref <- apply(anc_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("0/0", "Ref_hom", "BY"), na.rm = T))
    n_Alt <- apply(anc_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("1/1", "Alt_hom", "RM"), na.rm = T))
    n_Hom <- n_Ref + n_Alt
    n_na <- apply(anc_wide[, -c(1:3)], 1, 
                  function(x) sum(is.na(x)) + sum(x == "./.", na.rm = T))
    anc_wide_vals <- cbind(anc_wide[, 1:3], nRef_anc = n_Ref, 
                           nHet_anc = n_het, nAlt_anc = n_Alt, nHom_anc = n_Hom, nNA_anc = n_na)
    
    anc_wide_vals$fRef_anc <- anc_wide_vals$nRef_anc/(n_anc - anc_wide_vals$nNA_anc)
    anc_wide_vals$fHet_anc <- anc_wide_vals$nHet_anc/(n_anc - anc_wide_vals$nNA_anc)
    anc_wide_vals$fAlt_anc <- anc_wide_vals$nAlt_anc/(n_anc - anc_wide_vals$nNA_anc)
    
    if(group == "anc") {
      return(anc_wide_vals)
      stop("ancestor table returned")
    }
  }
  if(group %in% c("evo", "all")) {
    if(group == "all") {
      evoHet_wide <- allGT_wide %>% select(CHROM, POS, POSi, !any_of(anc_id))
    } else {
      evoHet_wide <- allGT_wide
    }
    
    n_evo <- ncol(evoHet_wide) - 3
    n_het <- apply(evoHet_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("0/1", "het"), na.rm = T))
    n_Ref <- apply(evoHet_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("0/0", "Ref_hom", "BY"), na.rm = T))
    n_Alt <- apply(evoHet_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("1/1", "Alt_hom", "RM"), na.rm = T))
    n_na <- apply(evoHet_wide[, -c(1:3)], 1, 
                  function(x) sum(is.na(x)) + sum(x == "./.", na.rm = T))
    evo_wide_vals <- cbind(evoHet_wide[, 1:3], nRef_evo = n_Ref, 
                           nHet_evo = n_het, nAlt_evo = n_Alt, nNA_evo = n_na)
    evo_wide_vals$fRef_evo <- evo_wide_vals$nRef_evo/(n_evo - evo_wide_vals$nNA_evo)
    evo_wide_vals$fHet_evo <- evo_wide_vals$nHet_evo/(n_evo - evo_wide_vals$nNA_evo)
    evo_wide_vals$fAlt_evo <- evo_wide_vals$nAlt_evo/(n_evo - evo_wide_vals$nNA_evo)
    
    if(group == "evo") {
      evo_wide_vals <- evo_wide_vals %>% 
        # rename_with(.fn = ~paste0(.x, "_evo"),
        #             .cols = !c(CHROM, POS, POSi)) %>%
        mutate(nTot_evo = n_clones - nNA_evo,
               convBias_evo = nRef_evo/(nRef_evo + nAlt_evo),
               nConv_evo = nRef_evo + nAlt_evo)
      
      return(evo_wide_vals)
      stop("end-point table returned")
    }
  }
  
  if(group == "all") {
    all_wide_vals <- merge(anc_wide_vals, evo_wide_vals, 
                           by = c("CHROM", "POS", "POSi"), 
                           all = T) %>% 
      arrange(POSi) %>%
      mutate(nTot_evo = n_clones - nNA_evo,
             convBias_evo = nRef_evo/(nRef_evo + nAlt_evo),
             nConv_evo = nRef_evo + nAlt_evo)
    
    return(all_wide_vals)
    stop("all clones table returned")
  }
}

random_round <- function(x, seed = 123, tol = 0.1, .digits = 0) { 
  set.seed(seed) 
  # Calls round() function after randomly shifting the value of x
  # by a random amount within +/- tol
  round(jitter(x, amount = tol), digits = .digits)
}

BinByLog10 <- function(sites, DP_col = "Sum_DP_final", 
                      return_bin = F, bin_input = "from_data",
                      .bin_size = bin_size, .min_bin_n = 0,
                      .min_mean_n = 10,
                      return_hist = F, add_pseudocounts = F) {
  # Takes in a dataframe 'sites' and operates on column DP_col. Calculates 
  # log10() of values in DP_col, then bins them by .bin_size. If bins have less 
  # than .min_bin_n members, merges with the next higher bin if the focal bin is
  # than the midpoint bin and the next lower otherwise. Function can instead
  # add pseudocounts to empty bins. By default, function returns 'sites' appended
  # with bin columns. Can also return a datafram of bins or histogram of data.
  
  # sites <- all_LOHbounds_merge_B %>% select(ID, CHROM, contains("est"), GT, isTerm)
  sites <- sites %>% data.frame()
  if(is.character(bin_input)) {
    if(bin_input == "from_data") {
      temp_range <- range(log10(sites[, DP_col]))
      bin_range = c(floor(log10(6)*100)/100, ceiling(temp_range[2]*100)/100)
      log_bins = seq(from = bin_range[1], to = bin_range[2], by = .bin_size)
      log_bins <- c(0, log_bins[-c(1,length(log_bins))])
      bin_max <- round(max(log10(sites[, DP_col])) + 3, 2)
      log_bins_df <- data.frame(bin = log_bins, upper_bin = c(log_bins[-1], bin_max))
      
    } else {
      print("bin input not recognized")
    }
  } else {
    log_bins_df <- bin_input %>% select(bin, upper_bin)
  }
  if(return_bin) {
    if(bin_input == "from_data") {
      return(log_bins_df)
    } else {
      print("No data for bin generation")
    }
  } else {
    sites$log_DP <- log10(sites[, DP_col])
    # For each bin range, label sites with bin membership
    sites$bin <- 0
    log_bins_df$n <- 0
    for(b in 1:nrow(log_bins_df)) {
      # b = 2
      i_bin <- sites$log_DP >= log_bins_df$bin[b] & 
        sites$log_DP < log_bins_df$upper_bin[b]
      log_bins_df$n[b] <- sum(i_bin)
      sites$bin[i_bin] <- log_bins_df$bin[b]
    }
    
    ## Bins with [ n < .min_bin_n ] ####
    # Bins at the extremes of the data range with fewer than .min_bin_n sites 
    # are merged into neighboring groups. 
    # Small bins (n < .min_bin_n) are identified for the low (lo) and high (hi) 
    # ends of the data range separately, based on whether > or < the median.
    # Small bins are identified using the run lengths of the logical 
    # [ n < .min_bin_n ] . All adjacent extreme bins that are TRUE are merged. 
    # If the new row is [ n >= .min_bin_n ], it is added. If not, it is merged
    # next lowest bin. 
    # The analgous procedure is performed for the high bins
    
    med_bin <- median(log_bins_df$bin)
    
    i_small_bins_lo <- log_bins_df$n < .min_bin_n & log_bins_df$bin < med_bin
    
    if(any(i_small_bins_lo)) {
      
      sbl_rle <- rle(i_small_bins_lo)
      if(length(sbl_rle$values) > 2) {
        print("Bins with n < min_n are not adjacent, increase binwidths")
        if(sbl_rle$values[1]) {
          i_small_bins_lo <- c(rep(T, sbl_rle$lengths[1]), 
                               rep(F, sum(sbl_rle$lengths) - sbl_rle$lengths[1]))
        } else {
          print("Data cannot be binned with min_n")
          i_small_bins_lo <- rep(F, sum(sbl_rle$lengths))
        }
      }
      if(length(sbl_rle$values) >= 2 & sbl_rle$values[1]) {
        small_lo_merge <- log_bins_df[i_small_bins_lo,] %>% 
          summarize(bin = max(bin), upper_bin = max(upper_bin), n = sum(n))
        
        if(small_lo_merge$n >= .min_bin_n) {
          log_bins_df <- rbind(small_lo_merge, log_bins_df[!i_small_bins_lo,])
        } else {
          small_lo_merge <- rbind(small_lo_merge,  
                                  log_bins_df[sbl_rle$lengths[1] + 1,]) %>% 
            summarize(bin = max(bin), upper_bin = max(upper_bin), n = sum(n))
          log_bins_df <- log_bins_df %>% slice((sbl_rle$lengths[1] + 2):nrow(log_bins_df)) %>% 
            rbind(small_lo_merge, .)
          
        }
      }
    }
    
    i_small_bins_hi <- log_bins_df$n < .min_bin_n & log_bins_df$bin >= med_bin
    
    if(any(i_small_bins_hi)) {
      
      sbh_rle <- rle(i_small_bins_hi)
      i_last <- length(sbh_rle$values)
      if(length(sbh_rle$values) > 2) {
        print("Bins with n < min_n are not adjacent, increase binwidths")
        
        if(sbh_rle$values[i_last]) {
          i_small_bins_hi <- c(rep(F, sum(sbh_rle$lengths) - sbh_rle$lengths[i_last]),
                               rep(T, sbh_rle$lengths[i_last]))
        } else {
          print("Small high bins cannot be formed with min_n")
          i_small_bins_hi <- rep(F, sum(sbh_rle$lengths))
        }
      }
      if(length(sbh_rle$values) >= 2 & sbh_rle$values[i_last]) {
        small_hi_merge <- log_bins_df[i_small_bins_hi,] %>% 
          summarize(bin = min(bin), upper_bin = max(upper_bin), n = sum(n))
        
        if(small_hi_merge$n >= .min_bin_n) {
          log_bins_df <- rbind(log_bins_df[!i_small_bins_hi,], small_hi_merge)
        } else {
          i_last_large <- sbh_rle$lengths[i_last]
          small_hi_merge <- rbind(log_bins_df[(nrow(log_bins_df) - i_last_large),],
                                  small_hi_merge) %>% 
            summarize(bin = min(bin), upper_bin = upper_bin[which.min(bin)], n = sum(n))
          log_bins_df <- log_bins_df %>% slice(1:(nrow(log_bins_df) - i_last_large - 1)) %>% 
            rbind(., small_hi_merge)
          
        }
      }
    }
    
    ## Construct final count distribution #####
    log_bins_df$pseudo <- F
    if(return_hist) {
      n_rle <- rle(log_bins_df$n)
      
      i_bounds <- seq(ifelse(n_rle$values[1] == 0, n_rle$lengths[1] + 1, 1),
                      ifelse(n_rle$values[length(n_rle$values)] == 0, 
                             sum(n_rle$lengths) - n_rle$lengths[length(n_rle$values)], 
                             sum(n_rle$lengths)),
                      1)
      
      log_bins_df <- log_bins_df[i_bounds, ]
      
      if(add_pseudocounts) {
        log_bins_df$pseudo <- log_bins_df$n == 0
        log_bins_df$n[log_bins_df$n == 0] <- 1
      }
      
      # log_bins_df$bin[1] <- 0
      # log_bins_df$label <- paste0(round(log_bins_df$bin, 3), " - ", c(round(log_bins_df$bin, 3)[-1], "inf"))
    }
    
    # log_bins_df$bin[1] <- 0
    log_bins_df$label <-  paste0(c(0, round(log_bins_df$bin, 3)[-1]), " - ", 
                                 c(round(log_bins_df$bin, 3)[-1], "inf"))
    
    
    ## Perform final binning ####
    log_bins_df$bin_mean <- NA
    for(b in 1:nrow(log_bins_df)) {
      # b = 1
      i_bin <- sites$log_DP >= log_bins_df$bin[b] & 
        sites$log_DP < log_bins_df$upper_bin[b]
      log_bins_df$bin_mean[b] <- log10(mean(sites$est_length[i_bin]))
      sites$bin[i_bin] <- log_bins_df$bin[b]
    }
    
    i_bin_mean <- log_bins_df$pseudo | log_bins_df$n < .min_mean_n
    
    log_bins_df$bin_mean[i_bin_mean] <- log10((10^log_bins_df$bin[i_bin_mean] + 
                                                10^log_bins_df$upper_bin[i_bin_mean]) / 2)
    
    sites <- sites %>% rowwise() %>% mutate(bin_name = log_bins_df$label[log_bins_df$bin == bin])
    
    if(return_hist) {
      log_bins_df <- log_bins_df %>% select(-pseudo)

      return(log_bins_df)
    } else {
      return(sites)
    }
  }
}

AddDPinfo <- function(.SNPs_finalGT_df) {
  # If read depth statistic are missing, appends missing columns
  if(!any(grepl("Sum_DP_final", colnames(.SNPs_finalGT_df)))) {
    .SNPs_finalGT_df$Sum_DP_final <- .SNPs_finalGT_df$Ref_DP_final + .SNPs_finalGT_df$Alt_DP_final
  }
  GTGQ_cols <- grep("finalG", colnames(.SNPs_finalGT_df))
  colnames(.SNPs_finalGT_df)[GTGQ_cols] <- c("GT", "GQ")
  if(!any(grepl("f_Alt", colnames(SNPs_finalGT_df)))) {
    .SNPs_finalGT_df$f_Alt <- .SNPs_finalGT_df$Alt_DP_final/.SNPs_finalGT_df$Sum_DP_final
  }
  return(.SNPs_finalGT_df)
}

AncGTsites <- function(vcf_df, anc_GT = "0/1", 
                      .anc_id = NA, n_consens = 3, n_consens_anc = 1,
                      min_anc_GQ = 0, min_evo_GQ = 0) {
  ## Takes in a dataframe containing genotypes for founder and end-point clones 
  ## and filters end-point sites to only those that were of a set genotype (anc_GT) in the founder. 
  ## Optional: First filters founder clones to quality threshold (GQ >= "ancQual") and then
  ## evolved clones (GenQual >= "evoQual") at sites where the founder is of the specified genotype
  
  # vcf_df <- noAnc_merge_finalGT
  vcf_df$Line <- factor(vcf_df$Line)
  vcf_df$ID <- factor(vcf_df$ID)
  vcf_df <- vcf_df %>%
    arrange(ID, POSi)
  evo_out <- data.frame(NULL)
  for (l in 1:length(levels(vcf_df$Line))) {
    # l=1
    line_GTfltr <- vcf_df %>% 
      filter(Line == levels(vcf_df$Line)[l]) 
    
    if(is.na(.anc_id[1])) {
      GTstats <- line_GTfltr %>% CalcGenoStats(group = "evo")
      anc_sites <- GTstats %>% 
        filter(nHet_evo >= n_consens) %>% 
        pull(POSi)

    } else {
      Het_POSi <- line_GTfltr %>% CalcGenoStats(group = "all", anc_id = .anc_id) %>% 
        filter(nHet_anc >= n_consens_anc, nHet_evo >= n_consens) %>% pull(POSi)
      anc_sites <- line_GTfltr %>% 
        filter(ID %in% .anc_id, GT == anc_GT, GQ >= min_anc_GQ, POSi %in% Het_POSi) %>%
        pull(POSi)
    }
   
    evo_fltrd <- line_GTfltr %>%
      filter(POSi %in% anc_sites, GQ >= min_evo_GQ)

    evo_out <- rbind(evo_out, evo_fltrd)

    print(levels(vcf_df$Line)[l])
  }
  # evo_out$chrom_n <- as.numeric(evo_out$CHROM)
  # evo_out$CHROM <- factor(str_pad(evo_out$chrom_n, width = 2, pad = "0"))
  evo_out$GT <- droplevels(evo_out$GT)
  evo_out$ID <- droplevels(evo_out$ID)
  evo_out$isHom <- as.numeric(evo_out$GT != "0/1")
  return(evo_out)
}

ErrorFromPhylo <- function(vcf_df, existing_SNPs = "none", flsHom_support = 6, flsHet_support = 6, 
                           flsHom_maxHom = 0, flsHet_maxHet = 0, output_POSi = F) {
  # Calculates Hetero-FDR and Homo-FDR from genotype data of each family
  # If output_POSi is TRUE, outputs detected genotype errors in each founder
  
  # vcf_df <- SNPs_finalGT_YJM789
  vcf_df$Line <- factor(vcf_df$Line)
  if(sum(levels(vcf_df$GT) == "./.") == 0) {
    vcf_df$GT <- factor(vcf_df$GT, levels = c(levels(vcf_df$GT), "./."))
  }
  POSi_out <- data.frame(NULL)
  df_out <- data.frame(NULL)
  for(fg in levels(vcf_df$Line)) {
    # fg <- "L"
    groupVcf <- vcf_df %>% filter(Line == fg)

    groupVcf <- groupVcf %>% 
                  group_by(Rep) %>% 
                  filter(!duplicated(POSi))
    
    evo_GT_wide <- groupVcf %>% 
                      # filter(Rep != "00" & GT == "het") %>% 
                      filter(!is.na(POSi)) %>%
                      ungroup() %>%
                      select(CHROM, POS, POSi, ID, GT) %>% 
                      pivot_wider(names_from = ID, values_from = GT)
    colnames(evo_GT_wide)[4] <- "anc_GT"
    evo_GT_wide$anc_GT[is.na(evo_GT_wide$anc_GT)] <- "./."
    nAnc_sites <- sum(evo_GT_wide$anc_GT != "./.")
    n_evo <- ncol(evo_GT_wide) - 4
    n_het <- apply(evo_GT_wide[, -c(1:4)], 1, 
                               function(x) sum(x == "0/1", na.rm = T))
    n_Ref <- apply(evo_GT_wide[, -c(1:4)], 1, 
                               function(x) sum(x == "0/0", na.rm = T))
    n_Alt <- apply(evo_GT_wide[, -c(1:4)], 1, 
                               function(x) sum(x == "1/1", na.rm = T))
    n_na <- apply(evo_GT_wide[, -c(1:4)], 1, 
                               function(x) sum(is.na(x)) + sum(x == "./.", na.rm = T))
    evo_GT_wide <- cbind(evo_GT_wide, nRef = n_Ref, 
                         nHet = n_het, nAlt = n_Alt, nNA = n_na)
    i_flsHom_valid <- evo_GT_wide$nHet >= flsHom_support & 
                      (evo_GT_wide$nRef + evo_GT_wide$nAlt) <= flsHom_maxHom
    n_Het_q <- sum(evo_GT_wide$anc_GT != "./." & i_flsHom_valid)
    iRef <- evo_GT_wide$anc_GT == "0/0" & i_flsHom_valid
    n_Ref_hom <- sum(iRef, na.rm = T)
    iHet <- evo_GT_wide$anc_GT == "0/1" & i_flsHom_valid
    n_het <- sum(iHet, na.rm = T)
    iAlt <- evo_GT_wide$anc_GT == "1/1" & i_flsHom_valid
    n_Alt_hom <- sum(iAlt, na.rm = T)
    f_Ref <- n_Ref_hom/(n_Ref_hom + n_Alt_hom)

    
    i_Hom_q <- (evo_GT_wide$nRef >= flsHet_support | 
                  evo_GT_wide$nAlt >= flsHet_support) & 
                evo_GT_wide$nHet <= flsHet_maxHet
    n_Hom_q <- sum(evo_GT_wide$anc_GT != "./." & i_Hom_q)
    iRef_F_het <- evo_GT_wide$anc_GT == "0/1" & 
                    evo_GT_wide$nRef >= flsHet_support &
                    evo_GT_wide$nAlt == 0 &
                    evo_GT_wide$nHet == flsHet_maxHet
    if(is.numeric(existing_SNPs)) {
      iRef_F_het <- iRef_F_het & evo_GT_wide$POSi %in% existing_SNPs
    }
    n_Ref_F_het <- sum(iRef_F_het, na.rm = T)
    iAlt_F_het <- evo_GT_wide$anc_GT == "0/1" & 
                    evo_GT_wide$nAlt >= flsHet_support & 
                    evo_GT_wide$nRef == 0 &
                    evo_GT_wide$nHet == flsHet_maxHet
    if(is.numeric(existing_SNPs)) {
      iAlt_F_het <- iAlt_F_het & evo_GT_wide$POSi %in% existing_SNPs
    }
    n_Alt_F_het <- sum(iAlt_F_het, na.rm = T)
    # i_sample_FN <- (evo_GT_wide$nRef >= flsHet_support | evo_GT_wide$nAlt >= flsHet_support) & evo_GT_wide$nHet == 0
    # n_sample_FN <- ifelse(sum(i_sample_FN, na.rm = T) == 0, 1, sum(i_sample_FN, na.rm = T))
    if(output_POSi == T) {
      POSi_df <- cbind(Line = fg, 
                       evo_GT_wide[, c("CHROM", "POS", "POSi", "anc_GT",
                                       "nRef", "nHet", "nAlt", "nNA")], 
                       is_error = (iRef | iAlt | iRef_F_het | iAlt_F_het))
      POSi_out <- rbind(POSi_out, POSi_df)
      print(fg)
    } else {
      fg_df <- data.frame(Line = fg, nHet = n_het, 
                          n_Het_q = n_Het_q,
                          nRef = n_Ref_hom, Ref_rate = n_Ref_hom/n_Het_q, 
                          nAlt = n_Alt_hom, Alt_rate = n_Alt_hom/n_Het_q, 
                          n_F_Hom = n_Ref_hom + n_Alt_hom, 
                          F_Hom_per_Het = (n_Ref_hom + n_Alt_hom)/n_Het_q, 
                          Ref_bias = f_Ref, 
                          n_Hom_q = n_Hom_q,
                          nRef_F_Het = n_Ref_F_het, 
                          Ref_F_Het_rate = n_Ref_F_het/(n_Hom_q),
                          nAlt_F_Het = n_Alt_F_het, 
                          Alt_F_Het_rate = n_Alt_F_het/(n_Hom_q),
                          n_F_Het = n_Ref_F_het + n_Alt_F_het, 
                          F_Het_per_Hom = (n_Ref_F_het + n_Alt_F_het)/(n_Hom_q)) %>%
        mutate(F_Hom_per_Hom = n_F_Hom/(n_F_Hom + n_Hom_q - n_F_Het),
               F_Het_per_Het = n_F_Het/(n_F_Het + nHet))
      df_out <- rbind(df_out, fg_df)
      print(fg)
    }
  }
  if(output_POSi == T) {
    POSi_out$Line <- factor(POSi_out$Line)
    return(POSi_out)
  } else {
    df_out$Line <- factor(df_out$Line)
    return(df_out)
  }
}

DetectAneuploids <- function(.LOH_SNPs, return_all_Chrs = F) {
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
  
  # Calculate mean read depths for each Chr and clone
  all_chr_DP <- .LOH_SNPs %>%
    dplyr::group_by(ID, CHROM) %>% 
    dplyr::summarise(Ref_DP = mean(Ref_DP_final, na.rm = T),
                     Alt_DP = mean(Alt_DP_final, na.rm = T),
                     mean_DP = mean(Sum_DP_final, na.rm = T),
                     f_Het = sum(GT == "0/1")/sum(GT != "./."))
  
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
    mutate(aneu_state = case_when(f_Het < 0.05 & f_CHROM_Ref_DP < 0.05 & f_CHROM_Alt_DP > 0.5 & f_CHROM_Alt_DP < 7/4 ~ "P1loss_P2same",
                                  f_Het < 0.05 & f_CHROM_Ref_DP < 0.05 & f_CHROM_Alt_DP >= 7/4 & f_CHROM_Alt_DP < 11/4 ~ "P1loss_P2gain1",
                                  f_Het < 0.05 & f_CHROM_Ref_DP < 0.05 & f_CHROM_Alt_DP >= 11/4 ~ "P1loss_P2gain2",
                                  f_Het < 0.05 & f_CHROM_Alt_DP < 0.05 & f_CHROM_Ref_DP > 0.5 & f_CHROM_Ref_DP <= 7/4 ~ "P1same_P2loss",
                                  f_Het < 0.05 & f_CHROM_Alt_DP < 0.05 & f_CHROM_Ref_DP >= 7/4 & f_CHROM_Ref_DP < 11/4 ~ "P1gain1_P2loss",
                                  f_Het < 0.05 & f_CHROM_Alt_DP < 0.05 & f_CHROM_Ref_DP >= 11/4 ~ "P1gain2_P2loss",
                                  f_Het >= 0.05 & abs(f_CHROM_Alt_DP - 1) < 1/3 & f_CHROM_Ref_DP > 7/4 & f_CHROM_Ref_DP < 11/4 ~ "P1gain1_P2same",
                                  f_Het >= 0.05 & abs(f_CHROM_Alt_DP - 1) < 1/3 & f_CHROM_Ref_DP >= 11/4 ~ "P1gain2_P2same",
                                  f_Het >= 0.05 & abs(f_CHROM_Ref_DP - 1) < 1/3 & f_CHROM_Alt_DP > 7/4 & f_CHROM_Alt_DP < 11/4 ~ "P1same_P2gain1",
                                  f_Het >= 0.05 & abs(f_CHROM_Ref_DP - 1) < 1/3 & f_CHROM_Alt_DP >= 11/4 ~ "P1same_P2gain2",
                                  f_Het >= 0.05 & abs(f_CHROM_Ref_DP - 1) < 3/4 & abs(f_CHROM_Alt_DP - 1) < 3/4 ~ "none",
                                  f_Het >= 0.05 & (abs(f_CHROM_Ref_DP - 1) >= 3/4 | abs(f_CHROM_Alt_DP - 1) >= 3/4) & abs(f_CHROM_Sum_DP - 1) < 1/2 ~ "none",
                                  .default = "unknown")) %>%
    mutate(aneu_state_coarse = case_when(grepl("loss", aneu_state) & !grepl("gain", aneu_state) ~ "loss",
                                   grepl("gain", aneu_state) & !grepl("loss", aneu_state) ~ "gain",
                                   grepl("loss", aneu_state) & grepl("gain", aneu_state) ~ "swap",
                                   .default = "none"))
  
  if(return_all_Chrs) {
    return(all_chr_DP)
  } else {
    aneuploid_chrs <- all_chr_DP %>% filter(aneu_state_coarse != "none") %>% select(ID, CHROM, aneu_state)
    
    .LOH_SNPs$aneuploid <- F
    for(ch in 1:nrow(aneuploid_chrs)) {
      i_aneu <- which(.LOH_SNPs$ID == aneuploid_chrs$ID[ch] & .LOH_SNPs$CHROM == aneuploid_chrs$CHROM[ch])
      .LOH_SNPs$aneuploid[i_aneu] <- T
    }
    return(.LOH_SNPs)
  }
  
}


EstDataBounds <- function(anc_het_df, rm_noData = T, 
                          chrom_bounds = chrom_bounds_Ref, sui_gts = F) {
  # From dataframe of end-point clone genotypes in 'anc_het_df',
  # detects contiguous runs of each genotype (0/0, 0/1, and 1/1) that will be 
  # used to detect LOH events
  
  # Takes the "anc_het_df" dataframe and estimates the boundaries
  # of LOH regions and no data regions
  # Output is a table of start and end positions of contiguous regions
  # with t_i = -1 for no data and t_i = as.numeric(GT) for called genotypes
  
  # anc_het_df <- LOH_SNPs %>% filter(ID %in% c("L01", "L02"))
  if(!is.factor(anc_het_df$ID)) {
    anc_het_df$ID <- factor(anc_het_df$ID)
  }
  if(!is.factor(anc_het_df$CHROM)) {
    anc_het_df$GT <- factor(anc_het_df$GT)
  }

  t_pos_df <- data.frame(NULL)
  for (id in levels(anc_het_df$ID)) {
    # Subset by clone
    # id = levels(anc_het_df$ID)[1]
    
    # Merge clone sites with positions vector
    if(!sui_gts) {
      id_ancHet <- anc_het_df %>% filter(ID == id) %>% 
        select(ID, POSi, CHROM, POS, GT) %>% 
        arrange(POSi)
    # Vector of positions called across dataset
    all_POSi <- anc_het_df %>% 
      select(POSi, CHROM, POS) %>% 
      distinct() %>% 
      arrange(POSi)
    id_SNPs <- merge(all_POSi, id_ancHet, 
                      by = c("POSi", "CHROM", "POS"), 
                      sort = T, all = T) 
    } else {
      id_ancHet <- anc_het_df %>% filter(ID == id) %>% 
        select(ID, POSi, CHROM, POS, GT) %>% 
        arrange(POSi)
          missing_ch <- chrom_bounds$CHROM[!chrom_bounds$CHROM %in% id_ancHet$CHROM]
          if(length(missing_ch) > 0) {
            ch_row <- rbind(id_ancHet[1, ], id_ancHet[1, ])
            ch_rows <- data.frame(NULL)
            for(ch in missing_ch) {
              ch_i <- chrom_bounds$CHROM == ch
              ch_len <- chrom_bounds$length[ch_i]
              ch_start <- chrom_bounds$start[ch_i]
              ch_end <- chrom_bounds$end[ch_i]
              ch_row_i <- ch_row %>%
                mutate(CHROM = ch, POS = c(1, ch_len), POSi = c(ch_start, ch_end), GT = "0/1")
              ch_rows <- rbind(ch_rows, ch_row_i)
            }
            id_ancHet <- id_ancHet %>% rbind(., ch_rows) %>% arrange(CHROM, POS)
          }
      id_SNPs <- id_ancHet
    }
    # Add columns classifying sites as: 
    # t_i = -1    no data
    # t_i != -1   GT levels
    id_SNPs <- id_SNPs %>% 
      mutate(a_i = as.numeric(GT), 
             d_i = as.numeric(!is.na(GT)))
    # id_SNPs$ID <- id
    id_SNPs$t_i <- -1
    id_SNPs$t_i[id_SNPs$d_i == 1] <- as.numeric(id_SNPs$GT[id_SNPs$d_i == 1])
    # id_SNPs$CHROM <- factor(id_SNPs$CHROM)
    # Detect runs of t_i and create a dataframe of positions
    if (rm_noData) {
      id_SNPs <- id_SNPs %>% filter(t_i != -1)
    }
    t_runs_df <- data.frame(NULL)
    for (ch in levels(id_SNPs$CHROM)) {
      # ch = "02"
      t_runs <- rle(id_SNPs$t_i[id_SNPs$CHROM == ch])
      if(length(t_runs$lengths) > 0) {
        t_runs_ch <- data.frame(value = t_runs$values, 
                                length = t_runs$lengths,
                                CHROM = ch)
        t_runs_df <- rbind(t_runs_df, t_runs_ch)
      } #else {
      #   t_runs_ch <- data.frame(value = 0, 
      #                           length = 0,
      #                           CHROM = ch)
      #   t_runs_df <- rbind(t_runs_df, t_runs_ch)
      # }
      # 
    }
    # t_runs_df$CHROM <- factor(str_pad(t_runs_df$CHROM, width = 2, pad = "0"))
    t_runs_df$start <- cumsum(t_runs_df$length) - t_runs_df$length + 1
    t_runs_df$end <- cumsum(t_runs_df$length)
    t_runs_df$start_POSi <- id_SNPs$POSi[t_runs_df$start]
    t_runs_df$end_POSi <- id_SNPs$POSi[t_runs_df$end]
    # Estimate boundaries of type events
    t_runs_df$est_start <- 0
    t_runs_df$est_end <- 0
    for (i in 1:nrow(t_runs_df)) {
      # i = 1
      obsv_start <- t_runs_df$start_POSi[i]
      obsv_end <- t_runs_df$end_POSi[i]
      ch <- as.character(t_runs_df$CHROM[i])
      prev_ch <- as.character(t_runs_df$CHROM[i - 1])
      if (i == 1) {
        t_runs_df$est_start[i] <- 1
      } else {
        if(ch != prev_ch) {
          t_runs_df$est_start[i] <- chrom_bounds %>% 
                                      filter(CHROM == ch) %>% 
                                      pull(start)
        } else {
          t_runs_df$est_start[i] <- ceiling((obsv_start + t_runs_df$end_POSi[i - 1]) / 2)
        }
      } 
      if (i == nrow(t_runs_df)) {
        t_runs_df$est_end[i] <- chrom_bounds$end[chrom_bounds$CHROM == ch]
      } else {
        if(ch != t_runs_df$CHROM[i + 1]) {
          t_runs_df$est_end[i] <- chrom_bounds %>% filter(CHROM == ch) %>% pull(end)
        } else {
        t_runs_df$est_end[i] <- floor((obsv_end + t_runs_df$start_POSi[i + 1] - 1) / 2)
        }
      }
    }
    t_runs_df$est_length <- t_runs_df$est_end - t_runs_df$est_start + 1
    t_runs_df <- t_runs_df %>% filter(value != -1) 
    t_runs_df$GT <- levels(anc_het_df$GT)[t_runs_df$value]
    t_runs_df <- t_runs_df %>% mutate(ID = id)
    t_pos_df <- rbind(t_pos_df, t_runs_df)
    # print(id)
  } 
  t_pos_df$CHROM <- factor(t_pos_df$CHROM, levels = chrom_bounds$CHROM)
  t_pos_df$ID <- factor(t_pos_df$ID)
  return(t_pos_df)
}

MarkLOHcomplexes <- function(dataBounds_df, gap = 10000) {
  # Marks LOH tracts if separated by less than or equal to gap
  
  # dataBounds_df <- Loeilette_LOHbounds
  if(class(dataBounds_df$ID) != "factor") {
    dataBounds_df$ID <- factor(dataBounds_df$ID)
  }
  if(class(dataBounds_df$CHROM) != "factor") {
    dataBounds_df$CHROM <- factor(dataBounds_df$CHROM)
  }
  out_df <- data.frame(NULL)
  for (id in levels(dataBounds_df$ID)) {
    # id = levels(dataBounds_df$ID)[20]
    id_df <- dataBounds_df %>% filter(ID == id)
    id_df$LOH_cmplx <- 0
    id_df$LOH_k <- 0
    for (ch in levels(id_df$CHROM)) {
      # ch = "16"
      chrom_df <- id_df %>% 
        filter(CHROM == ch) %>%
        filter(GT != "0/1" & GT != "./.")
      if (nrow(chrom_df) > 1) {
        # if chrom_df contains > 1 row, it has LOH tracts. Starting with the first
        # LOH tract, we determine whether the following LOH is <= gap, and if so,
        # mark the two as LOH_cmplx.
        for(l in 1:(nrow(chrom_df) - 1)) {
          # l <- 1
          l_start <- chrom_df$est_start[l]
          q_start <- chrom_df$est_end[l]
          q_end <- chrom_df$est_start[l + 1]
          l_end <- chrom_df$est_end[l + 1]
          if (q_end - q_start <= gap) {
            id_df$LOH_cmplx[id_df$est_start >= l_start & id_df$est_end <= l_end] <- 1
          }
        }
      }
    }
    k <- 1
    if(nrow(id_df) > 1) {
      for (r in 1:(nrow(id_df) - 1)) {
        # r <- 27
        if (id_df$LOH_cmplx[r] == 1) {
          id_df$LOH_k[r] <- k
        } 
        if (id_df$LOH_cmplx[r] == 1 & (id_df$LOH_cmplx[r + 1] == 0 | 
                                       id_df$CHROM[r] != id_df$CHROM[r + 1])) {
          k <- k + 1
        }
      }
    }
    if(id_df$LOH_cmplx[nrow(id_df)] == 1) {
      id_df$LOH_k[nrow(id_df)] <- id_df$LOH_k[nrow(id_df) - 1]
    }
    out_df <- rbind(out_df, id_df)
  }
  return(out_df)
}

MergeComplexLOHs <- function(markedBounds_df) {
  # Merges complex events marked by MarkLOHcomplexes

  # markedBounds_df <- all_GT_bounds
  markedBounds_df <- markedBounds_df %>% 
                      arrange(ID, est_start) %>%
                      mutate(est_conv_length = est_length)
  end_cols <- grep("end", colnames(markedBounds_df), value = T)
  # end_cols <- c("end", "end_POSi", "est_end")
  for(id in levels(markedBounds_df$ID)) {
    # id <- levels(markedBounds_df$ID)[1]
    i_id <- which(levels(markedBounds_df$ID) == id)
    id_max_k <- markedBounds_df %>% filter(ID == id) %>% pull(LOH_k) %>% max()
    if(id_max_k > 0) {
      for(k in 1:id_max_k) {
        # k = 1
        # index the rows to include in the complex LOH, retain first row and
        # transfer LOH end position info from last row, recalculate length
        i_complex <- which(markedBounds_df$ID == id & markedBounds_df$LOH_k == k)
        
        homolog_lengths <- markedBounds_df[i_complex, ] %>% 
          filter(GT != "0/1") %>% 
          group_by(GT) %>% 
          summarise(l = sum(est_length)) 
        
        markedBounds_df$GT[min(i_complex)] <- homolog_lengths %>% 
          arrange(desc(l)) %>% dplyr::slice(1) %>% pull(GT)
        markedBounds_df[min(i_complex), end_cols] <- markedBounds_df[max(i_complex), end_cols]
        
        i_length <- markedBounds_df$end[max(i_complex)] - markedBounds_df$start[min(i_complex)]
        est_length <- markedBounds_df$est_end[max(i_complex)] - markedBounds_df$est_start[min(i_complex)]
        est_conv_length <- sum(homolog_lengths$l)
        markedBounds_df$length[min(i_complex)] <- i_length
        markedBounds_df$est_length[min(i_complex)] <- est_length
        markedBounds_df$est_conv_length[min(i_complex)] <- est_conv_length
        markedBounds_df <- markedBounds_df[-i_complex[2:length(i_complex)], ]
      }
    }
    print(id)
    if(i_id %% 10 == 0) {
      print(paste0(round(i_id/length(levels(markedBounds_df$ID)), 2)*100, "% done"))
    }
  }
  return(markedBounds_df)
}

MarkTerminalLOHs <- function(markedBounds_df, ancHet = LOH_SNPs) {
  # Detects terminal LOH events as those events that extend to 
  # the end of a chromosome arm without >= 1 intervening het call
  
  # markedBounds_df <- all_LOHbounds_merge_A
  if(class(markedBounds_df$ID) != "factor") {
    markedBounds_df$ID <- factor(markedBounds_df$ID)
  }
  markedBounds_df$isTerm <- F
  for (id in levels(markedBounds_df$ID)) {
    # id = "L035"
    i_id <- which(levels(markedBounds_df$ID) == id)
    id_bounds <- markedBounds_df %>% filter(ID == id)
    # if (nrow(id_bounds) > 16) {
      id_chrBnds <- ancHet %>% 
        filter(ID == id) %>% group_by(CHROM) %>%
        summarise(chr_start = min(POSi, na.rm = T), 
                  chr_end = max(POSi, na.rm = T), 
                  .groups = "drop")
      id_chrMinMax <- id_bounds %>% 
        group_by(CHROM) %>% 
        summarise(minPOSi = min(start_POSi, na.rm = T), 
                  maxPOSi = max(end_POSi, na.rm = T), .groups = "drop")
      
      id_chrMinMax$minGT <- sapply(id_chrMinMax$minPOSi, 
                                   function(x) id_bounds$GT[id_bounds$start_POSi == x])
      id_chrMinMax$maxGT <- sapply(id_chrMinMax$maxPOSi, 
                                   function(x) id_bounds$GT[id_bounds$end_POSi == x])
      id_chrMin <- id_chrMinMax %>% filter(minGT != "0/1")
      id_chrMax <- id_chrMinMax %>% filter(maxGT != "0/1")
      startTerm <- sapply(id_chrMin$minPOSi, function(x) which(id_bounds$start_POSi == x))
      endTerm <- sapply(id_chrMax$maxPOSi, function(x) which(id_bounds$end_POSi == x))
      allTerm <- unlist(c(startTerm, endTerm))
      # allTerm <- c(unlist(ifelse(length(startTerm) > 0, startTerm, list(NULL))), 
      #              unlist(ifelse(length(endTerm) > 0, endTerm, list(NULL))))
      if(length(allTerm) > 0) {
        id_bounds$isTerm[allTerm] <- T
        i_cmplxTerm <- id_bounds$isTerm == T & id_bounds$LOH_cmplx == 1
        id_bounds$isTerm[i_cmplxTerm] <- T
      }
      markedBounds_df$isTerm[markedBounds_df$ID == id] <- id_bounds$isTerm
    # }
    if(i_id %% 10 == 0) {
      print(paste0(round(i_id/length(levels(markedBounds_df$ID)), 2)*100, "% done"))
    }
  }
  return(markedBounds_df)
}

CondensedLOHdetect <- function(SNPs_df) {
  # Runs the functions EstDataBounds, MarkLOHcomplexes, MergeComplexLOHs,
  # and MarkTerminalLOHs to obtain final LOH events from genotype data
  
  all_LOHbounds <- SNPs_df %>%
    filter(Rep != "00") %>%
    filter(POSi %in% P1xP2_SNPs$POSi) %>%
    EstDataBounds(., rm_noData = T) %>% 
    MarkLOHcomplexes(., gap = 10000) %>%
    GetLOHcoordinates(., Het = T) %>%
    MergeComplexLOHs() %>% 
    MarkTerminalLOHs(ancHet = SNPs_df) %>%
    filter(GT != "0/1") %>%
    mutate(GT = factor(GT, levels = GT_levels))
  
  all_LOHbounds$start_POS <- ConvertPosIndicies(all_LOHbounds, 
                                                      pos_col = "start_POSi", index_out = "POS")
  all_LOHbounds$end_POS <- ConvertPosIndicies(all_LOHbounds, 
                                                    pos_col = "end_POSi", index_out = "POS")
  
  return(all_LOHbounds)
}

ConstructBinsDF <- function(bin_width = 1/3, bin_min = 0, bin_max = 7) {
  lower_bins <- seq(bin_min - bin_width/2, bin_max + bin_width/2, bin_width)
  upper_bins <- c(bins[-1], bin_max + 3/2 * bin_width)
  bins_df <- data.frame(bin = lower_bins, upper_bin = upper_bins)
  bins_df$label <- paste0(round(bins_df$bin, 3), " - ", round(bins_df$upper_bin, 3))
  return(bins_df)
}

CorrectLengthSurvivalBias <- function(LOHbounds_df, .log_bins_df, .n_markers,
                                      .min_bin_n = 0, .min_mean_n = 10, 
                                      refactor_IDs = F, .g_length) {
  # Takes in a set of LOH events detected across clones, the number of 
  # markers .n_markers, the genome length .g_length, and a dataframe of 
  # bins .log_bins_df.
  # Calculates the probability of detecting events of each binned length.
  # Returns a dataframe of detected and corrected LOH counts for each clone.
  
  # LOHbounds_df <- all_LOHbounds_merge_Rev %>% filter(isTerm)
  # .log_bins_df <- log_bins_df
  # .min_bin_n <- min_bin_n
  # .n_markers <- n_markers_Rev
  # .min_mean_n <- 10
  # .g_length <- g_length_eff
  
  if(refactor_IDs) {
    LOHbounds_df <- LOHbounds_df %>% 
      mutate(ID = factor(ID))
  }
  
  p_detect <- LOHbounds_df %>% 
    BinByLog10(., "est_length", bin_input = .log_bins_df, 
               .min_bin_n = .min_bin_n, .min_mean_n = .min_mean_n,
               return_hist = T, add_pseudocounts = T)
  
  p_detect$p <- 1 - (1 - (10^p_detect$bin_mean)/.g_length)^.n_markers
  p_detect <- p_detect %>% mutate(n_crct = n/p)
  crct_factor <- sum(p_detect$n_crct)/sum(p_detect$n)
  
  LOHcounts_normalized_perClone <- LOHbounds_df %>% 
    count(ID, .drop = F) %>%
    dplyr::rename(n_LOH = n) %>% 
    mutate(n_LOH_crct = n_LOH * crct_factor)

  return(LOHcounts_normalized_perClone)

}

AddUndetectedLOHbounds <- function(p_detect_in, LOHbounds_in, sub_factor = 1) {
  # Appends a table of LOH events with rows for each undetected event. Since 
  # locations of undetected events are unknown, removes location data for 
  # detected events.
  
  LOHbounds_out <- p_detect_in %>%
    mutate(n_undet = round(n_undetect * sub_factor),
           bin_length = 10^bin_mean) %>%
    rowwise() %>%
    reframe(detected = F, isTerm = F, est_start = 0, est_end = 0, est_length = rep(bin_length, n_undet)) %>%
    rbind(LOHbounds_in %>% mutate(detected = T) %>%
            select(detected, isTerm, est_start, est_end, est_length)) %>%
    arrange(est_start, est_length) %>%
    mutate(log_length = log10(est_length))
  return(LOHbounds_out)
}

CalcPerBPrate <- function(x, .n_clones = n_clones, .n_gens = n_gens, 
                          .window_bp = window_bp, na.rm = T) {
  y <- sum(x, na.rm = T) / (.n_clones * .n_gens * .window_bp)
  return(y)
}

CalcPerBPse <- function(x, .n_clones = n_clones, .n_gens = n_gens, 
                        .window_bp = window_bp, na.rm = T) {
  y <- se(x) / (.n_gens * .window_bp)
  return(y)
}

CountWindowConversions <- function(LOH_tracts, chrom_bound_in = chrom_bounds_Ref, win = 5E3, 
                                   conv_thresh = 1, fdr = 0.05, 
                                   .telo_exclude = 7.5E3, tLOH_offset = 1E4) {
  # Takes in set of LOH tracts, chromosome boundaries, and window size. Counts
  # the number of LOH tract breakpoints in each genomic window that converts to 
  # each parent, performs a binomial test, and tests significance after 
  # Benjamini-Hochberg multiple testing correction.
  
  # LOH_tracts <- all_LOH_tracts
  
  chrom_bound_in$start_te <- chrom_bound_in$start + telo_exclude
  chrom_bound_in$end_te <- chrom_bound_in$end - telo_exclude
  chrom_bound_in$length_te <- chrom_bound_in$end_te - chrom_bound_in$start_te + 1
  conv_win_df <- data.frame(NULL)
  for(ch in 1:nrow(chrom_bound_in)) {
    make_up <- round((chrom_bound_in$length_te[ch] %% window_size) / 2)
    make_up <- ifelse(make_up > window_size / 2, make_up, make_up + window_size)
    chrom_wndws_start <- c(telo_exclude, 
                           seq(from = telo_exclude + make_up, 
                               to = chrom_bound_in$length_te[ch] + telo_exclude - window_size, 
                               by = slide_interval))
    chrom_wndws_end <- c(chrom_wndws_start[2:length(chrom_wndws_start)] - 1, chrom_bound_in$length_te[ch] + telo_exclude)
  
    chrom_wndws_df <- data.frame(CHROM = as.character(chrom_bound_in$CHROM[ch]),
                                 start = chrom_wndws_start,
                                 end = chrom_wndws_end,
                                 chr_index = ch,
                                 n_P1 = 0, n_P2 = 0)
    
    conv_win_df <- rbind(conv_win_df, chrom_wndws_df)
  }

  LOH_tracts <- LOH_tracts %>% mutate(est_mid_POS = round((est_start_POS + est_end_POS)/2))
  large_term <- LOH_tracts %>% 
    rowwise() %>%
    mutate(head_large_term = est_start_POS == 1 & est_length > tLOH_offset * 2 & 
             !est_end_POS == chrom_bound_in$end[chrom_bound_in$CHROM == CHROM],
           tail_large_term = est_end_POS == chrom_bound_in$end[chrom_bound_in$CHROM == CHROM] &
             est_length > tLOH_offset * 2 & !est_start_POS == 1) %>%
    ungroup() %>%
    select(head_large_term, tail_large_term)
    
  LOH_tracts$est_mid_POS[large_term$head_large_term] <- LOH_tracts$est_end_POS[large_term$head_large_term] - tLOH_offset
  LOH_tracts$est_mid_POS[large_term$tail_large_term] <- LOH_tracts$est_start_POS[large_term$tail_large_term] + tLOH_offset
  
  for(r in 1:nrow(conv_win_df)) {
    sub_df <- LOH_tracts %>% 
      filter(CHROM == conv_win_df$CHROM[r]) %>%
      filter((est_mid_POS >= conv_win_df$start[r] & 
                est_mid_POS < conv_win_df$end[r]))
    
    conv_win_df$n_P1[r] <- sum(sub_df$GT == "0/0")
    conv_win_df$n_P2[r] <- sum(sub_df$GT == "1/1")
  }
  
  conv_win_df <- conv_win_df %>%
    mutate(nConv = n_P1 + n_P2)
  
  conv_win_df <- conv_win_df %>%
    filter(nConv >= conv_thresh) %>%
    rowwise() %>%
    mutate(p_binom = pbinom(ifelse(n_P1 <= n_P2, n_P1, n_P2), nConv, 0.5, lower.tail = T)) %>% 
    BHcorrection(., p_col = "p_binom", FDR = fdr) %>%
    ungroup() %>%
    mutate(neg_log_p = -log10(p_binom),
           f_P1 = n_P1/nConv)
  
  conv_win_df$POSi <- conv_win_df %>% mutate(POS = (start + end)/2) %>% ConvertPosIndicies()
  return(conv_win_df)
}


perm_test <- function(df_in, cat_var, cat_names = NULL, response_var, test_stat = mean, 
                      n_perms = 10000, .alpha = 0.05, alt_hyp = "two-tailed", paired = F, ID_col = "ID",
                      rtrn = "p_df", include_matrix = F) {
  # Performs permutation test
  
  # df_in = LOHbounds_sub[LOHbounds_sub$hybrid == x,]
  # cat_var = "isTerm", response_var = "log_length"
  # n_perms = 100, test_stat = median
  
  # Ensure df_in is a data.frame
  df_in <- as.data.frame(df_in)

  # Ensure cat_var is a factor with no spurious levels
  df_in[, cat_var] <- factor(df_in[, cat_var])
  # df_in[, cat_var] <- droplevels(df_in[, cat_var])
  row.names(df_in) <- NULL
  # Create category name objects from "cat_names" or the first two levels of the "cat_var"
  if (!is.null(cat_names)) {
    cat1 <- cat_names[1]
    cat2 <- cat_names[2]
  } else {
    cat1 <- levels(df_in[, cat_var])[1]
    cat2 <- levels(df_in[, cat_var])[2]
  }
  # Indices of each category
  cat1_i <- df_in[, cat_var] == cat1
  cat2_i <- df_in[, cat_var] == cat2
  # remove levels not in cat_names
  df_in <- df_in[cat1_i | cat2_i, ]
  # Update indicies of each category
  cat1_i <- df_in[, cat_var] == cat1
  cat2_i <- df_in[, cat_var] == cat2
  # Create a vector of the categorical variables to index and shuffle
  cat_v <- as.vector(df_in[, cat_var])
  # Create empty premutation matrix
  dist_matrix <- matrix(nrow = n_perms, ncol = 2, dimnames = list(rows = NULL, cols = c("Trial", "Value")))
  
  if (is.function(test_stat)) {
    obs_val <- test_stat(df_in[cat2_i, response_var]) - test_stat(df_in[cat1_i, response_var])
  } 
  if (is.character(test_stat)) {
    if (test_stat == "chisq") {
      obs_val <- chisq.test(x = df_in[cat1_i, response_var], y = df_in[cat2_i, response_var])$statistic[[1]]
    } else if (test_stat == "chisq_hist") {
      count_1 <- df_in[cat1_i, response_var] %>% table(., dnn = list("n_rVar")) %>% as.data.frame(., responseName = "count")
      count_1$n_rVar <- levels(count_1$n_rVar)[count_1$n_rVar] %>% as.numeric()
      count_2 <- df_in[cat2_i, response_var] %>% table(., dnn = list("n_rVar")) %>% as.data.frame(., responseName = "count")
      count_2$n_rVar <- levels(count_2$n_rVar)[count_2$n_rVar] %>% as.numeric()
      n_rVar_seq <- list(min(c(count_1$n_rVar, count_2$n_rVar)):max(c(count_1$n_rVar, count_2$n_rVar)))
      names(n_rVar_seq) <- "n_rVar"
      count_1 <- merge(count_1, n_rVar_seq, by = "n_rVar", all = T, suffixes = c("1"))
      count_1_2 <- merge(count_1, count_2, by = "n_rVar", all = T, suffixes = c("1", "2"))
      count_1_2[is.na(count_1_2)] <- 0
      obs_val <- chisq.test(x = count_1_2$count1, y = count_1_2$count2)$statistic[[1]]
    } else if (test_stat == "t.test") {
      if (alt_hyp == "two-tailed"){
        alt = "two.sided"
      } else {
        alt = alt_hyp
      }
      obs_val <- t.test(x = df_in[cat1_i, response_var], y = df_in[cat2_i, response_var], 
                        alternative=alt, conf.level = 1-.alpha)$statistic[[1]]
      
    } else if (test_stat == "cor.test") {
      obs_val <- cor.test(x = df_in[cat1_i, response_var], 
                          y = df_in[cat2_i, response_var])$estimate[[1]]
      
    } else if (grepl("other", test_stat)) {
      
      .method <- str_split_i(test_stat, "other_", 2)
      
      CountToStatTest <- function(factor_value_df, method = "Zscore") {
        # factor_value_df <- df_shuff
        if(grepl("fisher", method)) {
          fisher_result <- factor_value_df %>%
            table() %>% 
            fisher.test()
          
          return(fisher_result$p.value)
          
        } else if(grepl("chi", method)) {

          chisq_result <- factor_value_df %>%
            table() %>% 
            chisq.test()
          
          return(chisq_result$statistic)
          
        } else if(grepl("Z", method)) {
          
          binom_input <- factor_value_df %>%
            table() %>% 
            data.frame() %>%
            group_by(across(all_of(cat_var))) %>%
            mutate(sum = sum(Freq)) %>%
            ungroup() %>%
            slice(1:2)
          
          BinomZscore <- function(binom_input) {
            n_x <- binom_input$sum[1]
            n_y <- binom_input$sum[2]
            p_x <- binom_input$Freq[1] / n_x
            p_y <- binom_input$Freq[2] / n_y

            Z <- (p_x - p_y) / sqrt((p_x * (1 - p_x) / n_x) + (p_y * (1 - p_y) / n_y))
            
          return(Z)
          }
          
          BinomZscore(binom_input)
          
        } else {
          print("input not recognized")
        }
      }
      
      obs_val <- CountToStatTest(df_in, .method)
      
    } else {
      print("test_stat not recognized")
      stop()
    }
  }

  # Perform permutation by shuffling categorical names among response values
  for (p in 1:n_perms) {
    # p = 1
    if(paired) {
      
      df_in_wide <- df_in %>% select(all_of(c(ID_col, cat_var, response_var))) %>% 
        pivot_wider(names_from = all_of(cat_var), values_from = all_of(response_var)) %>%
        filter(!apply(is.na(.[, 2:3]), function(x) any(x), MARGIN = 1))
      
      i_swap <- sample(c(F, T), nrow(df_in_wide), replace = T)
      
      swap_1 <- df_in_wide[i_swap, 2]
      swap_2 <- df_in_wide[i_swap, 3]
      
      df_in_wide[i_swap, 3] <- swap_1
      df_in_wide[i_swap, 2] <- swap_2
      
      df_shuff <- df_in_wide %>% 
        pivot_longer(cols = -all_of(ID_col), names_to = cat_var, values_to = response_var) %>% 
        data.frame()
      
    } else {
      df_shuff <- df_in
      df_shuff[, cat_var] <- df_in[sample(1:nrow(df_in), nrow(df_in), replace = F), cat_var]
      
    }
    
    # cat_v_shuff <- cat_v[sample(1:length(cat_v), length(cat_v), replace = F)]
    cat1_shuff_i <- df_shuff[, cat_var] == cat1
    cat2_shuff_i <- df_shuff[, cat_var] == cat2
    
    if (is.function(test_stat)) {
      shuff_val <- test_stat(df_shuff[cat1_shuff_i, response_var]) - test_stat(df_shuff[cat2_shuff_i, response_var])
    }
    if (is.character(test_stat)) {
      if (test_stat == "chisq") {
        shuff_val <- chisq.test(x = df_shuff[cat1_shuff_i, response_var], 
                                y = df_shuff[cat2_shuff_i, response_var])$statistic[[1]]
      } else if (test_stat == "chisq_hist") {
        count_1 <- df_shuff[cat1_shuff_i, response_var] %>% table(., dnn = list("n_rVar")) %>% as.data.frame(., responseName = "count")
        count_1$n_rVar <- levels(count_1$n_rVar)[count_1$n_rVar] %>% as.numeric()
        count_2 <- df_shuff[cat2_shuff_i, response_var] %>% table(., dnn = list("n_rVar")) %>% as.data.frame(., responseName = "count")
        count_2$n_rVar <- levels(count_2$n_rVar)[count_2$n_rVar] %>% as.numeric()
        n_rVar_seq <- list(min(c(count_1$n_rVar, count_2$n_rVar)):max(c(count_1$n_rVar, count_2$n_rVar)))
        names(n_rVar_seq) <- "n_rVar"
        count_1 <- merge(count_1, n_rVar_seq, by = "n_rVar", all = T, suffixes = c("1"))
        count_1_2 <- merge(count_1, count_2, by = "n_rVar", all = T, suffixes = c("1", "2"))
        count_1_2[is.na(count_1_2)] <- 0
        shuff_val <- chisq.test(x = count_1_2$count1, y = count_1_2$count2)$statistic[[1]]
      } else if (test_stat == "t.test") {
        shuff_val <- t.test(x = df_shuff[cat1_shuff_i, response_var], y = df_shuff[cat2_shuff_i, response_var], 
                            alternative=alt, conf.level = 1-.alpha)$statistic[[1]]
      } else if (test_stat == "cor.test") {
        shuff_val <- cor.test(x = df_shuff[cat1_shuff_i, response_var], 
                            y = df_shuff[cat2_shuff_i, response_var])$estimate[[1]]
        
      } else if (grepl("other", test_stat)) {
        # df_shuff <- df_in
        # df_shuff[, 1] <- df_in[sample(1:nrow(df_in), nrow(df_in), replace = F), 1]
        shuff_val <- CountToStatTest(df_shuff, method = .method)
        
      }
    }
    dist_matrix[p, 1] <- p
    dist_matrix[p, 2] <- shuff_val
  }
  # Calculate critical value from permuted data and alpha level according to chosen alternative
  # hypothesis
  if (alt_hyp == "two-tailed") {
    crit_val1 <- sort(dist_matrix[,2], decreasing = T)[floor(n_perms*.alpha/2)]
    crit_val2 <- sort(dist_matrix[,2], decreasing = F)[floor(n_perms*.alpha/2)]
    crit_val <- mean(abs(c(crit_val1, crit_val2)))
    reject_null <- abs(obs_val) > crit_val
    p_val <- 1 - sum(abs(obs_val) > abs(dist_matrix[,2]))/n_perms
  } 
  if (alt_hyp == "greater") {
    crit_val <- sort(dist_matrix[,2], decreasing = T)[floor(n_perms*.alpha)]
    reject_null <- obs_val > crit_val
    p_val <- 1 - sum(obs_val > dist_matrix[,2])/n_perms
  }
  if (alt_hyp == "lesser") {
    crit_val <- sort(dist_matrix[,2], decreasing = F)[floor(n_perms*.alpha)]
    reject_null <- obs_val < crit_val
    p_val <- 1 - sum(obs_val < dist_matrix[,2])/n_perms
  }
  # Calculate p-value as the proportion of the distribution as or more extreme than 
  # the observed data
  # p_val <- 1 - sum(abs(obs_val) > abs(dist_matrix[,2]))/n_perms
  
  # Place all values into list for outpu
  if(include_matrix) {
    results_list <- list(obsvStat = obs_val, 
                         critVal = crit_val, 
                         pVal = p_val,
                         rejectNull = reject_null, 
                         permMatrix = as.data.frame(dist_matrix))
  } else {
    results_list <- list(obsvStat = obs_val, 
                         critVal = crit_val, 
                         pVal = p_val,
                         rejectNull = reject_null)
  }
  
  if(rtrn == "p_df") {
      df_out <- data.frame(p_value = results_list[[3]])
      return(df_out)
    } else if(rtrn == "p") {
      return(results_list[[3]])
    } else {
    return(results_list)
  }
  
}

UniqueCombos <- function(x, y) {
  n_x <- length(x)
  n_y <- length(y)
  
  combo_end <- seq(n_y, (n_y * n_x - 1), n_y)
  combo_start <- seq(2, max(combo_end), (n_y + 1))
  
  i_combos <- mapply(function(x, y) seq(x, y, 1), combo_start, combo_end)[1:11] %>% unlist()
  
  unique_combos <- expand.grid(x, y)[i_combos, ]
  return(unique_combos)
}

OperateByCombo <- function(df_in, factor_col, value_col, combo, .test_stat = fisher.test) {
  # Takes a data.frame with a single set of entries for each factor
  # and a data.frame of all desired combinations of factors. 
  # Returns a dataframe of combos and the result of .test_stat
  
  # df_in <- LOHlengths_sub
  df_cnms <- c(factor_col, value_col)
  df_in <- df_in[, df_cnms]
  colnames(df_in) <- c("factor_col", "value_col")
  combo <- str_split(combo, ":", simplify = T)
  c_1 <- as.character(combo[1, 1])
  c_2 <- as.character(combo[1, 2])
  c_12 <- paste0(c_1, " ", c_2)
  df_sub <- df_in %>% filter(hybrid %in% c(c_1, c_2)) %>% mutate(factor_col = as.character(factor_col))
  test_result <- df_in %>%
    table() %>% 
    .test_stat()
  
  test_output <- data.frame(c_1 = c_1, c_2 = c_2, combo = c_12, p_value = test_result$p.value)
  colnames(test_output)[1:2] <- paste0(df_cnms[1], "_", 1:2)
  return(test_output)
  
}

PermTestCombo <- function(df, factor_col, value_col, combo, .test_stat = median, .n_perms = 1E4, diff_only = F, diff_type = "abs") {
  # Takes a data.frame with a single set of entries for each factor
  # and a data.frame of all desired combinations of factors
  # Returns a dataframe of combos and the result of .test_stat
  
  # df <- LOH_perm_input
  df_cnms <- c(factor_col, value_col)
  df <- df[, df_cnms]
  colnames(df) <- c("factor_col", "value_col")
  combo <- str_split(combo, ":", simplify = T)
  c_1 <- as.character(combo[1, 1])
  c_2 <- as.character(combo[1, 2])
  c_12 <- paste0(c_1, " ", c_2)
  df_sub <- df %>% filter(factor_col %in% c(c_1, c_2))
  
  if(grepl("abs", diff_type)) {
    combo_diff <- .test_stat(df_sub %>% filter(factor_col == c_2) %>% pull(value_col)) - 
      .test_stat(df_sub %>% filter(factor_col == c_1) %>% pull(value_col))
    
  } else if(grepl("f", diff_type)) {
    c_2_ts <- .test_stat(df_sub %>% filter(factor_col == c_2) %>% pull(value_col))
    c_1_ts <- .test_stat(df_sub %>% filter(factor_col == c_1) %>% pull(value_col))
    combo_diff <- c_2_ts / c_1_ts
    
  } else if(grepl("p", diff_type)) {
    c_2_ts <- .test_stat(df_sub %>% filter(factor_col == c_2) %>% pull(value_col))
    c_1_ts <- .test_stat(df_sub %>% filter(factor_col == c_1) %>% pull(value_col))
    combo_diff <- (c_2_ts - c_1_ts) / c_1_ts
  }
  
  if(!diff_only) {
  p_value <- perm_test(df_sub, cat_var = "factor_col", response_var = "value_col", 
                       test_stat = .test_stat, n_perms = .n_perms)
  
  test_output <- data.frame(c_1 = c_1, c_2 = c_2, combo = c_12, diff = combo_diff, p_value = p_value)
  } else {
    test_output <- data.frame(c_1 = c_1, c_2 = c_2, combo = c_12, diff = combo_diff)
  }
  colnames(test_output)[1:2] <- paste0(df_cnms[1], "_", 1:2)
  
  return(test_output)
}


GetLOHcoordinates <- function(POSi_df, tLOH_offset = 10000, 
                              chrom_bound_in = chrom_bounds_Ref, ..centrom_df = centrom_df) {
  # Calculates the positions of LOH event breakpoints and their locations relative
  # to chromosome centromeres and telomeres
  
  # POSi_df <- all_LOHbounds_merge_Rev
  POSi_df$est_start_POS <- ConvertPosIndicies(POSi_df, pos_col = "est_start", index_out = "POS")
  POSi_df$est_end_POS <- ConvertPosIndicies(POSi_df, pos_col = "est_end", index_out = "POS")
  
  POSi_df$dist_cent_start <- ChromosomeCoordinates(POSi_df, POSi_col = "est_start", .centrom_df = ..centrom_df) %>% 
    pull(dist_cent)
  POSi_df$dist_cent_end <- ChromosomeCoordinates(POSi_df, POSi_col = "est_end", .centrom_df = ..centrom_df) %>% 
    pull(dist_cent)
  
  POSi_df <- POSi_df %>% mutate(est_mid_POS = (est_start_POS + est_end_POS)/2)
  
  POSi_df$ID_CHROM <- paste0(POSi_df$ID, "_", POSi_df$CHROM)
  
  i_Term <- POSi_df$isTerm
  i_large_term <- i_Term & POSi_df$est_length >= 2 * tLOH_offset
  head_term <- POSi_df$dist_cent_start < 0 & POSi_df$dist_cent_end < 0
  # tail_term <- POSi_df$dist_cent_start > 0 & POSi_df$dist_cent_end > 0
  cross_h_term <- POSi_df$dist_cent_start < 0 & POSi_df$dist_cent_end > 0
  cross_ID_CHROM <- POSi_df[i_Term & cross_h_term, ] %>% pull(ID_CHROM)
  # cross_ID_CHROM <- POSi_df[i_Term & cross_h_term & !i_wh_chrom, ] %>% pull(ID_CHROM)
  
  cross_h_term_ID <- POSi_df %>%
    ungroup() %>%
    filter(i_large_term) %>%
    # mutate(ID_CHROM = paste0(ID, "_", CHROM)) %>% 
    filter(ID_CHROM %in% cross_ID_CHROM) %>% 
    distinct(ID_CHROM, .keep_all = T) %>% 
    group_by(ID_CHROM) %>%
    summarise(head_term = ifelse(est_start_POS == 1, T, F))
  
  # Overwrite breakpoint POS for terminal events, which are estimated to be
  # tLOH_offset bp inside of the telomere-distal boundary
  # Correct POS for terminal LOH that do not cross the centromere
  POSi_df$est_mid_POS[i_large_term] <- ifelse(head_term[i_large_term], 
                                              POSi_df$est_end_POS[i_large_term] - tLOH_offset, 
                                              POSi_df$est_start_POS[i_large_term] + tLOH_offset)
  
  # Correct POS for terminal LOH that do cross the centromere
  i_crct <- i_large_term & cross_h_term
  # i_crct <- i_Term & cross_h_term & !i_wh_chrom
  
  POSi_df$est_mid_POS[i_crct][cross_h_term_ID$head_term] <- 
    POSi_df$est_end_POS[i_crct][cross_h_term_ID$head_term] - tLOH_offset
  POSi_df$est_mid_POS[i_crct][!cross_h_term_ID$head_term] <- 
    POSi_df$est_start_POS[i_crct][!cross_h_term_ID$head_term] + tLOH_offset
  POSi_df$est_mid <- ConvertPosIndicies(POSi_df, pos_col = "est_mid_POS", index_out = "POSi")
  POSi_df$dist_cent_mid <- ChromosomeCoordinates(POSi_df, POSi_col = "est_mid") %>% 
    pull(dist_cent)
  
  # Absolute distance from end of Chr. arm
  POSi_df$dist_term <- 0
  i_cent_neg <- POSi_df$dist_cent_mid < 0
  POSi_df$dist_term[i_cent_neg] <- POSi_df$est_mid_POS[i_cent_neg]
  POSi_df$dist_term[!i_cent_neg] <- OperateByFactorMatch(chrom_bound_in[, c("CHROM", "end")],
                                                         POSi_df[!i_cent_neg, c("CHROM", "est_mid")],
                                                         .fun = function(x, y) x - y)
  # Fractional distance from centromere
  POSi_df$fract_dist <- 0
  POSi_df$fract_dist[i_cent_neg] <- OperateByFactorMatch(chrom_arms[, c("CHROM", "arm_1_cent")],
                                                         POSi_df[i_cent_neg, c("CHROM", "dist_cent_mid")],
                                                         .fun = function(x, y) y/x)  
  POSi_df$fract_dist[!i_cent_neg] <- OperateByFactorMatch(chrom_arms[, c("CHROM", "arm_2_cent")],
                                                          POSi_df[!i_cent_neg, c("CHROM", "dist_cent_mid")],
                                                          .fun = function(x, y) y/x)  
  
  POSi_df$dist_cent_mid_abs <- POSi_df$dist_cent_mid %>% round() %>% abs()
  POSi_df$CHROM_arm <- paste0(POSi_df$CHROM, "_", ifelse(POSi_df$dist_cent_mid <= 0, "L", "R")) %>%
    factor(., paste0(rep(str_pad(1:16, 2, pad = "0"), each = 2), "_", rep(c("L", "R"), 16)))
  
  POSi_df$type <- factor(ifelse(POSi_df$isTerm, "Terminal", "Interstitial"))
  
  return(POSi_df)
}

SliderCalc <- function(df_in, data_col = NA, index_col = NA, factor_col = NA, 
                       window_size, slide_interval, chrom_win = F, 
                       chrom_bound_in = chrom_bounds_Ref, telo_exclude = 1E4,
                       summary_stat, ...) {
  ## Takes in a dataframe containing a column of data values to be summarized 
  ## within a window, an optional column of alternate indicies to apply the 
  ## sliding window to, and a statistic to calculate within each window.
  ## Outputs a new dataframe with the summarised values and window indicies. 
  ## The "summary_stat" can be one of the base R stats such as mean(),
  ## median(), min(), ect. which operates on a vector and outputs
  ## a single value
  
  # df_in <- POSi_data_in %>% mutate(bp = 1, POSi = est_mid)
  # if(class(df_in) != "data.frame") {
    df_in <- as.data.frame(df_in)
  # }
  ### populate default parameters ---------------------------------------------
  if(missing("slide_interval")) {
    slide_interval <- window_size
  } 
  if(is.na(index_col)) { 
    pos_min <- 1
    pos_max <- nrow(df_in)
  } else if(index_col == "POS") {
    chrom_win <- T
    pos_min <- min(df_in[, index_col]) 
    chrom_min <- chrom_bound_in$CHROM[which.min(chrom_bound_in$length)]
    pos_max <- max(df_in[df_in$CHROM == chrom_min, index_col]) 
  } else {
    pos_min <- min(df_in[, index_col])
    pos_max <- max(df_in[, index_col])
  }
  ### Create windows ----------------------------------------------------------
  # . If chrom_win = T, makes windows according to #
  # chromosome boundaries and window_size
  # Otherwise, makes windows according to min and max positions and window_size
  if(class(window_size) == "data.frame") { 
    i_s <- grep("start", colnames(window_size), ignore.case = T)
    i_e <- grep("end", colnames(window_size), ignore.case = T)
    i_c <- grep("chr", colnames(window_size), ignore.case = T)
    start_index <- window_size[, i_s]
    end_index <- window_size[, i_e]
    if(length(i_c) != 0){
      chr_name <-  window_size[, i_c]
    }
  } else {
    if(sum(pos_max < window_size | pos_max < slide_interval) != 0) {
      return("Window too big for data")
    }
    if(chrom_win) {
      df_in$CHROM <- factor(df_in$CHROM)
      # gen_wndws_df <- data.frame(NULL)
      start_index <- c()
      end_index <- c()
      chr_index <- c()
      chr_window_df <- data.frame(NULL)
      # For per chrom windows, get window boundary indicies by constructing
      # the window sizes according to window_size moving at slide_interval.
      # Then whatever difference there is between the last window and the 
      # chrom end is redistributed evenly as gaps at both ends of the chrom 
      if(telo_exclude * 2 < (min(chrom_bound_in$length) - window_size + slide_interval)) {
        chrom_bound_in$start_te <- chrom_bound_in$start + telo_exclude
        chrom_bound_in$end_te <- chrom_bound_in$end - telo_exclude
        chrom_bound_in$length_te <- chrom_bound_in$end_te - chrom_bound_in$start_te + 1
      } else {
        chrom_bound_in$start_te <- chrom_bound_in$start
        chrom_bound_in$end_te <- chrom_bound_in$end
        chrom_bound_in$length_te <- chrom_bound_in$end_te
      }
      if(index_col == "POS") {
        for(ch in 1:nrow(chrom_bound_in)) {
          # ch = 1
          chrom_wndws_start <- c(seq(from = 1, 
                                     to = chrom_bound_in$length_te[ch], 
                                     by = slide_interval))
          chrom_wndws_end <- chrom_wndws_start + window_size - 1
          make_up <- (max(chrom_wndws_end) - chrom_bound_in$length_te[ch]) / 
                                                (length(chrom_wndws_end) - 1)
          offsets <- round(cumsum(rep(make_up, (length(chrom_wndws_end) - 1))))
          chrom_wndws_start[-1] <- chrom_wndws_start[-1] - offsets
          chrom_wndws_end[-1] <- chrom_wndws_end[-1] - offsets
          chrom_chr <- rep(ch, length(chrom_wndws_start))
          start_index <- c(start_index, chrom_wndws_start)
          end_index <- c(end_index, chrom_wndws_end)
          chr_index <- c(chr_index, chrom_chr)
        }
        chr_name <- str_pad(chr_index, width = 2, pad = "0")
        chr_window_df <- data.frame(CHROM = chr_name, 
                                    start = start_index, end = end_index, 
                                    chr_index = chr_index)
      } else if(index_col == "POSi") {
        for(ch in 1:nrow(chrom_bound_in)) {
          # ch = 1
          if(window_size == slide_interval) {
            make_up <- round((chrom_bound_in$length_te[ch] %% window_size) / 2)
            make_up <- ifelse(make_up > window_size / 2, make_up, make_up + window_size)
            chrom_wndws_start <- c(chrom_bound_in$start_te[ch], 
                                   seq(from = chrom_bound_in$start_te[ch] + make_up, 
                                       to = chrom_bound_in$end_te[ch] - window_size, 
                                       by = slide_interval))
            chrom_wndws_end <- c(chrom_wndws_start[2:length(chrom_wndws_start)] - 1, chrom_bound_in$end_te[ch])
          } else {
            make_up <- round((chrom_bound_in$length_te[ch] %% slide_interval) / 2)
            make_up <- ifelse(make_up > slide_interval / 2, make_up, make_up + slide_interval)
            chrom_wndws_start <- c(chrom_bound_in$start_te[ch], 
                                   seq(from = chrom_bound_in$start_te[ch] + make_up, 
                                       to = chrom_bound_in$end_te[ch] - window_size, 
                                       by = slide_interval))
            chrom_wndws_end <- c(chrom_wndws_start[2:length(chrom_wndws_start)] - 1 + window_size - slide_interval, chrom_bound_in$end_te[ch])
          }
          
          # chrom_wndws_end <- chrom_wndws_start + window_size - 1
          # chrom_wndws_end[1] <- chrom_bound_in$start_te[ch] + make_up - 1
          # chrom_wndws_end[length(chrom_wndws_end)] <- chrom_bound_in$end_te[ch]
          chrom_wndws_df <- data.frame(CHROM = as.character(chrom_bound_in$CHROM[ch]),
                                       start = chrom_wndws_start,
                                       end = chrom_wndws_end,
                                       chr_index = ch)
          
          chr_window_df <- rbind(chr_window_df, chrom_wndws_df)
      }
      } else {
        print("Chromosome windows must be index POS or POSi")
      }
    } else {
      chr_window_df <- data.frame(start = seq(from = pos_min, to = pos_max, by = slide_interval), 
                                  end = start_index + window_size - 1)
    } 
  }
  ## Calculate summary_stat for each window -----------------------------------
  if(is.na(factor_col)) {
    if(is.na(index_col)) {
      pos_idx <- 1:nrow(df_in)
      win_smry <- c()
      n_vec <- c()
      for (w in seq_along(start_index)) {
        # w = 18
        win_i <- pos_idx >= start_index[w] & pos_idx <= end_index[w]
        n_ele <- sum(win_i)
        win_smry <- c(win_smry, summary_stat(df_in[win_i, data_col], na.rm = T))
        n_vec <- c(n_vec, n_ele)
      }
      slider_out <- data.frame(start = start_index, end = end_index, 
                               n_elements = n_vec, value = win_smry)
      colnames(slider_out)[4] <- data_col
    } else if(index_col == "POS") {
      win_smry <- c()
      n_vec <- c()
      for (w in 1:nrow(chr_window_df)) {
        # w = 1
        win_i <- df_in[, index_col] >= chr_window_df$start[w] & 
          df_in[, index_col] <= chr_window_df$end[w] & 
          df_in$CHROM == chr_window_df$CHROM[w]
        n_ele <- sum(win_i)
        win_smry <- c(win_smry, summary_stat(df_in[win_i, data_col], na.rm = T))
        n_vec <- c(n_vec, n_ele)
      }
      slider_out <- cbind(chr_window_df[, -4], n_elements = n_vec, value = win_smry)
      colnames(slider_out)[5] <- data_col
    } else {
      pos_idx <- df_in[, index_col]
      win_smry <- c()
      n_vec <- c()
      for (w in 1:nrow(chr_window_df)) {
        # w = 2
        win_i <- df_in[, index_col] >= chr_window_df$start[w] & 
          df_in[, index_col] < chr_window_df$end[w] & 
          df_in$CHROM == chr_window_df$CHROM[w]
        n_ele <- sum(win_i)
        win_smry <- c(win_smry, summary_stat(df_in[win_i, data_col], na.rm = T))
        n_vec <- c(n_vec, n_ele)
      }
      if(chrom_win) {
        slider_out <- data.frame(start = chr_window_df$start, 
                                 end = chr_window_df$end, 
                                 CHROM = chr_window_df$CHROM,
                                 n_elements = n_vec, value = win_smry)
        colnames(slider_out)[5] <- data_col
      } else {
        slider_out <- data.frame(start = start_index, end = end_index, 
                                 n_elements = n_vec, value = win_smry)
        colnames(slider_out)[4] <- data_col
      }
    }
    return(slider_out)
  }
  else {
    if(!is.factor(df_in[, factor_col])) {
    df_in[, factor_col] <- factor(df_in[, factor_col])
    }
    slider_out <- data.frame(NULL)
    for (fctr in levels(df_in[, factor_col])) {
      # fctr <- "H_A01"
      df_sub <- subset(df_in, df_in[, factor_col] == fctr)
      if(missing("index_col")) {
        pos_idx <- 1:nrow(df_sub)
        win_smry <- c()
        n_vec <- c()
        for (w in seq_along(start_index)) {
          # w = 18
          win_i <- pos_idx >= start_index[w] & pos_idx <= end_index[w]
          n_ele <- sum(win_i)
          win_smry <- c(win_smry, summary_stat(df_sub[win_i, data_col], na.rm = T))
          n_vec <- c(n_vec, n_ele)
        }
        smry_df <- data.frame(factor_col = f, start = start_index, end = end_index, 
                              n_elements = n_vec, value = win_smry)
        colnames(smry_df)[c(1, 5)] <- c(factor_col, data_col)
      } else if(index_col == "POS") {
        win_smry <- c()
        n_vec <- c()
        for (w in 1:nrow(chr_window_df)) {
          # w = 2
          win_i <- df_sub[, index_col] >= chr_window_df$start[w] & 
            df_sub[, index_col] <= chr_window_df$end[w] & 
            df_sub$CHROM == chr_window_df$CHROM[w]
            n_ele <- sum(win_i)
            win_smry <- c(win_smry, summary_stat(df_sub[win_i, data_col], na.rm = T))
            n_vec <- c(n_vec, n_ele)
        }
        smry_df <- cbind(factor_col = fctr, chr_window_df[, -4], n_elements = n_vec, value = win_smry)
        colnames(smry_df)[c(1, 6)] <- c(factor_col, data_col)
      } else {
        pos_idx <- df_sub[, index_col]
        win_smry <- c()
        n_vec <- c()
        for (w in 1:nrow(chr_window_df)) {
          # w = 1
          win_i <- pos_idx >= chr_window_df$start[w] & pos_idx <= chr_window_df$end[w]
          n_ele <- sum(win_i)
          win_smry <- c(win_smry, summary_stat(df_sub[win_i, data_col], na.rm = T))
          n_vec <- c(n_vec, n_ele)
        }
        if(chrom_win) {
          smry_df <- data.frame(factor_col = fctr, 
                                CHROM = chr_window_df$CHROM,
                                start = chr_window_df$start, 
                                end = chr_window_df$end,
                                n_elements = n_vec, 
                                value = win_smry)
          colnames(smry_df)[c(1, 6)] <- c(factor_col, data_col)
          
        } else {
          smry_df <- data.frame(factor_col = fctr, start = start_index, end = end_index, 
                                n_elements = n_vec, value = win_smry)
          colnames(smry_df)[c(1, 5)] <- c(factor_col, data_col)
        }
      }
      slider_out <- rbind(slider_out, smry_df)
    }
    if(chrom_win) {
      slider_out$CHROM <- factor(slider_out$CHROM)
    }
    return(slider_out)
  }
}

LOHrateSW <- function(t_pos_df, by_GT = F, win = 5E4, slide_dist = 5E4, 
                      chrom_df = chrom_bounds_Ref, telo_exclude = 1E4, 
                      rm_zero_valids = F, require_hets = T, sampled_POSi = NULL,
                      marker_extent = 1E3) {
  # Calculates the LOH conversion rate within genomic windows
  # t_pos_df is a dataframe of genotype tracts from EstDataBounds
  # or LOH events from CondensedLOHdetect

  # t_pos_df <- POSi_data_wHet %>% filter(ID == "F_A01")
  if(!any(grepl("value", colnames(t_pos_df)))){
    if(!is.factor(t_pos_df$GT)) {
      t_pos_df$GT <- factor(t_pos_df$GT, c("0/0", "0/1", "1/1"))
    }
    t_pos_df$value <- as.numeric(t_pos_df$GT)
  }
  if(require_hets & sum(t_pos_df$value == 2) == 0 & is.null(sampled_POSi)) {
    print("Heterozygous markers required for analysis")
    stop()
  }
  if (is.numeric(win)) {
    gen_wndws_df <- data.frame(NULL)
    if(telo_exclude * 2 < (min(chrom_df$length) - win + slide_dist)) {
      chrom_df$start_te <- chrom_df$start + telo_exclude
      chrom_df$end_te <- chrom_df$end - telo_exclude
      chrom_df$length_te <- chrom_df$end_te - chrom_df$start_te + 1
    }
    if(slide_dist == win) {
    for(ch in 1:nrow(chrom_df)) {
      # ch = 1
      make_up <- round((chrom_df$length_te[ch] %% win) / 2)
      make_up <- ifelse(make_up > win / 2, make_up, make_up + win)
      chrom_wndws_start <- c(chrom_df$start_te[ch], 
                             seq(from = chrom_df$start_te[ch] + make_up, 
                                  to = chrom_df$end_te[ch] - win, 
                                  by = slide_dist))
      
      chrom_wndws_end <- c(chrom_wndws_start[2:length(chrom_wndws_start)] - 1, chrom_df$end_te[ch])
      chrom_wndws <- data.frame(start_POSi = chrom_wndws_start, end_POSi = chrom_wndws_end)
      chrom_wndws_df <- data.frame(start_POSi = chrom_wndws$start_POSi,
                                   end_POSi = chrom_wndws$end_POSi,
                                   CHROM = as.character(chrom_df$CHROM[ch]),
                                   start_POS = chrom_wndws$start_POSi - chrom_df$start[ch] + 1,
                                   end_POS = chrom_wndws$end_POSi - chrom_df$start[ch] + 1)
      gen_wndws_df <- rbind(gen_wndws_df, chrom_wndws_df)
    }
    } else {
      for(ch in 1:nrow(chrom_df)) {
        # ch = 1
        make_up <- round(((chrom_df$length_te[ch] - win) %% slide_dist) / 2)
        make_up <- ifelse(make_up > slide_dist / 2, make_up, make_up + slide_dist)
        # Starting indicies - first window abuts start of chromosome, next window
        # is shifted either to the right by make_up/2
        chrom_wndws_start <- c(chrom_df$start_te[ch], 
                               seq(from = chrom_df$start_te[ch] + make_up - 1, 
                                   to = chrom_df$end_te[ch] - win - make_up, 
                                   by = slide_dist),
                               chrom_df$end_te[ch] - win)
        
        chrom_wndws_end <- chrom_wndws_start + win
        chrom_wndws <- data.frame(start_POSi = chrom_wndws_start, end_POSi = chrom_wndws_end)
        chrom_wndws_df <- data.frame(start_POSi = chrom_wndws$start_POSi,
                                     end_POSi = chrom_wndws$end_POSi,
                                     CHROM = as.character(chrom_df$CHROM[ch]),
                                     start_POS = chrom_wndws$start_POSi - chrom_df$start[ch] + 1,
                                     end_POS = chrom_wndws$end_POSi - chrom_df$start[ch] + 1)
        gen_wndws_df <- rbind(gen_wndws_df, chrom_wndws_df)
      }
    }
  } else {
    if (win == "CHROM") {
      # win = "CHROM"
      gen_wndws_df <- data.frame(start_POSi = chrom_df[, "start"],
                                 end_POSi = chrom_df[, "end"],
                                 CHROM = as.character(chrom_df$CHROM),
                                 start_POS = 1,
                                 end_POS = chrom_df[, "length"],)
      
    } else if (win == "CHROM/3") {
      gen_wndws_df <- data.frame(NULL)
      ch_len <- chrom_df$length
      for(ch in 1:16) {
        # ch = 2
        chrom_wndws_start <- c(chrom_df[ch, 1],
                         chrom_df[ch, 1] + ceiling(ch_len[ch]/3), 
                         chrom_df[ch, 1] + ceiling(ch_len[ch]*2/3))
        chrom_wndws_end <- c((chrom_wndws_start[-1] - 1),chrom_df$end[ch])
        chrom_wndws <- data.frame(start_POSi = chrom_wndws_start, end_POSi = chrom_wndws_end)
        chrom_wndws_df <- data.frame(start_POSi = chrom_wndws$start_POSi,
                                     end_POSi = chrom_wndws$end_POSi,
                                     CHROM = as.character(chrom_df$CHROM[ch]), 
                                     CHROM3 = paste0(as.character(chrom_df$CHROM[ch]), "_", 1:3),
                                     start_POS = chrom_wndws$start_POSi - chrom_df$start[ch] + 1,
                                     end_POS = chrom_wndws$end_POSi - chrom_df$start[ch] + 1)
        gen_wndws_df <- rbind(gen_wndws_df, chrom_wndws_df)
      }
      gen_wndws_df <- rbind(gen_wndws_df, chrom_wndws_df)
    } else {
      print("Window not recognized")
    }
  }
  # t_pos_df <- all_LOHbounds_noGT %>% filter(! (value == 1 & isTerm == F))

  if(!is.factor(t_pos_df$ID)) {
    t_pos_df$ID <- factor(t_pos_df$ID)
  }
  id_levels <- levels(t_pos_df$ID)
  full_sw_df <- data.frame(NULL)
  for (id in id_levels) {
    # id = id_levels[1]
    t_pos_id <- t_pos_df %>% filter(ID == id)
    id_Line <- t_pos_id$Line[1]
    id_Rep <- t_pos_id$Rep[1]
    r_het_df <- t_pos_id %>% filter(value == 2)
    r_pos_df <- t_pos_id %>% filter(value == 1 | value == 3)
    # r_neg_df <- t_pos_id %>% filter(value == 0)
    # id_df_o <- id_df
    if(win == "CHROM/3") {
      id_df <- data.frame(ID = id, 
                          start_POSi = 0, end_POSi = 0,
                          CHROM = "C", CHROM3 = "C3", 
                          start_POS = 0, end_POS = 0,
                          n_sites = 0, n_marker = 0, LOH_rate = 0, prop_valid = 0)
    } else {
      id_df <- data.frame(ID = id, 
                          start_POSi = 0, end_POSi = 0,
                          CHROM = "C", 
                          start_POS = 0, end_POS = 0,
                          n_sites = 0, n_marker = 0, LOH_rate = 0, prop_valid = 0)
    }
    if(!is.null(sampled_POSi)) {
      sampled_POSi_sub <- sampled_POSi %>% filter(ID == id) %>% pull(POSi)
    }
    for(w in 1:(nrow(gen_wndws_df))) {
      # w = nrow(gen_wndws_df)-1
      # w <- 4
      # Calculate the number of t_i = 1 (Hom) sites for each window
      r_out_idx <- r_pos_df$est_start <= gen_wndws_df$start_POSi[w] & 
        r_pos_df$est_end >= gen_wndws_df$end_POSi[w]
      if (sum(r_out_idx) == 0) {
        r_in_idx <- r_pos_df$est_start >= gen_wndws_df$start_POSi[w] & 
          r_pos_df$est_end <= gen_wndws_df$end_POSi[w]
        n_r_in <- sum(r_pos_df$est_length[r_in_idx])
        r_lead_idx <- r_pos_df$est_start < gen_wndws_df$start_POSi[w] & 
          r_pos_df$est_end >= gen_wndws_df$start_POSi[w] &
          r_pos_df$est_end <= gen_wndws_df$end_POSi[w]
        if(sum(r_lead_idx) > 0) {
          n_r_lead <- r_pos_df$est_end[r_lead_idx] - gen_wndws_df$start_POSi[w] + 1
        } else {
          n_r_lead <- 0
        }
        r_trail_idx <- r_pos_df$est_start >= gen_wndws_df$start_POSi[w] & 
          r_pos_df$est_start < gen_wndws_df$end_POSi[w] & 
          r_pos_df$est_end > gen_wndws_df$end_POSi[w]
        if(sum(r_trail_idx) > 0) {
          n_r_trail <- gen_wndws_df$end_POSi[w] - r_pos_df$est_start[r_trail_idx]
        } else {
          n_r_trail <- 0
        }
        n_r_wndw <- sum(n_r_in, n_r_lead, n_r_trail)
      } else {
        n_r_wndw <- gen_wndws_df$end_POSi[w] - gen_wndws_df$start_POSi[w] + 1
      }
      # w = 8
      # Calculate the number of t_i = 2 (Het) sites for each window
      if(require_hets) {
        neg_out_idx <- r_het_df$est_start <= gen_wndws_df$start_POSi[w] & r_het_df$est_end >= gen_wndws_df$end_POSi[w]
        if(sum(neg_out_idx) == 0) {
          neg_in_idx <- r_het_df$est_start >= gen_wndws_df$start_POSi[w] & r_het_df$est_end <= gen_wndws_df$end_POSi[w]
          n_neg_in <- sum(r_het_df$est_length[neg_in_idx])
          neg_lead_idx <- r_het_df$est_start <= gen_wndws_df$start_POSi[w] & 
            r_het_df$est_end >= gen_wndws_df$start_POSi[w] &
            r_het_df$est_end <= gen_wndws_df$end_POSi[w]
          n_neg_lead <- r_het_df$est_end[neg_lead_idx] - gen_wndws_df$start_POSi[w] + 1
          neg_trail_idx <- r_het_df$est_start >= gen_wndws_df$start_POSi[w] & 
            r_het_df$est_start <= gen_wndws_df$end_POSi[w] & 
            r_het_df$est_end >= gen_wndws_df$end_POSi[w]
          n_neg_trail <- gen_wndws_df$end_POSi[w] - r_het_df$est_start[neg_trail_idx]
          n_neg_wndw <- sum(n_neg_in, n_neg_lead, n_neg_trail)
        } else {
          n_neg_wndw <- gen_wndws_df$end_POSi[w] - gen_wndws_df$start_POSi[w] + 1
        }
        n_site <- n_r_wndw + n_neg_wndw
      } else {
        n_site <- gen_wndws_df$end_POSi[w] - gen_wndws_df$start_POSi[w] + 1
      } 
      if(!is.null(sampled_POSi)) {
        n_marker <- sum(sampled_POSi_sub >= gen_wndws_df$start_POSi[w] & sampled_POSi_sub < gen_wndws_df$end_POSi[w])
        n_site <- min(c(n_marker * marker_extent, win))
        LOHrate <- min(c(n_r_wndw / n_site, 1))
      } else {
        n_marker <- NA
        LOHrate <- min(c(n_r_wndw / n_site, 1))
      }

      prop_d <- n_site / (gen_wndws_df$end_POSi[w] - gen_wndws_df$start_POSi[w] + 1)
      
      if(win == "CHROM/3") {
        id_df[w, ] <- list(id, gen_wndws_df$start_POSi[w], gen_wndws_df$end_POSi[w],
                           gen_wndws_df$CHROM[w], gen_wndws_df$CHROM3[w], 
                           gen_wndws_df$start_POS[w], gen_wndws_df$end_POS[w], 
                           n_site, n_marker, LOHrate, prop_d)
      } else {
        id_df[w, ] <- list(id, gen_wndws_df$start_POSi[w], gen_wndws_df$end_POSi[w],
                           gen_wndws_df$CHROM[w], 
                           gen_wndws_df$start_POS[w], gen_wndws_df$end_POS[w], 
                           n_site, n_marker, LOHrate, prop_d)
      }
    }
    if(rm_zero_valids) {
      id_df <- id_df %>% filter(prop_valid > 0)
    }
    id_df$Line <- id_Line
    id_df$Rep <- id_Rep
    full_sw_df <- rbind(full_sw_df, id_df)
    # print(id)
  }
  full_sw_df <- full_sw_df %>% mutate(ID = factor(ID, levels = id_levels))
  return(full_sw_df)
}

GetGenomeMeanBPrates <- function(LOHbounds_in, .window_bp = window_bp, 
                                 .n_gens = n_gens, .telo_exclude = 7.5E3,
                                 .min_n = 3, .min_prop_valid = 0) {
  # Calculates mean LOH event rates, from breakpoints, within genomic windows
  
  LOHbounds_in <- LOHbounds_in %>%
    GetLOHcoordinates() %>%
    mutate(breakpoints = 1,
           POSi = est_mid)
  
  BPrates_SW50 <- LOHbounds_in %>%
    ungroup() %>%
    SliderCalc(data_col = "breakpoints", index_col = "POSi",
               window_size = .window_bp, slide_interval = .window_bp,
               summary_stat = sum, factor_col = "ID", chrom_win = T,
               telo_exclude = .telo_exclude) %>%
    mutate(start_POSi = start,
           end_POSi = end, 
           CHROM = factor(CHROM),
           rom_CHROM = chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)])
  
  BPrates_SW50$start_POS <- ConvertPosIndicies(BPrates_SW50, pos_col = "start", index_out = "POS")
  BPrates_SW50$end_POS <- ConvertPosIndicies(BPrates_SW50, pos_col = "end", index_out = "POS")
  
  mean_BPrates <- BPrates_SW50 %>%
    ungroup() %>%
    mutate(Line = "all",
           prop_valid = 1,
           n_sites = end_POS - start_POS + 1,
           per_bp_rate = breakpoints / n_sites) %>%
    rateMeans_xFactor(rate_col = "per_bp_rate", factor_col = "Line", 
                      per_gen = T, gens = .n_gens, 
                      min_n = .min_n, min_prop_valid = .min_prop_valid) %>%
    mutate(CHROM = factor(CHROM),
           rom_CHROM = chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)],
           per_bp_rate = rate,
           per_bp_se = std_err,
           per_bp_up = per_bp_rate + per_bp_se,
           per_bp_lo = per_bp_rate - per_bp_se) %>%
    arrange(start_POSi)
  
  sum_BPcounts <- BPrates_SW50 %>%
    ungroup() %>%
    mutate(Line = "all",
           prop_valid = 1,
           n_sites = end_POS - start_POS + 1) %>%
    rateMeans_xFactor(rate_col = "breakpoints", factor_col = "Line", 
                      per_gen = F, min_n = .min_n, 
                      min_prop_valid = .min_prop_valid, summary_stat = sum)
  
  mean_BPrates <- cbind(mean_BPrates, count = sum_BPcounts$rate)
  
  return(mean_BPrates)
}

GetGenomeMeanLOHrates <- function(LOHbounds_in, .window_bp = window_bp, 
                                  .LOH_SNPs = LOH_SNPs, .n_gens = n_gens, 
                                  .telo_exclude = 1E4, .min_n = 3, .min_prop_valid = 0.2) {
  # Calculates mean LOH conversion rates within genomic windows
  
  # n_clones <- levels(LOHbounds_in) %>% length()
  # LOHbounds_in <- all_LOHbounds_merge_B
  
  LOHrates_SW <- LOHbounds_in %>%
    LOHrateSW(by_GT = F, win = .window_bp, slide_dist = .window_bp, 
              require_hets = T, sampled_POSi = .LOH_SNPs) %>%
    mutate(POSi = start_POSi, 
           POS = start_POS)
  
  mean_LOHrates <- LOHrates_SW %>%
    ungroup() %>%
    mutate(.group = "all") %>%
    rateMeans_xFactor(factor_col = ".group", per_gen = T, gens = .n_gens, 
                      min_n = .min_n, min_prop_valid = .min_prop_valid) %>%
    mutate(CHROM = factor(CHROM),
           rom_CHROM = chrom_bounds_Ref$rom_CHROM[as.numeric(CHROM)],
           per_bp_rate = rate,
           per_bp_se = std_err,
           per_bp_up = per_bp_rate + per_bp_se,
           per_bp_lo = per_bp_rate - per_bp_se) %>%
    select(-.group) %>%
    arrange(start_POSi)
  
  mean_LOHrates$end_POS <- ConvertPosIndicies(mean_LOHrates, 
                                                pos_col = "end_POSi", 
                                                index_out = "POS")
  
  last_wins_loh <- mean_LOHrates %>% 
    group_by(CHROM) %>% 
    summarize(last = which.max(start_POS)) %>%
    mutate(first_rows = cumsum(last) - last + 1, last_rows = cumsum(last))
  
  # mean_LOHrates$start[last_wins_loh$first_rows] <- mean_LOHrates$start[last_wins_loh$first_rows] - 1E4
  # mean_LOHrates$start_POS[last_wins_loh$first_rows] <- mean_LOHrates$start_POS[last_wins_loh$first_rows] - 1E4

  # mean_LOHrates$n_sites <- mean_LOHrates$end_POS - mean_LOHrates$start_POS + 1
  
  return(mean_LOHrates)
}


rateMeans_xFactor <- function(rates_df, rate_col = "LOH_rate", factor_col = "Line", per_gen = F, 
                              gens = n_gens, min_n = 0, min_prop_valid = 0, summary_stat = mean) {
  # Calculates mean rates (or other summary_stat) for an object from function
  # LOHrateSW across multiple factors.
  
  # rates_df <- LOHrates_SW
  if(!any(colnames(rates_df) == factor_col)) {
    cat("Factor column not found")
  }
  
  if(!is.factor(rates_df[, factor_col])) {
    rates_df[, factor_col] <- factor(rates_df[, factor_col])
  }
  # rates_df <- rates_df %>% ungroup() %>% dplyr::arrange(Tx_name, POSi)

  rates_df <- rates_df %>%
    mutate(valid = prop_valid >= min_prop_valid)
  
  rates_df[!rates_df$valid, rate_col] <- NA
  rates_df[!rates_df$valid, "n_sites"] <- NA
  
  all_rates_sw <- data.frame(NULL)
  for (fctr in levels(rates_df[, factor_col])) {
    # fctr <- "all"
    rates_wide <- rates_df %>% 
      filter(., if_any(contains(factor_col), ~ (.x == fctr))) %>%
      select(ID, CHROM, start_POS, end_POS, n_sites, all_of(rate_col)) %>% 
      pivot_wider(names_from = ID, values_from = c(all_of(rate_col), n_sites))
    
    rates_n_valid <- apply(rates_wide %>% 
                                select(starts_with(rate_col)), 
                              MARGIN = 1, function(x) sum(!is.na(x)))

    rates_wide$valid <- rates_n_valid >= min_n

    mean_v <- rates_wide %>% 
      select(starts_with(rate_col)) %>% 
      apply(., summary_stat, MARGIN = 1, na.rm = T)
    se_v <- rates_wide %>% 
      select(starts_with(rate_col)) %>% 
      apply(., se, MARGIN = 1, na.rm = T)
    if(per_gen) {
      mean_v <- mean_v/gens
      se_v <- se_v/gens
    }
    
    meanSites_v <- rates_wide %>% 
      select(starts_with("n_sites")) %>% 
      apply(., mean, MARGIN = 1, na.rm = T)
    
    rate_SW <- cbind(fctr = fctr, 
                        rates_wide[,c(1:3)], 
                        rate = ifelse(rates_wide$valid, mean_v, NA),
                        std_err = ifelse(rates_wide$valid, se_v, NA),
                        n_sites = ifelse(rates_wide$valid, meanSites_v, NA),
                        n_clones = rates_n_valid)
    
    all_rates_sw <- rbind(all_rates_sw, rate_SW)
  }
  all_rates_sw$fctr <- factor(all_rates_sw$fctr)
  
  all_rates_sw$start_POSi <- all_rates_sw %>% ConvertPosIndicies(., pos_col = "start_POS")
  all_rates_sw$end_POSi <- all_rates_sw %>% ConvertPosIndicies(., pos_col = "end_POS")
  
  # all_rates_sw$end_POSi[is.na(all_rates_sw$end_POSi)] <- g_length
  all_rates_sw$CHROM <- factor(all_rates_sw$CHROM)
  colnames(all_rates_sw)[colnames(all_rates_sw) == "fctr"] <- factor_col
  return(all_rates_sw)
}

CalcPrDetectLOH <- function(bounds_df, .n_markers,
                            .g_length, .log_bins_df, 
                            .min_bin_n = 0, .add_pseudocounts = T) {
  # Calculates the probability of detecting LOH events of binned lengths
  # from a set of detected LOH events. 
  
  # bounds_df <- all_LOHbounds_merge_B
  # .n_markers = n_markers_B
  
  p_detect <- bounds_df %>% 
    BinByLog10(., "est_length", bin_input = .log_bins_df, .min_bin_n = .min_bin_n,
              return_hist = T, add_pseudocounts = .add_pseudocounts)
  
  p_detect$p  <- 1 - (1 - (10^p_detect$bin_mean)/.g_length)^.n_markers
  p_detect <- p_detect %>% mutate(n_crct = n/p, mids = (bin + upper_bin)/2)
  
  return(p_detect)
}


DataHist <- function(.data, bins) {
  # Constructs a histogram of a vector of values within a vector of 
  # intervals given by 'bins'
  
  # .data <- known_het_sites$f_Alt
  # bins <- seq(0, 1, 0.01)
  h <- hist(.data, breaks = bins, plot = F)
  hc <- h$counts
  return(data.frame(bins = bins[-1], counts = h$counts, mids = h$mids))
}

