
Recode_Tx_ID <- function(Tx_col, tx_type = "Tx", Tx_ID_lvls = Tx_ID_levels) {
  # Input the DF column with old one-character 
  # Tx identifier and output a factored variable with
  # new treatment identifier
  # Tx_col <- nRuns_freq_Tx_complete$Tx_ID
  require(DescTools)
  if(!is.factor(Tx_col)) {
    Tx_col <- factor(Tx_col)
  }
  if(tx_type == "Tx") {
    Tx_ID_out <- Recode(Tx_col, N = "W", H = "C", F = "D")
    Tx_ID_lvls <- c("N", "H", "F")
    
  } else if(tx_type == "Tx_name"){
    # Tx_v <- c(WT = "W", Cas9 = "C", Drive = "D")
    if(any(grepl("W", Tx_col))) {
      Tx_ID_out <- Recode(Tx_col, WT = "W", Cas9 = "C", Drive = "D")
    } else {
      Tx_ID_out <- Recode(Tx_col, WT = "N", Cas9 = "H", Drive = "F")
    }
    Tx_ID_lvls <- c("WT", "Cas9", "Drive")
    
  } else if(tx_type == "Tx_ID"){
    if(any(grepl("WT", Tx_col))) {
      Tx_ID_out <- Recode(Tx_col, W = "WT", C = "Cas9", D = "Drive")
    } else {
      Tx_ID_out <- Recode(Tx_col, W = "N", C = "H", D = "F")
    }
    Tx_ID_lvls <- c("W", "C", "D")
  } else {
    print("Treatment levels not recognized")
  }
  Tx_ID_out <- factor(Tx_ID_out, levels = Tx_ID_lvls)
  return(Tx_ID_out)
}

OperateByFactorMatch <- function(op_pair, trgt_pair, .fun) {
  # op_pair <- chrom_arms[, c("CHROM", "arm_2_cent")]
  # trgt_pair <- POSi_data_in[!i_cent_neg, c("CHROM", "est_mid_POS")]
  op_pair <- as.data.frame(op_pair)
  trgt_pair <- as.data.frame(trgt_pair)
  op_levels <- levels(op_pair[, 1])
  trgt_levels <- levels(trgt_pair[, 1])
  trgt_pair$rn <- 1:nrow(trgt_pair)
  trgt_names <- colnames(trgt_pair)
  if(length(op_levels) == length(trgt_levels)) {
    if(all(op_levels %in% trgt_levels)) {
      op_pair[, 1] <- factor(op_pair[, 1], trgt_levels)
      trgt_out <- data.frame(NULL)
      for(lvl in trgt_levels) {
        # lvl <- trgt_levels[1]
        trgt_sub_in <- trgt_pair[trgt_pair[1] == lvl, 2:3]
        op_sub <- op_pair[op_pair[1] == lvl, 2]
        # .fun <- function(x, y) {x + y}
        trgt_sub_out <- .fun(op_sub, trgt_sub_in[, 1])
        trgt_sub_out <- data.frame(value = trgt_sub_out, trgt_sub_in[2])
        trgt_out <- rbind(trgt_out, trgt_sub_out)
      }
      trgt_out <- trgt_out[order(trgt_out[, 2]), 1]
      return(trgt_out)
    } else {
      print("factor levels do not match")
    }
  } else {
    print("factor levels are different lengths")
  }
}

ConstructLiftover <- function(vcf_df, chain_df,
                              chrom_from, chrom_to,
                              pos_col = "Qry_POS",
                              csDiff_col = "cs_Qry_diff") {
  # The chain_df, chrom_from, and chrom_to, arguements 
  # should be the three elements in the ChainToDFlist output in order
  # vcf_df <- all_var_P1
  # chain_df <- P1toRef_chainDf
  # pos_col <- "Qry_POS"
  # csDiff_col <- "cs_Qry_diff"
  # chrom_from = chrom_bounds_P1
  # chrom_to = chrom_bounds_Ref
  vcf_df$POS_adj <- vcf_df$POS
  vcf_df$POSi_adj <- vcf_df$POSi
  # chain_df$gDiff <- chain_df[, gDiff_col_1] - chain_df[, gDiff_col_2]
  for(ch in levels(chain_df$CHROM)) {
    # ch = levels(chain_df$CHROM)[1]
    ch_chain <- chain_df %>% filter(CHROM == ch)
    chDiff <- chrom_to$Start[chrom_to$CHROM == ch] - chrom_from$Start[chrom_from$CHROM == ch]
    # iChrom_vcf <- vcf_df$CHROM == ch
    nBlocks <- nrow(ch_chain)
    for(b in 1:(nBlocks - 1)) {
      # b = 3
      # We isolate positions located within each block
      # Each block is defined as an uninterrupted alignment
      # All positions up to Qry_POSi are aligned, and so the positions
      # between Qry_POSi$cs_Qry_diff[b] and Qry_POSi$cs_Qry_diff[b+1] 
      # need to be adjusted by the value of cs_Qry_diff[b]
      # min_POSi <- ifelse(b == 1, 0, ch_chain[(b - 1), posi_col])
      b_i <- vcf_df$CHROM == ch & 
        vcf_df$POS >= ch_chain[b, pos_col] & 
        vcf_df$POS < ch_chain[(b + 1), pos_col]
      vcf_df$POS_adj[b_i] <- vcf_df$POS[b_i] + ch_chain[b, csDiff_col]
      # vcf_df$POSi_adj[b_i] <- vcf_df$POSi[b_i] + ch_chain[b, csDiff_col] + chDiff
    }
    # e_i <- vcf_df$POSi >= ch_chain[nBlocks, posi_col] & vcf_df$POSi <= chrom_from$End[as.numeric(ch)]
    # vcf_df$POS_adj[e_i] <- vcf_df$POS[e_i] + ch_chain[nBlocks, csDiff_col]
    # lDiff <-  chrom_to$Start[nrow(chrom_to)] - chrom_from$Start[nrow(chrom_to)]
    # vcf_df$POSi_adj[e_i] <- vcf_df$POSi[e_i] + ch_chain[nBlocks, csDiff_col] + lDiff
    print(ch)
  }
  # vcf_df %>% 
  #   mutate(diff_POSs = POSi - POS) %>% 
  #   ggplot(aes(x = POS, y = diff_POSs, color = ID)) + 
  #   geom_point() + facet_wrap(~CHROM, scales = "free")
  
  vcf_df$POSi_adj <- ConvertPosIndicies(vcf_df, pos_col = "POS_adj", chrom_col = "CHROM", 
                                        index_out = "POSi", chrom_bound = chrom_to,
                                        add_chroms = F)
  # Separate data by chromosome and count number of sites for which POS and POSi do not agree
  n_POSs_diff <- OperateByFactorMatch(chrom_to %>% select(CHROM, Start), 
                                      vcf_df %>% mutate(diff_POSs = POSi_adj - POS_adj) %>% select(CHROM, diff_POSs),
                                      .fun = function(x, y) {x - y - 1}) %>% sum(. != 0)
  
  print(paste0(n_POSs_diff, "/", nrow(vcf_df), "sites where POS and POSi do not agree"))
  vcf_df$POS <- vcf_df$POS_adj
  vcf_df$POSi <- vcf_df$POSi_adj
  vcf_df <- vcf_df %>% select(-c(POS_adj, POSi_adj))
  return(vcf_df)
}

SwapCrossedAlleles <- function(SNP_df, annotated_POSi, to_match = "BYcall",
                               to_swap = "RMcall") {
  # We expect crossed alleles at sites that differ between the reference sequences.
  # This should be the same set of sites as is present in RMxBY_vcf
  
  # SNP_df <- SNPs_merge
  # annotated_POSi <- RMxBY_comp_SNPs_POSi
  
  # Get columns to match and to swap
  cnm <- colnames(SNP_df)
  
  i_match <- grep(to_match, cnm)
  i_swap <- grep(to_swap, cnm)
  i_ref_alel <- grep("REF", cnm)
  i_alt_alel <- grep("ALT", cnm)
  
  i_alel_ord <- c(intersect(i_match, i_ref_alel), 
                  intersect(i_match, i_alt_alel),
                  intersect(i_swap, i_ref_alel),
                  intersect(i_swap, i_alt_alel))
  
  i_ref_DP <- grep("Ref_DP", cnm)
  i_alt_DP <- grep("Alt_DP", cnm)
  i_DP_ord <- c(intersect(i_match, i_ref_DP), 
                intersect(i_match, i_alt_DP),
                intersect(i_swap, i_ref_DP),
                intersect(i_swap, i_alt_DP))
  
  i_GT <- grep("GT", cnm)
  i_GT_ord <- c(intersect(i_match, i_GT), 
                intersect(i_swap, i_GT))
  
  if(length(c(i_alel_ord, i_DP_ord, i_GT_ord)) != 10) {
    print("data does not contain the correct columns")
  }
  
  # Index sites where the REF allele of one callset matches the ALT allele of the other
  iCross_alleles <- SNP_df[, i_alel_ord[1]] == SNP_df[, i_alel_ord[4]] & 
    SNP_df[, i_alel_ord[2]] == SNP_df[, i_alel_ord[3]]
  
  # Do not include sites with NAs by assigning as FALSE
  iCross_alleles[is.na(iCross_alleles)] <- F
  
  i_RMxBY_merge <- SNP_df$POSi %in% annotated_POSi
  # i_RMxBY_merge[3:4] <- T
  
  # Record POSi for which the alleles are crossed but missing in the RMxBY df or
  # for which they are present in the RMxBY df but not crossed as expected
  i_dscd_source <- (!i_RMxBY_merge & iCross_alleles) | (i_RMxBY_merge & !iCross_alleles)
  
  # The set of sites to swap alleles: Known from references or data and not 
  # missing in the RM callset
  iSwap_alleles <- iCross_alleles & !is.na(SNP_df$REF_RMcall)
  
  # Make copies of the allele columns to be edited and then perform swap
  SNP_df$REF_swap <- SNP_df[, i_alel_ord[3]]
  SNP_df$ALT_swap <- SNP_df[, i_alel_ord[4]]
  SNP_df[iSwap_alleles, i_alel_ord[4]] <- SNP_df$REF_swap[iSwap_alleles]
  SNP_df[iSwap_alleles, i_alel_ord[3]] <- SNP_df$ALT_swap[iSwap_alleles]
  
  SNP_df$Ref_DP_swap <- SNP_df[, i_DP_ord[3]]
  SNP_df$Alt_DP_swap <- SNP_df[, i_DP_ord[4]]
  SNP_df[iSwap_alleles, i_DP_ord[4]] <- SNP_df$Ref_DP_swap[iSwap_alleles]
  SNP_df[iSwap_alleles, i_DP_ord[3]] <- SNP_df$Alt_DP_swap[iSwap_alleles]
  
  # Copy GT column
  SNP_df$GT_swap <- SNP_df[, i_GT_ord[2]]
  
  # Index homozygous sites in RM callset
  iAlt_RMcall <- SNP_df[, i_GT_ord[2]] == "0/0"
  iRef_RMcall <- SNP_df[, i_GT_ord[2]] == "1/1"
  
  # Edit original GT column to swap genotypes of crossed alleles
  SNP_df[iSwap_alleles & iAlt_RMcall, i_GT_ord[2]] <- "1/1"
  SNP_df[iSwap_alleles & iRef_RMcall, i_GT_ord[2]] <- "0/0"
  
  # Index matching alleles after swap
  iSame_het <- SNP_df[, i_alel_ord[1]] == SNP_df[, i_alel_ord[3]] & SNP_df[, i_alel_ord[2]] == SNP_df[, i_alel_ord[4]]
  
  # Column of sites which still do not match correctly
  SNP_df$bad_alleles <- !iSame_het | i_dscd_source
  
  SNP_df <- SNP_df %>% select(!contains("swap"))
  print(paste0(nrow(SNP_df), "rows processed, ", 
               sum(!iSame_het), 
               "rows marked as bad_alleles due to persistent allele mismatches"))
  return(SNP_df)
}

SiteGenotypeStats <- function(df_in, group = "all") {
  # df_in <- SNPs_noAnc
  allGT_wide <- df_in %>% 
    ungroup() %>% 
    distinct(ID, POSi, .keep_all = T) %>%
    select(CHROM, POS, POSi, ID, GT) %>% 
    pivot_wider(names_from = ID, values_from = GT)
  
  if(group %in% c("anc", "all")) {
    anc_wide <- allGT_wide %>% select(CHROM, POS, POSi, contains("00"))
    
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
    anc_wide_vals <- cbind(anc_wide[, 1:3], nRef = n_Ref, 
                           nHet = n_het, nAlt = n_Alt, nHom_anc = n_Hom, nNA = n_na)
    
    anc_wide_vals$fRef <- anc_wide_vals$nRef/(n_anc - anc_wide_vals$nNA)
    anc_wide_vals$fHet <- anc_wide_vals$nHet/(n_anc - anc_wide_vals$nNA)
    anc_wide_vals$fAlt <- anc_wide_vals$nAlt/(n_anc - anc_wide_vals$nNA)
    if(group == "anc") {
      return(anc_wide_vals)
      stop("ancestor table returned")
    }
  }
  if(group %in% c("evo", "all")) {
    evoHet_wide <- allGT_wide %>% select(CHROM, POS, POSi, !contains("00"))
    
    n_evo <- ncol(evoHet_wide) - 3
    n_het <- apply(evoHet_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("0/1", "het"), na.rm = T))
    n_Ref <- apply(evoHet_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("0/0", "Ref_hom", "BY"), na.rm = T))
    n_Alt <- apply(evoHet_wide[, -c(1:3)], 1, 
                   function(x) sum(x %in% c("1/1", "Alt_hom", "RM"), na.rm = T))
    n_na <- apply(evoHet_wide[, -c(1:3)], 1, 
                  function(x) sum(is.na(x)) + sum(x == "./.", na.rm = T))
    evo_wide_vals <- cbind(evoHet_wide[, 1:3], nRef = n_Ref, 
                           nHet = n_het, nAlt = n_Alt, nNA = n_na)
    evo_wide_vals$fRef <- evo_wide_vals$nRef/(n_evo - evo_wide_vals$nNA)
    evo_wide_vals$fHet <- evo_wide_vals$nHet/(n_evo - evo_wide_vals$nNA)
    evo_wide_vals$fAlt <- evo_wide_vals$nAlt/(n_evo - evo_wide_vals$nNA)
    if(group == "evo") {
      return(evo_wide_vals)
      stop("end-point table returned")
    }
  }
  all_wide_vals <- merge(anc_wide_vals, evo_wide_vals, 
                         by = c("CHROM", "POS", "POSi"), 
                         all = T, suffixes = c("_anc", "_evo")) %>% arrange(POSi)
  if(group == "all") {
    return(all_wide_vals)
    stop("all clones table returned")
  }
}

InferMissingFounders <- function(SNPs_finalGT_df, missing_founders = noAncestor, 
                                 het_support = 6, hom_support = 6) {
  # SNPs_finalGT_df <- SNPs_merge_finalGT
  missing_founders <- as.character(missing_founders)
  Anc_add <- data.frame(NULL)
  for(i in seq_along(missing_founders)) {
    # i = 2
    # Get clones from line missing founder
    SNPs_noAnc <- SNPs_finalGT_df %>% 
      filter(Line == missing_founders[i], Rep != "00")
    noAnc_line <- missing_founders[i]
    # Get counts of each genotype across these clones
    evo_GTstats <- SNPs_noAnc %>% SiteGenotypeStats(group = "evo")
    # Index columns with position info
    pos_cols <- c(grep("CHROM", colnames(evo_GTstats)), grep("POS", colnames(evo_GTstats)))
    # Get genotype counts across all existing founder clones
    anc_GTstats <- SNPs_finalGT_df %>%
      SiteGenotypeStats(group = "anc")
    all_GTstats <- merge(anc_GTstats, evo_GTstats, all = T,
                         by = c("CHROM", "POS", "POSi"), 
                         suffixes = c("_anc", "_evo")) %>% 
      filter(!is.na(fHet_anc), !is.na(fHet_evo))
    
    # all_GTstats <- cbind(evo_GTstats[, pos_cols], anc_GTstats, 
    #                      evo_GTstats %>% select(contains("evo")))
    
    # Get consensus genotypes for each position and index, construct list of indicies
    i_het <- all_GTstats$fHet_anc == 1 & 
      all_GTstats$nHet_evo > het_support & all_GTstats$nNA_evo < 10
    i_Ref <- all_GTstats$fRef_anc == 1 & 
      all_GTstats$nRef_evo > hom_support & all_GTstats$nNA_evo < 10
    i_Alt <- all_GTstats$fAlt_anc == 1 & 
      all_GTstats$nAlt_evo > hom_support & all_GTstats$nNA_evo < 10
    gt_list <- list(i_het, i_Ref, i_Alt)
    names(gt_list) <- c("0/1", "0/0", "1/1")
    
    # all_GTstats$anc_GT <-  "./."
    # Loop over list of positions, each with a genotype assigned from consensus.
    # For each genotype, pull 
    # end-point clone rows with matching genotypes and positions. From this 
    # set of clones and positions, randomly choose rows without replacement, 
    # remove duplicate positions, and add to founder. Remove rows that have a
    # match in the founder. Repeat until there are not any unmatched positions 
    # in the founder. Repeat for all genotypes.
    anc_rows <- data.frame(NULL)
    for(gt in names(gt_list)) {
      # gt <- names(gt_list)[1]
      anc_gt_rows <- data.frame(NULL)
      # all_GTstats$anc_GT[gt_list[[gt]]] <- gt
      gt_POSi <- all_GTstats %>% 
        filter(gt_list[[gt]]) %>% pull(POSi)
      l <- length(gt_POSi)
      anc_sample <- SNPs_noAnc %>% 
        filter(GT == gt & POSi %in% gt_POSi)
      while(l > 0) {
        gt_random <- anc_sample %>% 
          sample_n(l, replace = F) %>% 
          distinct(POSi, .keep_all = T)
        anc_gt_rows <- rbind(anc_gt_rows, gt_random)
        anc_sample <- anc_sample %>% 
          filter(!POSi %in% anc_gt_rows$POSi)
        n_done <- nrow(gt_random)
        l <- l - n_done
      }
      anc_rows <- rbind(anc_rows, anc_gt_rows)
    }
    anc_rows <- anc_rows %>% distinct(POSi, .keep_all = T)
    anc_rows$ID <- paste0(noAnc_line, "00")
    anc_rows$Rep<- "00"
    Anc_add <- rbind(Anc_add, anc_rows)
  }
  
  # Anc_add$Rep<- "00"
  # Anc_add$ID <- paste0(Anc_add$Line, "00")
  
  noAnc_merge_finalGT <- rbind(Anc_add %>% 
                                 filter(!(GT != "0/1" & existing_SNP)), 
                               SNPs_finalGT_df %>% 
                                 filter(Line %in% missing_founders, Rep != "00")) %>%
    arrange(ID, POSi)
  
  # noAnc_merge_finalGT %>% SiteGenotypeStats()
  
  # noAnc_merge_finalGT$Tx <- factor(noAnc_merge_finalGT$Tx)
  # noAnc_merge_finalGT$Line <- factor(noAnc_merge_finalGT$Line)
  # noAnc_merge_finalGT$Rep <- factor(noAnc_merge_finalGT$Rep)
  # noAnc_merge_finalGT$ID <- factor(noAnc_merge_finalGT$ID)
  # noAnc_merge_finalGT$GT <- factor(noAnc_merge_finalGT$GT)
  
  SNPs_finalGT_df <- rbind(noAnc_merge_finalGT, 
                           SNPs_finalGT_df %>% filter(!Line %in% missing_founders)) 
  
  SNPs_finalGT_df$ID <- as.character(SNPs_finalGT_df$ID)
  SNPs_finalGT_df$Line <- as.character(SNPs_finalGT_df$Line)
  SNPs_finalGT_df$Rep <- as.character(SNPs_finalGT_df$Rep)
  
  SNPs_finalGT_df$Tx <- factor(SNPs_finalGT_df$Tx)
  SNPs_finalGT_df$Line <- factor(SNPs_finalGT_df$Line)
  SNPs_finalGT_df$Rep <- factor(SNPs_finalGT_df$Rep)
  SNPs_finalGT_df$ID <- factor(SNPs_finalGT_df$ID)
  SNPs_finalGT_df$GT <- factor(SNPs_finalGT_df$GT)
  
  SNPs_finalGT_df <- SNPs_finalGT_df %>%
    arrange(ID, POSi)
  
  return(SNPs_finalGT_df)
}

find_indel_repeats <- function(seq) {
  # seq <- a_BY[2]
  if(is.na(seq) | nchar(seq) <= 4) {
    out <- F
  } else if(nchar(seq) <= 5) {
    out <- sum(rle(strsplit(seq, "(?<=.{1})", perl = TRUE)[[1]])$lengths >= 3) >= 1
  } else {
    out <- sum(c(rle(strsplit(seq, "(?<=.{1})", perl = TRUE)[[1]])$lengths >= 6, 
                 rle(strsplit(seq, "(?<=.{2})", perl = TRUE)[[1]])$lengths >= 3, 
                 rle(strsplit(substr(seq, 2, nchar(seq)), "(?<=.{2})", perl = TRUE)[[1]])$lengths >= 3,
                 rle(strsplit(seq, "(?<=.{3})", perl = TRUE)[[1]])$lengths >= 3, 
                 rle(strsplit(substr(seq, 2, nchar(seq)), "(?<=.{3})", perl = TRUE)[[1]])$lengths >= 3)) >= 1
  }
  return(out)
}

match_GT_alleles <- function(match_df = match_i_df, indels_df = indels_merge_same_n) {
  # Take indel df with split GT allele designations for each call set and 
  # columns for the final RM call alleles, as well as a map of the indicies 
  # of the alleles in the BY callset that match the RM callset
  indels_df$A_1_final[i_mis] <- -1
  indels_df$A_2_final[i_mis] <- -1
  match_df_POSi <- unique(match_df$POSi)
  for(posi in match_df_POSi){
    # posi = 7256682
    # posi = match_df$POSi[1]
    i_mis <- which(indels_df$POSi == posi)
    i_match <- which(match_df$POSi == posi)
    mis_11 <- as.numeric(indels_df$A_1_P1call[i_mis])
    mis_12 <- as.numeric(indels_df$A_1_P2call[i_mis])
    mis_21 <- as.numeric(indels_df$A_2_P2call[i_mis])
    mis_22 <- as.numeric(indels_df$A_2_P2call[i_mis])
    match_1 <- mapply(function(x, y) as.numeric(match_df[x, y]), x = i_match, y = mis_11 + 2)
    match_2 <- mapply(function(x, y) as.numeric(match_df[x, y]), x = i_match, y = mis_21 + 2)
    indels_df$A_1_final[i_mis] <- match_1
    indels_df$A_2_final[i_mis] <- match_2
  }
  return(indels_df)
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

rateMeans_xTx <- function(rates_df, per_gen = F, gens = n_gens, min_n = F, min_prop_valid = 0.25) {
  # rates_df <- all_LOHrates_SW50k
  all_LOHrates_sw <- data.frame(NULL)
  rates_df <- rates_df %>% ungroup() %>% dplyr::arrange(Tx_name, POSi)
  if(is.numeric(min_prop_valid)) {
    rates_df <- rates_df %>% filter(prop_valid > min_prop_valid)
  }
  for (tx in levels(rates_df$Tx_name)) {
    # tx <- "WT"
    LOHrates_wide <- rates_df %>% 
      filter(Tx_name == tx) %>% 
      select(ID, POSi, CHROM, POS, LOH_rate, n_sites) %>% 
      pivot_wider(names_from = ID, values_from = c(LOH_rate, n_sites))
    
    LOHrates_n_valid <- apply(LOHrates_wide %>% 
                                select(starts_with("LOH_rate")), 
                              MARGIN = 1, function(x) sum(!is.na(x)))
    if(is.numeric(min_n)) {
      LOHrates_wide <- LOHrates_wide[LOHrates_n_valid >= min_n, ]
    }
    LOHmean_v <- LOHrates_wide %>% 
      select(starts_with("LOH_rate")) %>% 
      apply(., mean, MARGIN = 1, na.rm = T)
    LOHse_v <- LOHrates_wide %>% 
      select(starts_with("LOH_rate")) %>% 
      apply(., se, MARGIN = 1, na.rm = T)
    if(per_gen) {
      LOHmean_v <- LOHmean_v/gens
      LOHse_v <- LOHse_v/gens
    }
    meanSites_v <- LOHrates_wide %>% 
      select(starts_with("n_sites")) %>% 
      apply(., mean, MARGIN = 1, na.rm = T)
    LOHrate_SW <- cbind(Tx_name = tx, 
                        LOHrates_wide[,c(1:3)], 
                        rate = LOHmean_v,
                        std_err = LOHse_v,
                        n_sites = meanSites_v,
                        n_clones = LOHrates_n_valid)
    
    all_LOHrates_sw <- rbind(all_LOHrates_sw, LOHrate_SW)
  }
  all_LOHrates_sw$Tx_name <- factor(all_LOHrates_sw$Tx_name, levels = c("WT", "Cas9", "Drive"))
  all_LOHrates_sw <- all_LOHrates_sw %>% group_by(Tx_name) %>% mutate(end_POSi = lead(POSi) - 1)
  all_LOHrates_sw$end_POSi[is.na(all_LOHrates_sw$end_POSi)] <- g_length
  all_LOHrates_sw$CHROM <- factor(all_LOHrates_sw$CHROM)
  return(all_LOHrates_sw)
}


FillZeros <- function(count_df, group_col = "Tx_name", factor_col = "n_SNMs", fill_col = "n_muts") {
  count_df <- count_df %>% as.data.frame()
  max_n <- max(count_df[, factor_col])
  ns <- 0:max_n
  # max_ns <- count_df %>% group_by_(.dots = list(group_col)) %>% summarise(across(all_of(factor_col), max))
  for(tx in unique(count_df[, group_col])) {
    # tx <- "Cas9"
    tx_df <- count_df %>% filter(if_any(.cols = all_of(group_col),
                                        .fns = ~ .x == tx))
    tx_ns <- tx_df %>% pull(all_of(factor_col))
    missing_zero <- ns[!ns %in% tx_ns]
    if(length(missing_zero) > 0){
      zero_rows <- tx_df[1:length(missing_zero), ]
      zero_rows[, fill_col] <- 0
      zero_rows[, factor_col] <- missing_zero
      count_df <- rbind(count_df, zero_rows)
    }
  }
  count_df <- count_df %>% arrange(across(all_of(c(group_col, factor_col))))
  return(count_df)
}
