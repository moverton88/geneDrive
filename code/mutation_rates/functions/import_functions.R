# Required packages -----
require(readxl)
require(zoo)
require(readr)

# Functions -----

loadRData <- function(fileName){
  #loads an RData file, and returns it
  load(fileName)
  get(ls()[ls() != "fileName"])
}

ColSplit <- function(col, pat, nms) {
  # col <- c("youbad", "youRgood", "youRaverage", "youRnotRgoingRtoRwork")
  # pat <- "R"
  # nms <- c("first", "second")
  if(class(col) != "character") {
    col <- as.character(col)
  }
  col_list <- sapply(col, function(x) strsplit(x, pat))
  col_list_fill <- sapply(col_list, function(x) 
    ifelse(length(x) >= length(nms), 
           list(x[1:length(nms)]), 
           list(c(x, rep(NA, length(nms) - length(x))))))
  cols_out <- data.frame(t(data.frame(col_list_fill)), row.names = NULL)
  colnames(cols_out) <- nms
  return(cols_out)
}

ImportChromLengths <- function(length_file) {
  length_df <- read.table(length_file, sep = "\t", stringsAsFactors = T)
  colnames(length_df) <- c("CHROM", "length")
  chrom_ns <- 1:nrow(length_df)
  length_df$CHROM <- str_pad(chrom_ns, width = 2, side = "left", pad = "0")
  return(length_df)
}

BoundsFromLengths <- function(lngths) {
  chr_start <- c(1)
  for (l in 1:(length(lngths)-1)) {
    l_sum <- sum(lngths[1:l])+1
    chr_start <- c(chr_start, l_sum)
  }
  chr_end <- c()
  for (l in 1:length(lngths)) {
    l_sum <- sum(lngths[1:l])
    chr_end <- c(chr_end, l_sum)
  }
  chr_bound <- data.frame(ID=factor(str_pad(1:length(lngths), width = 2, pad = "0")), 
                          Start=as.numeric(chr_start), 
                          End=as.numeric(chr_end))
  return(chr_bound)
}

ChainToDF <- function(chain_file, remove_mito = T)  {
  # A chain file is composed of a series of sections, one for each contig or chromosome.
  # Within each section, there are three columns, 1) block length, 
  # 2) difference between end of this block and start of next block in the reference sequence, 
  # 3) difference between end of this bloc and beginning of next query block
  # This function reads in the chain file and converts it to a data.frame capable of 
  # converting the position coordinates of the query vcf back to that of the coordinates of the
  # Type reference sequence
  
  # chain_file <- P1_chainFile
  chain_table <- read_lines(chain_file) # read in chain file
  chain_table <- gsub(pattern = "\"", replacement = "", x = chain_table) # remove spurious "\" characters
  chain_table <- chain_table[!chain_table == ""] # remove new lines at end of each section
  chr_idx <- grep("chain", chain_table) # index section headers
  if(remove_mito) {
    # remove mitochondrial sequence if present and is present as the final section of the chain file
    mito_idx <- chr_idx[length(chr_idx)]
    chain_table <- chain_table[1:(mito_idx - 1)]
    chr_idx <- chr_idx[1:(length(chr_idx) - 1)]
  } 
  end_idx <- length(chain_table)
  value_idx <- data.frame(from = chr_idx + 1, to = c(chr_idx[2:length(chr_idx)] - 1, end_idx)) # dataframe of section blocks
  chr_headers <- chain_table[chr_idx] # get section headers
  chr_info <- str_split(chr_headers, " ", simplify = T) %>% as.data.frame() # turn headers into dataframe
  col_names <- c("CHROM", "length", "strand", "start", "end") # rename dataframe colnames
  colnames(chr_info) <- c("null", "score", paste0("Ref_", col_names), paste0("Qry_", col_names), "ID")
  chrom_names <- str_pad(1:nrow(chr_info), width = 2, side = "left", pad = "0") # get chromosome names
  
  Ref_chrom_starts <- cumsum(c(1, chr_info$Ref_length[1:(nrow(chr_info) - 1)]))
  Qry_chrom_starts <- cumsum(c(1, chr_info$Qry_length[1:(nrow(chr_info) - 1)]))
  
  chain_df <- data.frame(NULL)
  for (ch in 1:nrow(chr_info)) {
    # ch = 1
    # subName <- chain_table[chr_idx[ch]]
    sub_chain <- chain_table[value_idx$from[ch]:value_idx$to[ch]]
    sub_df <- colsplit(sub_chain, " ", names = c("block", "Ref_diff", "Qry_diff"))
    sub_df[is.na(sub_df)] <- 0
    sub_df$cs_block <- cumsum(sub_df$block)
    sub_df$cs_Ref_diff <- cumsum(sub_df$Qry_diff) - cumsum(sub_df$Ref_diff)
    sub_df$cs_Qry_diff <- cumsum(sub_df$Ref_diff) - cumsum(sub_df$Qry_diff)
    sub_df$Ref_POS <- sub_df$cs_block + cumsum(sub_df$Ref_diff) + 1 # cs_block is 0 indexed, so add 1 for position
    sub_df$Qry_POS <- sub_df$cs_block + cumsum(sub_df$Qry_diff) + 1
    sub_df[1, c("Ref_POS", "Qry_POS")] <- sub_df$cs_block[1] + 1
    sub_df$Ref_POSi <- sub_df$Ref_POS + Ref_chrom_starts[ch] - 1 # chrom_starts is 1 indexed, so -1 to add intervening chroms
    sub_df$Qry_POSi <- sub_df$Qry_POS + Qry_chrom_starts[ch] - 1
    sub_df$CHROM <- chrom_names[ch]
    chain_df <- rbind(chain_df, sub_df)
  }
  chain_df$CHROM <- factor(chain_df$CHROM)
  return(chain_df)
}

import_depths <- function(depthDir, callSet = "BY") {
  # depthDir <- paste0(dataDir, "depth_metrics/")
  dir_list <- list.files(path = depthDir)
  depth_list <- dir_list[grep(callSet, dir_list)]
  depth_out <- data.frame(NULL)
  for (f in 1:length(depth_list)) {
    # f=1
    ID_path <- paste0(depthDir, depth_list[f])
    id <- substr(depth_list[f], 1, 5)
    tx <- substr(id, 1, 1)
    depth_table <- read_delim(ID_path, delim = "\t", 
                              skip = 8, comment = "#", progress = F)
    colnames(depth_table)[2] <- "count"
    nc_table <- depth_table %>% filter(coverage <= 6)
    total_nc <- sum(nc_table$count)
    total_sites <- sum(depth_table$count)
    stats_table <- read_delim(ID_path, delim = "\t", 
                              skip = 6, n_max = 1, progress = F) %>% 
      select(contains("MEDIAN"), contains("EXC"))
    ID_depth <- data.frame(ID = id, Tx = tx, callset = callSet, 
                           n_sites = total_sites, n_low_cover = total_nc, 
                           n_valid = total_sites - total_nc)
    ID_depth <- cbind(ID_depth, stats_table)
    depth_out <- rbind(depth_out, ID_depth)
  }
  return(depth_out)
}

ImportSuiLOH <- function(Ref_LOH_file) {
  if(Ref_LOH_file == "default") {
    Ref_LOH_file <- paste0(data_dir, "Sui_etal_2020_LOH_tables.xlsx")
  }
  require(readxl)
  require(zoo)
  roman_chr <- factor(as.character(as.roman(1:16)), levels = as.character(as.roman(1:16)))
  roman_df <- data.frame(chr_n = as.numeric(roman_chr), 
                         CHROM = str_pad(as.numeric(roman_chr), 2, pad = "0"), 
                         rom_CHROM = roman_chr)
  
  event_classes <- c(paste0("a", 1:2), paste0("b", 1:4), paste0("c", 1:20), paste0("d", 1:31))
  it_type <- c(rep("i", 2), rep("t", 4), rep("i", 20), rep("t", 31))
  cmplx <- c(rep("s", 2), rep("s", 4), rep("c", 20), rep("c", 31))
  Sui_LOH_types <- data.frame(class = event_classes, it_type = it_type, complex = cmplx)
  
  # Genotype values follow the previous GT factor levels ("0/0" = 1, "0/1" = 2, "1/1" = 3)
  # Sui categorize simple and complex events according to a large set of designations
  # The following translates their categories to the genotypes of the tracts that make 
  # up each event
  Sui_GT_list <- list(a1 = c(2, 1, 2), a2 = c(2, 3, 2), b1 = c(3, 2), b2 = c(1, 2), 
                      b3 = c(2, 3), b4 = c(2, 1), c1 = c(2, 1, 2, 3, 2), c2 = c(2,1,3,2),
                      c3 = c(2,3,1,2), c4 = c(2,3,2,3,2), c5 = c(2,3,1,2,1,2), 
                      c6 = c(2,3,2,1,2), c7 = c(2,1,2,1,2), c8 = c(2,1,2,1,2,3,2), 
                      c9 = c(2,1,3,2,1,2), c10 = c(2,1,3,1,2), c11 = c(2,3,2,3,1,2),
                      c12 = c(2,3,1,3,2), c13 = c(2,1,2,1,2,1,2), c14 = c(2,1,2,3,1,2),
                      c15 = c(2,3,2,3,2,3,2), c16 = c(2,3,2,3,2,1,2), c17 = c(2,3,2,1,2,1,2), 
                      c18 = c(2,1,3,1,3,1,3,1,3,1,2), c19 = c(2,3,2), c20 = c(2,1,2), 
                      d1 = c(2,1,2,1), d2 = c(2,3,1), d3 = c(2,1,2,3), d4 = c(2,3,1,2),
                      d5 = c(2,3,1,3,1), d6 = c(2,3,2,3,2,1), d7 = c(2,1,3), d8 = c(2,3,2,1,2,3), 
                      d9 = c(2,3,2,3), d10 = c(3,2,3,1,2), d11 = c(2,3,1,3), d12 = c(1,3,2), 
                      d13 = c(1,2,1,2), d14 = c(3,2,3,2), d15 = c(3,2,1,2,1,2), 
                      d16 = c(2,1,3,1,3,2,1), d17 = c(1,2,1,3,1,3,2), d18 = c(2,1,2,1,2,1,3,1,2,3), 
                      d19 = c(3,1,3,2), d20 = c(3,2,1,2), d21 = c(1,2,3,2), d22 = c(1,2,3,2,3,1,2,1,2), 
                      d23 = c(2,3,1,2,3), d24 = c(2,3,2,3,2,3,2,3,2,3), d25 = c(1,3,1,2), 
                      d26 = c(2,1,2,1,2,3), d27 = c(1,2,1,2,1,2), d28 = c(1,2,1,2,3,2), 
                      d29 = c(2,3,2,3,2,1,2,3), d30 = c(2,1,2,1,2,1), d31 = c(3,1,2))
  
  GTs <- c("0/0", "0/1", "1/1")
  
  cn <- c("strain", "rom_CHROM", "event_type", "LOH_class", "sub_class", 
          "sub_start_POS", "sub_end_POS", "win_start_POS")
  
  # cn <- c(cn, "win_end_POS", "win_length", 
  #         "CON_tract_start", "CON_tract_end", "CON_length")
  
  SNP_bounds_table <- read_excel(Ref_LOH_file, sheet = 1, skip = 3, col_names = F, n_max = 2462) %>% 
    select(1:8) %>% rename_all(~cn) %>% rowwise() %>% 
    mutate(ID = colsplit(strain, "-", names = c("pre", "ID"))[2] %>% # Get standardized IDs from strain names
             unlist() %>% str_pad(., 3, pad = "0") %>% paste0("L", .)) %>%
    ungroup() %>% 
    mutate(CHROM = "00",
           rom_CHROM = na.locf(rom_CHROM),
           event_type = na.locf(event_type),
           LOH_class = na.locf(LOH_class))
  
  # Get standard chrom IDs from roman numeral
  for(chr in 1:nrow(roman_df)) {
    rmn <- roman_df$rom_CHROM[chr]
    i_rmn <- SNP_bounds_table$rom_CHROM == rmn
    SNP_bounds_table$CHROM[i_rmn] <- roman_df$CHROM[chr]
  }
  SNP_bounds_table$CHROM <- factor(SNP_bounds_table$CHROM, levels = roman_df$CHROM)
  i_crct <- SNP_bounds_table$ID == "L086" & 
              SNP_bounds_table$CHROM == "02" & 
              SNP_bounds_table$LOH_class == "d2"
  SNP_bounds_table$LOH_class[i_crct] <- "d4"
  
  # Give each LOH event a unique ID
  SNP_bounds_table$LOH_k <- NA
  i_head_rows <- !is.na(SNP_bounds_table$win_start_POS)
  SNP_bounds_table$LOH_k[i_head_rows] <- 1:sum(i_head_rows)
  
  SNP_bounds_table <- SNP_bounds_table %>% 
    mutate(LOH_k = na.locf(SNP_bounds_table$LOH_k)) %>% # fill in NAs with top value
    pivot_longer(cols = c(sub_start_POS, sub_end_POS), 
               values_to = "POS", names_to = "x") %>% 
    select(!c(x, win_start_POS))
  
  GT_from_class <- function(v) {
    l_class <- v[1]
    k_GTs <- rep(Sui_GT_list[[l_class]], each = 2) %>% head(., -1) %>% tail(., -1)
    return(GTs[k_GTs])
  }
  
  SNP_bounds_table <- SNP_bounds_table %>% 
                        group_by(LOH_k) %>% 
                        mutate(GT = factor(GT_from_class(LOH_class), levels = c("0/0", "0/1", "1/1"))) %>%
                        ungroup()
  
  SNP_bounds_table$POSi <- SNP_bounds_table %>% 
                        ConvertPosIndicies(pos_col = "POS", index_out = "POSi")
    
  
  GT_bounds <- SNP_bounds_table %>% 
    EstDataBounds(sui_gts = T) %>%
    GetLOHcoordinates(Het = T) %>%
    mutate(ID = factor(ID)) #%>%
    MergeComplexLOHs() %>%
    # MarkTerminalLOHs(ancHet = LOH_SNPs) %>%
    # filter(GT != "0/1")
  
  GT_bounds$start_POS <- ConvertPosIndicies(GT_bounds, 
                                                pos_col = "start_POSi", index_out = "POS")
  GT_bounds$end_POS <- ConvertPosIndicies(GT_bounds, 
                                              pos_col = "end_POSi", index_out = "POS")
  GT_bounds <- GT_bounds %>% CategoriesFromID(., "Lxxx", F)
  return(GT_bounds)
  
}

ImportDuttaLOH <- function(LOH_file, chrom_bounds = chrom_bounds_Ref) {
  if(LOH_file == "default") {
    stop()
    # LOH_file <- paste0(data_dir, "Sui_etal_2020_LOH_tables.xlsx")
  }
  # LOH_file <- Ref_LOH_file
  require(readxl)
  require(zoo)
  # roman_chr <- factor(as.character(as.roman(1:16)), levels = as.character(as.roman(1:16)))
  # roman_df <- data.frame(chr_n = as.numeric(roman_chr), 
  #                        CHROM = str_pad(as.numeric(roman_chr), 2, pad = "0"), 
  #                        rom_CHROM = roman_chr)
  
  cn <- c("CHROM", "est_start_POS", "est_end_POS","est_length", "length", "type", 
          "ID", "Line", "viability")
  
  LOH_table <- read_excel(LOH_file, sheet = 1, skip = 2, col_names = T) %>% 
    rename_all(~cn) %>%
    mutate(CHROM = factor(str_pad(CHROM, width = 2, pad = "0")),
           isTerm = grepl("Term", type),
           GT = "0/0") %>% 
    select(-c(viability, type))
  
  ID_cols <- LOH_table$ID %>% 
    str_split(., "-", simplify = T) %>% 
    as.data.frame() %>% 
    mutate(Line = paste0(substr(V1, 1, 1), "0", substr(V1, 2, 2)), 
           Rep = str_pad(V2, 2, pad = "0"), 
           ID = paste0(Line, "_", Rep)) %>% 
    select(!contains("V"))
  
  LOH_table <- cbind(ID_cols, LOH_table %>% select(!c(Line, ID))) %>% mutate(ID = factor(ID), Line = factor(Line))
  LOH_table$est_start <- ConvertPosIndicies(LOH_table, pos_col = "est_start_POS", index_out = "POSi")
  LOH_table$est_end <- ConvertPosIndicies(LOH_table, pos_col = "est_end_POS", index_out = "POSi")
  
  ch_rows <- data.frame(NULL)
  for(id in levels(LOH_table$ID)) {
    id_table <- LOH_table %>% filter(ID == id)
    missing_ch <- chrom_bounds$CHROM[!chrom_bounds$CHROM %in% id_table$CHROM]
    if(length(missing_ch) > 0) {
      ch_row <- id_table[1, ]
      for(ch in missing_ch) {
        ch_i <- chrom_bounds$CHROM == ch
        ch_len <- chrom_bounds$length[ch_i]
        ch_start <- chrom_bounds$start[ch_i]
        ch_end <- chrom_bounds$end[ch_i]
        ch_row_i <- ch_row %>%
          mutate(CHROM = ch, est_start_POS = 1, est_end_POS = ch_len, est_start = ch_start, est_end = ch_end, GT = "0/1")
        ch_rows <- rbind(ch_rows, ch_row_i)
      }
    }
  }
  LOH_table <- LOH_table %>% rbind(., ch_rows) %>% arrange(ID, CHROM, est_start_POS)
  
  return(LOH_table)
}

ImportPankajamLOH <- function(LOH_file, chrom_bounds = chrom_bounds_Ref) {
  # LOH_file <- Ref_LOH_file
  require(zoo)
  require(readr)
  # roman_chr <- factor(as.character(as.roman(1:16)), levels = as.character(as.roman(1:16)))
  # roman_df <- data.frame(chr_n = as.numeric(roman_chr), 
  #                        CHROM = str_pad(as.numeric(roman_chr), 2, pad = "0"), 
  #                        rom_CHROM = roman_chr)
  
  cn <- c("ID", "CHROM_start_end", "est_length", "GT","centromere_dist", "telomere_dist", "telomere_arm", "blank")
  
  LOH_table <- read_tsv(LOH_file, skip = 1, col_names = cn) %>% 
    select(-blank) %>%
    mutate(est_length = round(est_length),
           GT = factor(ifelse(GT == "S288c", "0/0", "1/1"), levels = c("0/0", "0/1", "1/1")))
  
  LOH_table_CHROM_POS <- ColSplit(LOH_table$CHROM_start_end, pat = ":", nms = c("CHROM", "start_end"))
  
  LOH_table_CHROM_POS <- cbind(CHROM = gsub("chr", "", LOH_table_CHROM_POS$CHROM),
                               ColSplit(LOH_table_CHROM_POS$start_end, 
                                        pat = "-", 
                                        nms = c("est_start_POS", "est_end_POS"))) %>%
                          mutate(CHROM = factor(str_pad(as.numeric(CHROM), 2, pad = "0")),
                               est_start_POS = floor(as.numeric(est_start_POS)),
                               est_end_POS = ceiling(as.numeric(est_end_POS)))
  

  # Get standard chrom IDs from roman numeral

  LOH_table_ID <- LOH_table$ID %>% ColSplit(., pat = "_", nms = c("Line", "Rep")) %>%
                    mutate(Line = factor(Line),
                           Rep = factor(str_pad(Rep, 2, pad = "0"))) %>%
                    mutate(ID = factor(paste(Line, Rep, sep = "_")))
  LOH_table_ID <- LOH_table_ID %>% mutate(Line = "L", ID = paste0(Line, Rep))
  # LOH_table_ID <- cbind(ColSplit(LOH_table_ID$Line,
  #                pat = "/",
  #                nms = c("P1", "P2")),
  #                LOH_table_ID)
  # 
  LOH_table <- cbind(LOH_table_CHROM_POS, LOH_table_ID, LOH_table %>% 
                       select(-c("ID", "CHROM_start_end"))) %>%
                       arrange(ID, CHROM, est_start_POS)
  
  LOH_table$est_start <- ConvertPosIndicies(LOH_table, pos_col = "est_start_POS", index_out = "POSi")
  LOH_table$est_end <- ConvertPosIndicies(LOH_table, pos_col = "est_end_POS", index_out = "POSi")
  missing_chrs <- LOH_table[0, ]
  for(id in LOH_table$ID) {
    # id = "S/R_011"
  id_LOH <- LOH_table %>% filter(ID == id)
  missing_ch <- chrom_bounds$CHROM[!chrom_bounds$CHROM %in% id_LOH$CHROM]
  if(length(missing_ch) > 0) {
    ch_row <- id_LOH[1, ]
    ch_rows <- id_LOH[0, ]
    for(ch in missing_ch) {
      ch_i <- chrom_bounds$CHROM == ch
      ch_len <- chrom_bounds$length[ch_i]
      ch_start <- chrom_bounds$start[ch_i]
      ch_end <- chrom_bounds$end[ch_i]
      ch_row_i <- ch_row %>%
        mutate_all(~ NA) %>%
        mutate(CHROM = ch, est_start_POS = 1, est_end_POS = ch_len, 
               Rep = ch_row$Rep, Line = ch_row$Line, ID = id,
               GT = "0/1", est_length = ch_len, est_start = ch_start, est_end = ch_end)
      ch_rows <- rbind(ch_rows, ch_row_i)
    }
    missing_chrs <- missing_chrs %>% rbind(., ch_rows)
  }
  }
  LOH_table <- rbind(LOH_table, missing_chrs) %>% 
                  arrange(ID, CHROM, est_start_POS) %>%
                  mutate(start_POS = est_start_POS,
                         end_POS = est_end_POS)
  
  return(LOH_table)
}

ParseParentVCF <- function(vcf_path., sort_chroms = T, remove_mito = T, remove_multiAllelics = T, depth_cols = F) {
  # vcf_path. <- P2xS288C_SNPs_file
  vcf_in <- read.table(vcf_path.)
  ## Extract column header from commented section of VCF
  # Pull first 100 lines from file as text
  hdr_full <- readLines(vcf_path., n = 120)
  contigs <- hdr_full[grep("^\\s*##contig=", hdr_full)]
  contig_names <- sapply(strsplit(contigs, ","), "[[", 1) 
  contig_names <- sapply(strsplit(contig_names, "="), "[[", 3)
  if(sort_chroms) {
    contigs <- contigs[order(contig_names)]
    contig_names <- contig_names[order(contig_names)]
  }
  contig_lengths = sapply(strsplit(contigs, ","), "[[", 2)
  chrom_lengths <- gsub("[^0-9]", "", contig_lengths) %>% as.numeric()
  VCFhdr <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "null", "FORMAT")
  colnames(vcf_in) <- VCFhdr
  vcf_in <- vcf_in[, VCFhdr[c(1, 2, 4, 5, 6, 10)]]
  if(remove_mito) {
    mito_idx <- length(contig_names)
    vcf_in <- vcf_in %>% filter(CHROM != contig_names[mito_idx])
    contig_names <- contig_names[-mito_idx]
    chrom_lengths <- chrom_lengths[-mito_idx]
  }
  if(remove_multiAllelics) {
  # There are a few sites that have calls for two alt alleles from the RMxBY alignment. Filter out those sites.
    i_multiAllele <- grepl(",", vcf_in$ALT)
    cat("Number of multi-allelic sites removed: ", sum(i_multiAllele))
    if(sum(i_multiAllele) > 0) {
      vcf_in <- vcf_in[!i_multiAllele, ]
    }
  }
  # Some data handling requires a unique index for each position, while positions are reused among CHROMs
  vcf_in$CHROM_ID <- factor(vcf_in$CHROM, levels = contig_names)
  # chr_len <- length(levels(vcf_in$CHROM_ID))
  vcf_in$CHROM <- factor(str_pad(as.numeric(vcf_in$CHROM_ID), width = 2, pad = "0"))
  chrom_diffs <- data.frame(CHROM_ID = contig_names, diff = c(0, cumsum(chrom_lengths[1:length(chrom_lengths) - 1])))
  vcf_in$POSi <- vcf_in$POS
  # Loop to gather calculate genome-wide position indicies by adding the 
  # cumulative chromosome lengths to each successive CHROM. 
  # CHROM 01 requires no modification
  for (chrom in contig_names) {
    # chrom <- "NC_001134.8"
    #rm(chrom)
    diff_idx <- chrom_diffs$CHROM_ID == chrom
    vcf_idx <- vcf_in$CHROM_ID == chrom
    vcf_in$POSi[vcf_idx] <- vcf_in$POS[vcf_idx] + chrom_diffs$diff[diff_idx]
  }
  
  phsdColNames <- c("GT", "TotDP", "AlleleDP", "Ref_DP", "Ref_GQ", "Alt_DP", "Alt_GQ")
  FrmtCols <- colsplit(vcf_in[, "FORMAT"], ":", phsdColNames)
  # FrmtCols$ID <- substr(col_suffix, 1, 5)
  # in-phase genotypes are indicated by a "|", needs to be changed to "/" for consistency
  FrmtCols$GT <- gsub(pattern="|", replacement="/", FrmtCols$GT, fixed = T)
  
  if(depth_cols & sum(is.na(FrmtCols$AlleleDP)) < nrow(FrmtCols)) {
    ADCols <- colsplit(FrmtCols$AlleleDP, ",", c("Ref_DP", "Alt_DP"))
    ADCols$Ref_DP <- as.numeric(ADCols$Ref_DP)
    AltDPcols <- colsplit(ADCols$Alt_DP, ",", 
                          c("Alt_DP", "Alt2_DP", "excess"))
    
    i_NAalleles <- apply(AltDPcols, 2, function(x) sum(is.na(x)) == length(x))
    AltDPcols <- AltDPcols[, !i_NAalleles]
    if(is.numeric(AltDPcols) | is.character(AltDPcols)) {
      AltDPcols <- data.frame(Alt_DP = as.numeric(AltDPcols))
    } else {
      AltDPcols <- as.data.frame(lapply(AltDPcols, as.numeric))
    }
    
    fract_Ref_v <- ADCols$Ref_DP/(ADCols$Ref_DP + apply(AltDPcols, 
                                                        MARGIN = 1, 
                                                        sum, na.rm = T))
    Sum_DP_v <- ADCols$Ref_DP + apply(AltDPcols, MARGIN = 1, sum, na.rm = T)
    
    sampleGTDP <- cbind(GT = FrmtCols$GT, 
                        Ref_DP = ADCols$Ref_DP, 
                        AltDPcols, 
                        Sum_DP = Sum_DP_v, 
                        f_Ref = fract_Ref_v,
                        Ref_GQ = as.numeric(FrmtCols$Ref_GQ),
                        Alt_GQ = as.numeric(FrmtCols$Alt_GQ))
  } else {
    sampleGTDP <- data.frame(GT = FrmtCols$GT)
  }
  GTs <- unique(FrmtCols$GT)
  alt_GTs <- sort(GTs[!(GTs %in% c("./.", "0/0", "0/1", "1/1"))])
  GTlvls <- c("./.", "0/0", "0/1", "1/1", alt_GTs)
  sampleGTDP$GT <- factor(sampleGTDP$GT, levels = GTlvls)
  vcf_in <- cbind(vcf_in[, c(VCFhdr[c(1, 2)], "POSi", VCFhdr[c(4, 5, 6)])], sampleGTDP)
  vcf_in <- vcf_in %>% mutate(REF = toupper(REF), ALT = toupper(ALT))
  return(vcf_in)
}

HC_multiVcfParse_allVar <- function(vcf_file., max_chrs = 16, verbose = F) {
  ## takes as input a VCF file output from GATK CombineGVCFs => GenotypeGVCFs
  # This file contains all samples from a founder group, with each sample's genotype
  # information occupying a single column
  # vcf_file. <- P1_file
  
  vcf_in <- read.table(vcf_file., stringsAsFactors = F)
  cat("VCF read in\n")
  
  # Extract column header from commented section of VCF
  hdr_full <- readLines(vcf_file., n = 120)
  skip <- max(grep("^\\s*##", hdr_full))
  # Extract header line, tab-separated values to vector,
  # remove "#" from CHROM, name as dataframe columns
  hdr_raw <- hdr_full[(skip + 1)]
  # Split header text into column name vector
  hdr_vctr <- unlist(strsplit(hdr_raw, split="\t"))
  # Remove "#" from CHROM
  hdr_vctr[1] <- substr(hdr_vctr[[1]], start = 2, stop = 6)
  # Set column names
  colnames(vcf_in) <- hdr_vctr
  # Remove unneeded columns
  vcf_in <- select(vcf_in, -ID, -FILTER, -INFO, -FORMAT)
  
  # Get chromosome length info
  contigs <- hdr_full[grep("^\\s*##contig=", hdr_full)]
  contig_lengths = sapply(strsplit(contigs, ","), "[[", 2)
  chrom_lengths <- as.numeric(gsub("[^0-9]", "", contig_lengths))[1:max_chrs]
  vcf_in$chrom_n <- as.numeric(factor(vcf_in$CHROM))
  vcf_in$CHROM <- factor(str_pad(vcf_in$chrom_n, 2, pad = "0"))
  
  if(max(vcf_in$chrom_n) >= (max_chrs + 1)) {
    vcf_in <- filter(vcf_in, !CHROM %in% c(as.character((max_chrs + 1):max(vcf_in$chrom_n))))
  }
  
  chrom_indcs <- cumsum(c(0, chrom_lengths[1:(max_chrs - 1)]))
  vcf_in$POSi <- vcf_in$POS + chrom_indcs[as.numeric(vcf_in$CHROM)]
  
  sampleColNames <- c("GT", "AlleleDP", "Sum_DP", "GQ", "PGT", "PID", "PhredLike", "PS")
  nonsample_cols <- c("CHROM", "POS", "REF", "ALT", "QUAL", "FORMAT", "POSi")
  vcf_long <- vcf_in %>% 
    pivot_longer(cols = !contains(nonsample_cols), 
                 names_to = "ID", values_to = "raw_sample_info") %>%
    arrange(ID, POSi)
  
  vcf_long <- vcf_long %>%
    mutate(raw_sample_info = gsub("|", "/", raw_sample_info, fixed = TRUE)) %>%
    separate(raw_sample_info, into = sampleColNames, sep = ":", 
             extra = "merge", fill = "right") %>%
    separate(ALT, into = c("ALT", "ALT_excess"), sep = ",", 
             extra = "merge", fill = "right") %>%
    separate(AlleleDP, into = c("Ref_DP", "Alt_DP", "DP_excess"), sep = ",", 
             extra = "merge", fill = "right") %>%
    mutate(across(c(Ref_DP, Alt_DP), as.numeric),
           Sum_DP = Ref_DP + Alt_DP) %>%
    select(-contains("excess"), -contains(sampleColNames[5:8]))
  
  vcf_long <- cbind(select(vcf_long, CHROM:POS),
                    select(vcf_long, POSi),
                    select(vcf_long, REF:QUAL),
                    select(vcf_long, GT:GQ),
                    select(vcf_long, ID),
                    stringsAsFactors = FALSE)
  
  vcf_long <- filter(vcf_long, GT %in% c("0/0", "0/1", "1/1"))
  vcf_long$GT <- factor(vcf_long$GT, levels = c("0/0", "0/1", "1/1"))
  vcf_long$GQ <- as.numeric(vcf_long$GQ)
  vcf_long$CHROM <- factor(vcf_long$CHROM)
  return(vcf_long)
}
