# some functions to harmonize data
# re-format the SNP IDs in tobit results (since the .raw files were used, the IDs were as "rs..._eff-allele")
library(stringr)

format_snpids <- function(tobit_result, id_column){
  
  if(!requireNamespace("stringr", quietly = TRUE)) {
    stop("Need to install the 'stringr' package: install.packages('stringr')")
  }
  
  df <- tobit_result   # <-- THIS WAS MISSING
  
  # ensure character
  df[[id_column]] <- as.character(df[[id_column]])
  
  # Regex that expects strings like:
  # X1.16516303_TAA_T_TAA
  pat_full <- "^X?([^\\.]+)\\.([0-9]+)_([^_]+)_([^_]+)_([^_]+)$"
  
  m <- stringr::str_match(df[[id_column]], pat_full)
  # m columns: [,1] full match, [,2]=chr [,3]=pos [,4]=ref [,5]=alt [,6]=tested
  
  # Prepare output columns
  df$snp_id_fixed <- NA_character_
  df$tested_allele <- NA_character_
  
  matched <- which(!is.na(m[,1]))
  if(length(matched) > 0){
    chr <- m[matched, 2]
    pos <- m[matched, 3]
    ref <- m[matched, 4]
    alt <- m[matched, 5]
    tested <- m[matched, 6]
    
    df$snp_id_fixed[matched] <- paste0(chr, ":", pos, "_", ref, "_", alt)
    df$tested_allele[matched] <- tested
  }
  
  not_matched <- which(is.na(df$snp_id_fixed))
  if(length(not_matched) > 0){
    simples <- df[[id_column]][not_matched]
    tested2 <- sub(".*_(\\w+)$", "\\1", simples)
    base_id <- sub("_(\\w+)$", "", simples)
    base_id <- gsub("^X", "", base_id)
    base_id <- gsub("\\.", ":", base_id)
    
    df$snp_id_fixed[not_matched] <- base_id
    df$tested_allele[not_matched] <- tested2
  }
  
  df$snp_id_original <- df[[id_column]]
  df$snp_id <- df$snp_id_fixed
  df$snp_id_fixed <- NULL
  
  return(df)
}

remove_suffix_number <- function(tobit_result, id_column) {
  df <- tobit_result
  df[[id_column]] <- as.character(df[[id_column]])
  df[[id_column]] <- sub("_[0-9]+$", "", df[[id_column]])

  return(df)
}

library(rtracklayer)
library(GenomicRanges)
# liftover files from GRCh37 to 38, for the exposure GWAS (not necessary here though as we have both build37)
perform_liftover <- function(exp_dat,
                             chain_file = "/MR/hg19ToHg38.over.chain") {
  
  exp_37 <- exp_dat
  exp_37$chr <- paste0("chr", exp_37$chr.exposure)
  
  ch <- rtracklayer::import.chain(chain_file)
  
  gwas_ranges <- GenomicRanges::GRanges(
    seqnames = exp_37$chr,
    ranges = IRanges::IRanges(
      start = exp_37$pos.exposure,
      end   = exp_37$pos.exposure
    ),
    strand = "*",
    SNPS = exp_37$SNP
  )
  
  # seqlevelsStyle() line REMOVED — already UCSC-style
  
  liftover_output <- rtracklayer::liftOver(gwas_ranges, ch)
  liftover_success <- unlist(liftover_output)
  
  result <- data.frame(
    CHR = as.character(GenomicRanges::seqnames(liftover_success)),
    POS = GenomicRanges::start(liftover_success),
    SNP = liftover_success$SNPS,
    stringsAsFactors = FALSE
  )
  
  original <- data.frame(
    CHR = exp_37$chr,
    POS = exp_37$pos.exposure,
    SNP = exp_37$SNP,
    stringsAsFactors = FALSE
  )
  
  return(list(coords_38 = result, coords_37 = original))
}
# match and assign rsids to the outcome dataframes
library(dplyr)
match_rsid_outcome <- function(exp_df,
                               coords_df,
                               outcome_df,
                               chr_col,
                               pos_col,
                               ea_col,
                               oa_col) {
  
  library(data.table)
  
  # Convert to data.table
  setDT(exp_df)
  setDT(coords_df)
  setDT(outcome_df)
  
  # -------------------------
  # Prepare exposure data
  # -------------------------
  coords_df[, CHR := gsub("^chr", "", CHR)]
  
  exp_coords <- merge(
    exp_df,
    coords_df[, .(SNP, CHR, POS)],
    by = "SNP",
    all.x = TRUE
  )
  
  # Normalise exposure alleles (CRITICAL FIX)
  exp_coords[, `:=`(
    effect_allele.exposure = toupper(effect_allele.exposure),
    other_allele.exposure  = toupper(other_allele.exposure)
  )]
  
  # Build allele-aware IDs
  exp_coords[, `:=`(
    ID1 = paste(CHR, POS, effect_allele.exposure, other_allele.exposure, sep = ":"),
    ID2 = paste(CHR, POS, other_allele.exposure, effect_allele.exposure, sep = ":"),
    coord_id = paste0(CHR, ":", POS)
  )]
  
  lookup <- unique(exp_coords[, .(SNP, coord_id, ID1, ID2)])
  
  # -------------------------
  # Prepare outcome data
  # -------------------------
  outcome_df[, coord_id := paste0(
    get(..chr_col), ":", get(..pos_col)
  )]
  
  subset_outcome <- outcome_df[coord_id %in% lookup$coord_id]
  
  # Normalise outcome alleles (CRITICAL FIX)
  subset_outcome[, `:=`(
    EA = toupper(get(..ea_col)),
    OA = toupper(get(..oa_col))
  )]
  
  subset_outcome[, ID := paste(
    get(..chr_col),
    get(..pos_col),
    EA,
    OA,
    sep = ":"
  )]
  
  # -------------------------
  # Match
  # -------------------------
  matched <- subset_outcome[
    ID %in% lookup$ID1 | ID %in% lookup$ID2
  ]
  
  # Attach rsIDs
  matched <- merge(
    matched,
    lookup[, .(coord_id, SNP)],
    by = "coord_id",
    all.x = TRUE
  )
  
  # -------------------------
  # Reporting
  # -------------------------
  snps_present <- unique(matched$SNP)
  snps_missing <- setdiff(exp_coords$SNP, snps_present)
  
  return(list(
    outcome_extracted = matched,
    snps_present = snps_present,
    snps_missing = snps_missing
  ))
}
