# sftp was not working thus container censGWAS was not uploaded, functions copied and customized from censGWAS (Deng et al. 2025)
# in order to run mvmr, we need the estimates for all variants for all hormones
# mkdir TOBIT_new; rm TOBIT_new; mkdir TOBIT_dec21
# select candidate variants, now we add extra marks for the strata separately

tobit_dir <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
# EXTRACT CANDIDATE IDS
# function to extract genotype information (chromosome, SNP ID, reference allele) based on SNP ID
# extract information from the summary statistics to make the textfiles for sequencing data extraction by PLINK
# gwas_sumstats: the GWAS summary statistics file path
# id_candidates: list of combined SNP IDs extracted from COJO
# CHR_colname: the column name for chromosome number; POS_colname: ... for position number; SNP_colname: ... for SNP ID
# EFF_colname: ... for effect (tested) allele; OTHER_colname: ... for the other (untested) allele; AF_colname: ... for the alelle frequency of the tested allele
# outputs: extracted_info contains all information; to_export only contains the chromosome number, id, and reference allele
extract_genetic_info <- function(gwas_sumstats, id_candidates, CHR_colname, POS_colname, SNP_colname, EFF_colname, OTHER_colname, AF_colname){
  
  # select relevant columns from gwas summary statistics
  subsetted <- gwas_sumstats[gwas_sumstats[, SNP_colname] %in% id_candidates, ]
  subsetted <- subsetted[!duplicated(subsetted[,SNP_colname]), ]

  extracted_info <- subsetted[,c(CHR_colname, POS_colname, SNP_colname, EFF_colname, OTHER_colname, AF_colname)]
  if (EFF_colname != "A1"){
    # allele2 is the effect allele in saige, if it is > 0.5, it should be the reference

    for (snp in id_candidates){
      print(snp)
      if (length(which(subsetted[,SNP_colname]==snp))>0){
        if (subsetted[subsetted[, SNP_colname] == snp, AF_colname] > 0.5){
          print(paste0("the effect allele is the major allele, swapping REF and ALT for SNP: ", snp))
          extracted_info[extracted_info[, SNP_colname] == snp, EFF_colname] <- subsetted[subsetted[, SNP_colname] == snp, OTHER_colname]
          extracted_info[extracted_info[, SNP_colname] == snp, OTHER_colname] <- subsetted[subsetted[, SNP_colname] == snp, EFF_colname]
          extracted_info[extracted_info[, SNP_colname] == snp, AF_colname] <- 1-subsetted[subsetted[, SNP_colname] == snp, AF_colname]
        }
      
      }
    }
  } 

  to_export <- extracted_info[, c(CHR_colname, SNP_colname, EFF_colname)]
  colnames(to_export) <- c("chr", "snps", "ref")
  return(list(extracted_info=extracted_info, to_export=to_export))
}

# EXTRACT THE CLUMPED SNPs to make into the table containing chromosome number and ID
get_clump_candidates <- function(clump_file_prefix){
  clump_file_list <- list.files(path = dirname(clump_file_prefix), 
                               pattern = paste0(basename(clump_file_prefix), ".*\\clumps$"), 
                               full.names = TRUE)
  if(length(clump_file_list) == 0){
    stop("No clump candidate files found with prefix: ", clump_file_prefix)
  }
  for (file in clump_file_list){
    file_data <- read.table(file, header=TRUE, stringsAsFactors = FALSE, colClasses = "character", comment.char="")
    if(!exists("all_clump_data")){
      all_clump_data <- file_data
    } else {
      all_clump_data <- rbind(all_clump_data, file_data)
    }
  }
  all_clump_data <- all_clump_data[, c("X.CHROM", "ID")]
  return(all_clump_data) # clumping result does not have tested_allele info
}

# record and merge clumped SNPs
# estradiol
# there's not many, we can directly list the IDs
estradiol_snp_list <- c("rs758982947", "rs58400555", "rs75770066", "rs1647104", "rs16991615","rs12432278", "rs118109109", "rs11031005", "rs1799941")

# testosterone
clump_dir <- "/CLUMP_Okt10/CLUMP_dec10" # the newly clumped ones
# from premenopausal
clump_file_prefix <- paste0(clump_dir, "/premp_testo_chr")
clump_candidates_premp <- get_clump_candidates(clump_file_prefix) # 30
write.table(clump_candidates_premp, file= paste0(tobit_dir, "/premp_testo_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# from perimenopausal
clump_file_prefix <- paste0(clump_dir, "/perimp_testo_chr")
clump_candidates_perimp <- get_clump_candidates(clump_file_prefix) # 21
write.table(clump_candidates_perimp, file= paste0(tobit_dir, "/perimp_testo_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# from postmenopausal
clump_file_prefix <- paste0(clump_dir, "/postmp_testo_chr")
clump_candidates_postmp <- get_clump_candidates(clump_file_prefix) # 127
write.table(clump_candidates_postmp, file= paste0(tobit_dir, "/postmp_testo_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# from hrt
clump_file_prefix <- paste0(clump_dir, "/hrt_testo_chr")
clump_candidates_hrt <- get_clump_candidates(clump_file_prefix) # 5
write.table(clump_candidates_hrt, file= paste0(tobit_dir, "/hrt_testo_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# combine the list
testosterone_snps_df <- rbind(clump_candidates_premp, clump_candidates_perimp, clump_candidates_postmp, clump_candidates_hrt)
testosterone_snp_list <- unique(testosterone_snps_df$ID) # 163

# SHBG
# from premenopausal
clump_file_prefix <- paste0(clump_dir, "/premp_shbg_chr")
clump_candidates_premp <- get_clump_candidates(clump_file_prefix) # 33
write.table(clump_candidates_premp, file= paste0(tobit_dir, "/premp_shbg_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# from perimenopausal
clump_file_prefix <- paste0(clump_dir, "/perimp_shbg_chr")
clump_candidates_perimp <- get_clump_candidates(clump_file_prefix) # 31
write.table(clump_candidates_perimp, file= paste0(tobit_dir, "/perimp_shbg_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# from postmenopausal
clump_file_prefix <- paste0(clump_dir, "/postmp_shbg_chr")
clump_candidates_postmp <- get_clump_candidates(clump_file_prefix) # 182
write.table(clump_candidates_postmp, file= paste0(tobit_dir, "/postmp_shbg_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# from hrt
clump_file_prefix <- paste0(clump_dir, "/hrt_shbg_chr")
clump_candidates_hrt <- get_clump_candidates(clump_file_prefix) # 3
write.table(clump_candidates_hrt, file= paste0(tobit_dir, "/hrt_shbg_clumped.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
# combine
shbg_snps_df <- rbind(clump_candidates_premp, clump_candidates_perimp, clump_candidates_postmp, clump_candidates_hrt)
shbg_snp_list <- unique(shbg_snps_df$ID) # 230

# merge all SNP IDs
all_snp_list <- unique(c(estradiol_snp_list, testosterone_snp_list, shbg_snp_list)) # 400

# create dataframes containing the SNP candidate info to export and extracted in detail

# estradiol
# postmenopausal
gwas_file <- "postmp_gwas.RData"
load(gwas_file)
info_e2_postmp <- extract_genetic_info(
  gwas_sumstats = postmp_result,
  id_candidates = all_snp_list,
  CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
  EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
colnames(info_e2_postmp$extracted_info) <- c("CHR", "POS", "SNP", "Tested_Allele", "Other_allele", "EAF")
info_e2_postmp$extracted_info$N <- 133763
write.table(info_e2_postmp$to_export, file = paste0(tobit_dir, "/candidates_e2_postmp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_e2_postmp$extracted_info, file = paste0(tobit_dir, "/candidates_info_e2_postmp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(postmp_result)

# perimenopausal
gwas_file <- "perimp_gwas.RData"
load(gwas_file)
info_e2_perimp <- extract_genetic_info(
  gwas_sumstats = perimp_result,
  id_candidates = all_snp_list,
  CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
  EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
colnames(info_e2_perimp$extracted_info) <- c("CHR", "POS", "SNP", "Tested_Allele", "Other_allele", "EAF")
info_e2_perimp$extracted_info$N <- 33462
write.table(info_e2_perimp$to_export, file = paste0(tobit_dir, "/candidates_e2_perimp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_e2_perimp$extracted_info, file = paste0(tobit_dir, "/candidates_info_e2_perimp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(perimp_result)

# premenopausal
gwas_file <- "premp_gwas.RData"
load(gwas_file)
info_e2_premp <- extract_genetic_info(
  gwas_sumstats = premp_result,
  id_candidates = all_snp_list,
  CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
  EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
colnames(info_e2_premp$extracted_info) <- c("CHR", "POS", "SNP", "Tested_Allele", "Other_allele", "EAF")
info_e2_premp$extracted_info$N <- 35188
write.table(info_e2_premp$to_export, file = paste0(tobit_dir, "/candidates_e2_premp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_e2_premp$extracted_info, file = paste0(tobit_dir, "/candidates_info_e2_premp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(premp_result)

# hrt
gwas_file <- "hrt_gwas.RData"
load(gwas_file)
info_e2_hrt <- extract_genetic_info(
  gwas_sumstats = hrt_result,
  id_candidates = all_snp_list,
  CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
  EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
colnames(info_e2_hrt$extracted_info) <- c("CHR", "POS", "SNP", "Tested_Allele", "Other_allele", "EAF")
info_e2_hrt$extracted_info$N <- 14750
write.table(info_e2_hrt$to_export, file = paste0(tobit_dir, "/candidates_e2_hrt.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_e2_hrt$extracted_info, file = paste0(tobit_dir, "/candidates_info_e2_hrt.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(hrt_result)

# testosterone
# postmenopausal
gwas_file <- "TESTOSTERONE/post_testo.RData"
load(gwas_file)
info_testo_postmp <- extract_genetic_info(
    gwas_sumstats = post_testo_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_testo_postmp$extracted_info$N <- 142293
write.table(info_testo_postmp$to_export, file = paste0(tobit_dir, "/candidates_testo_postmp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_testo_postmp$extracted_info, file = paste0(tobit_dir, "/candidates_info_testo_postmp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(post_testo_result)

# perimenopausal
gwas_file <- "TESTOSTERONE/peri_testo.RData"
load(gwas_file)
info_testo_perimp <- extract_genetic_info(
    gwas_sumstats = peri_testo_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_testo_perimp$extracted_info$N <- 35611
write.table(info_testo_perimp$to_export, file = paste0(tobit_dir, "/candidates_testo_perimp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_testo_perimp$extracted_info, file = paste0(tobit_dir, "/candidates_info_testo_perimp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(peri_testo_result)

# premenopausal
gwas_file <- "TESTOSTERONE/pre_testo.RData"
load(gwas_file)
info_testo_premp <- extract_genetic_info(
    gwas_sumstats = pre_testo_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_testo_premp$extracted_info$N <- 37488
write.table(info_testo_premp$to_export, file = paste0(tobit_dir, "/candidates_testo_premp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_testo_premp$extracted_info, file = paste0(tobit_dir, "/candidates_info_testo_premp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(pre_testo_result)

# hrt
gwas_file <- "TESTOSTERONE/hrt_testo.RData"
load(gwas_file)
info_testo_hrt <- extract_genetic_info(
    gwas_sumstats = hrt_testo_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_testo_hrt$extracted_info$N <- 15714
write.table(info_testo_hrt$to_export, file = paste0(tobit_dir, "/candidates_testo_hrt.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_testo_hrt$extracted_info, file = paste0(tobit_dir, "/candidates_info_testo_hrt.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(hrt_testo_result)

# shbg
# postmenopausal
gwas_file <- "SHBG/post_shbg.RData"
load(gwas_file)
info_shbg_postmp <- extract_genetic_info(
    gwas_sumstats = post_shbg_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_shbg_postmp$extracted_info$N <- 129570
write.table(info_shbg_postmp$to_export, file = paste0(tobit_dir, "/candidates_shbg_postmp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_shbg_postmp$extracted_info, file = paste0(tobit_dir, "/candidates_info_shbg_postmp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(post_shbg_result)

# perimenopausal
gwas_file <- "SHBG/peri_shbg.RData"
load(gwas_file)
info_shbg_perimp <- extract_genetic_info(
    gwas_sumstats = peri_shbg_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_shbg_perimp$extracted_info$N <- 32203
write.table(info_shbg_perimp$to_export, file = paste0(tobit_dir, "/candidates_shbg_perimp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_shbg_perimp$extracted_info, file = paste0(tobit_dir, "/candidates_info_shbg_perimp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
rm(peri_shbg_result)

# premenopausal
gwas_file <- "/proj/sens2017538/nobackup/yaqi_d/SHBG/pre_shbg.RData"
load(gwas_file)
info_shbg_premp <- extract_genetic_info(
    gwas_sumstats = pre_shbg_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_shbg_premp$extracted_info$N <- 33689
write.table(info_shbg_premp$to_export, file = paste0(tobit_dir, "/candidates_shbg_premp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_shbg_premp$extracted_info, file = paste0(tobit_dir, "/candidates_info_shbg_premp.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)

# hrt
gwas_file <- "SHBG/hrt_shbg.RData"
load(gwas_file)
info_shbg_hrt <- extract_genetic_info(
    gwas_sumstats = hrt_shbg_result,
    id_candidates = all_snp_list,
    CHR_colname = "CHR", POS_colname = "POS", SNP_colname = "MarkerID",
    EFF_colname = "Allele2", OTHER_colname = "Allele1", AF_colname = "AF_Allele2"
)
info_shbg_hrt$extracted_info$N <- 13926
write.table(info_shbg_hrt$to_export, file = paste0(tobit_dir, "/candidates_shbg_hrt.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)
write.table(info_shbg_hrt$extracted_info, file = paste0(tobit_dir, "/candidates_info_shbg_hrt.txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = TRUE)

# make genotype files
# from one of the "candidates...txt" file,  extract the chromosome numbers
# which is actually the "info_...$to_export" dataframe
chr_list <- unique(info_shbg_hrt$to_export$chr)
for (chr in chr_list){
  table_to_write <- info_shbg_hrt$to_export[info_shbg_hrt$to_export$chr == chr, c(2,3)]
  write.table(table_to_write, file = paste0(tobit_dir, "/candidates_all_chr", chr, ".txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = FALSE)
  write.table(table_to_write[, 1], file = paste0(tobit_dir, "/snpids_all_chr", chr, ".txt"), row.names = FALSE, sep = "\t", quote = FALSE, col.names = FALSE)
}

strata_list <- c("hrt", "post", "peri", "pre")

# estradiol
estradiol_path <- "ESTRADIOL/NONRELATED/" # the nonrelated
for (stratum in strata_list){
  # by chromosomes
  for (chr in chr_list){
    # retrieve the corresponding SNP list file
    snp_file <- paste0(tobit_dir, "/snpids_all_chr", chr, ".txt")
    geno_location <- "/UKBB_IMP_DOSAGE_V3_bim_bed/"
    if (chr == "X"|chr == 23) {
      path_pgen <- paste0(geno_location, "chrX.pgen")
      path_fam <- paste0(geno_location, "ukb41143.chrX.fam")
      path_bim <- paste0(geno_location, "chrX.dedup.bim")
    } else {
      path_pgen <- paste0(geno_location, "chr", chr, ".pgen")
      path_fam <- paste0(geno_location, "ukb41143.fam")
      path_bim <- paste0(geno_location, "chr", chr, ".dedup.bim")
    }
    id_file <- paste0(estradiol_path, "/", stratum, "_nonrel_ids.txt")
    # extract snp information
    #plink_command1 <- paste0("plink2 --pgen ", path_pgen, " --psam ", path_fam, " --pvar ", path_bim, " --keep ", id_file, " --extract ", snp_file, " --make-pgen --out ", tobit_dir, "/", stratum, "_estradiol_chr", chr, "_Geno")
    #system(plink_command1)

    export_allele_file <- paste0(tobit_dir, "/candidates_all_chr", chr, ".txt")
    plink_command2 <- paste0("plink2 --pfile ", tobit_dir, "/", stratum, "_estradiol_chr", chr, "_Geno --export A --export-allele ",  export_allele_file, " --out ", tobit_dir, "/", stratum, "_estradiol_chr", chr, "_Geno")
    system(plink_command2)
  }
}

# testosterone
testo_path="TESTOSTERONE/"
for (stratum in strata_list){
  for (chr in chr_list){
    snp_file <- paste0(tobit_dir, "/snpids_all_chr", chr, ".txt")
    geno_location <- "/UKBB_IMP_DOSAGE_V3_bim_bed/"
    if (chr == "X"|chr == 23) {
      path_pgen <- paste0(geno_location, "chrX.pgen")
      path_fam <- paste0(geno_location, "ukb41143.chrX.fam")
      path_bim <- paste0(geno_location, "chrX.dedup.bim")
    } else {
      path_pgen <- paste0(geno_location, "chr", chr, ".pgen")
      path_fam <- paste0(geno_location, "ukb41143.fam")
      path_bim <- paste0(geno_location, "chr", chr, ".dedup.bim")
    }
    id_file <- paste0(testo_path, "/", stratum, "_nonrel_ids.txt")

    plink_command1 <- paste0("plink2 --pgen ", path_pgen, " --psam ", path_fam, " --pvar ", path_bim, " --keep ", id_file, " --extract ", snp_file, " --make-pgen --out ", tobit_dir, "/", stratum, "_testo_chr", chr, "_Geno")
    system(plink_command1)

    export_allele_file <- paste0(tobit_dir, "/candidates_all_chr", chr, ".txt")
    plink_command2 <- paste0("plink2 --pfile ", tobit_dir, "/", stratum, "_testo_chr", chr, "_Geno --export A --export-allele ",  export_allele_file, " --out ", tobit_dir, "/", stratum, "_testo_chr", chr, "_Geno")
    system(plink_command2)
  }
}

# for SHBG, we could directly extract from the GWAS summary statistics

# run Tobit regression

# estradiol
library(parallel)
library(censReg)
library(broom)
estradiol_path <- "ESTRADIOL/NONRELATED/"
tobit_dir  <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
analyze_stratum_estradiol <- function(stratum){
  model_data <- data.frame(
    snp_id = character(), intercept = numeric(), slope = numeric(),
    se = numeric(), l95 = numeric(), u95 = numeric(),
    t_stat = numeric(), p_val = numeric(), stringsAsFactors = FALSE
  )
  for (chr in c(as.character(1:23))){
    print(paste0("Processing ", stratum, ", chr", chr))
    geno_file <- paste0(tobit_dir, "/", stratum, "_estradiol_chr", chr, "_Geno.raw")
    geno_data <- read.table(geno_file, header = TRUE)
    geno_data <- geno_data[, -c(1, 3:6)]

    pheno_covar <- read.table(paste0(estradiol_path, "/", stratum, "_nonrel.tsv"), header = TRUE, sep = "\t")
    merged_data <- merge(geno_data, pheno_covar, by = "IID")

    # depending on the stratum, the formula could be different
    if (stratum == "hrt") {
      covariates <- "age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "post") {
      covariates <- "age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "peri") {
      covariates <- "age,bmi,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else {
      # pre
      covariates <- "age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    }
    covariates <- gsub(",", "+", covariates)
    for (i in 2:ncol(geno_data)) {
      snp <- colnames(geno_data)[i]
      formula <- as.formula(paste0("est_lev_tf2 ~ ", snp, " + ", covariates))

      tryCatch(
        {
          tb_mod <- censReg(formula, data = merged_data, left = min(merged_data$est_lev_tf2))
          cis <- confint(tb_mod)[snp, ]
          tobit_model <- tidy(tb_mod)

          new_row <- data.frame(
            snp_id = snp,
            intercept = tobit_model$estimate[1],
            slope = tobit_model$estimate[2],
            se = tobit_model$std.error[2],
            l95 = cis[1],
            u95 = cis[2],
            t_stat = tobit_model$statistic[2],
            p_val = tobit_model$p.value[2]
          )
          model_data <- rbind(model_data, new_row)
        },
        error = function(e) {
          message(sprintf("Failed on SNP %s in stratum %s: %s", snp, stratum, e$message))
          new_row <- data.frame(snp_id = snp, intercept = NA, slope = NA, se = NA, l95 = NA, u95 = NA, t_stat = NA, p_val = NA)
          model_data <- rbind(model_data, new_row)
        }
      )
    }
  }
  f_stat <- (model_data$slope)^2 / (model_data$se)^2
  model_data <- cbind(model_data, f_stat)
  out_file <- paste0(tobit_dir, "/", stratum, "_estradiol_tobit.txt")
  write.table(model_data, file = out_file, sep = "\t", row.names = FALSE, quote = FALSE)
  return(stratum)
}

num_cores <- detectCores() - 1
strata_list <- c("hrt", "post", "peri", "pre")
results <- mclapply(strata_list, analyze_stratum_estradiol, mc.cores = num_cores)


# testosterone
library(parallel)
library(censReg)
library(broom)
testo_path = "TESTOSTERONE/"
tobit_dir  <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
analyze_stratum_testosterone <- function(stratum){
  model_data <- data.frame(
    snp_if = character(), intercept = numeric(), slope = numeric(),
    se = numeric(), l95 = numeric(), u95 = numeric(),
    t_stat = numeric(), p_val = numeric(), stringsAsFactors = FALSE
  )
  for (chr in c(as.character(1:23))){
    print(paste0("Processing ", stratum, ", chr", chr))
    geno_file <- paste0(tobit_dir, "/", stratum, "_testo_chr", chr, "_Geno.raw")
    geno_data <- read.table(geno_file, header = TRUE)
    geno_data <- geno_data[, -c(1, 3:6)]

    pheno_covar_file <- paste0(testo_path, "/", stratum, "_covar_pheno.tsv")
    pheno_covar <- read.table(pheno_covar_file, header = TRUE, sep = "\t")
    merged_data <- merge(geno_data, pheno_covar, by = "IID")

    # depending on the stratum, the formula could be different
    if (stratum == "hrt") {
      covariates <- "age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "post") {
      covariates <- "age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else if (stratum == "peri") {
      covariates <- "age,bmi,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    } else {
      # premenopausal
      covariates <- "age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center"
    }
    covariates <- gsub(",", "+", covariates)
    for (i in 2:ncol(geno_data)) {
      snp <- colnames(geno_data)[i]
      formula <- as.formula(paste0("testo_lev_tf2 ~ ", snp, " + ", covariates))

      tryCatch(
        {
          tb_mod <- censReg(formula, data = merged_data, left = min(merged_data$testo_lev_tf2))
          cis <- confint(tb_mod)[snp, ]
          tobit_model <- tidy(tb_mod)

          new_row <- data.frame(
            snp_id = snp,
            intercept = tobit_model$estimate[1],
            slope = tobit_model$estimate[2],
            se = tobit_model$std.error[2],
            l95 = cis[1],
            u95 = cis[2],
            t_stat = tobit_model$statistic[2],
            p_val = tobit_model$p.value[2]
          )
          model_data <- rbind(model_data, new_row)
        },
        error = function(e) {
          message(sprintf("Failed on SNP %s in stratum %s: %s", snp, stratum, e$message))
          new_row <- data.frame(snp_id = snp, intercept = NA, slope = NA, se = NA, l95 = NA, u95 = NA, t_stat = NA, p_val = NA)
          model_data <- rbind(model_data, new_row)
        }
      )
    }
  }
  f_stat <- (model_data$slope)^2 / (model_data$se)^2
  model_data <- cbind(model_data, f_stat)
  out_file <- paste0(tobit_dir, "/", stratum, "_testo_tobit.txt")
  write.table(model_data, file = out_file, sep = "\t", row.names = FALSE, quote = FALSE)
  return(stratum)
}
num_cores <- detectCores() - 1
strata_list <- c("hrt", "post", "peri", "pre")
results <- mclapply(strata_list, analyze_stratum_testosterone, mc.cores = num_cores)


# SHBG, extract from summary statistics (output name as "...tobit" but actually just linear)
shbg_path = "SHBG/"
tobit_dir  <- "CLUMP_Okt10/CLUMP_dec10/TOBIT_jan29"
# for postmenopausal
model_data <- data.frame(
  snp_id = character(), intercept = numeric(), slope = numeric(),
  se = numeric(), l95 = numeric(), u95 = numeric(),
  p_val = numeric(), stringsAsFactors = FALSE
)

gwas_file <- "/proj/sens2017538/nobackup/yaqi_d/SHBG/post_shbg.RData"
load(gwas_file) # post_shbg_result
snp_list <- read.table(paste0(tobit_dir, "/candidates_shbg_hrt.txt"), header = TRUE)
snp_list <- snp_list[,2]
for (snp in snp_list){
  extract_row <- post_shbg_result[post_shbg_result$ID == snp, ]
  new_row <- data.frame(snp_id = snp, intercept = 0, beta = extract_row$beta,
  se = extract_row$SE, l95 = extract_row$beta-1.96*extract_row$SE, u95 = extract_row$beta+1.96*extract_row$SE,
  p_val = extract_row$p.value)
  model_data <- rbind(model_data, new_row)
}
f_stat <- (model_data$beta)^2 / (model_data$se)^2
model_data <- cbind(model_data, f_stat)
write.table(model_data, file = paste0(tobit_dir, "/post_shbg_tobit.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
rm(post_shbg_result)


# for perimenopausal
model_data <- data.frame(
  snp_id = character(), intercept = numeric(), slope = numeric(),
  se = numeric(), l95 = numeric(), u95 = numeric(),
  p_val = numeric(), stringsAsFactors = FALSE
)
gwas_file <- "/proj/sens2017538/nobackup/yaqi_d/SHBG/peri_shbg.RData"
load(gwas_file) # peri_shbg_result
for (snp in snp_list){
  extract_row <- peri_shbg_result[peri_shbg_result$ID == snp, ]
  new_row <- data.frame(snp_id = snp, intercept = 0, beta = extract_row$beta,
  se = extract_row$SE, l95 = extract_row$beta-1.96*extract_row$SE, u95 = extract_row$beta+1.96*extract_row$SE,
  p_val = extract_row$p.value)
  model_data <- rbind(model_data, new_row)
}
f_stat <- (model_data$beta)^2 / (model_data$se)^2
model_data <- cbind(model_data, f_stat)
write.table(model_data, file = paste0(tobit_dir, "/peri_shbg_tobit.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
rm(peri_shbg_result)

# for premenopausal
model_data <- data.frame(
  snp_id = character(), intercept = numeric(), slope = numeric(),
  se = numeric(), l95 = numeric(), u95 = numeric(),
  p_val = numeric(), stringsAsFactors = FALSE
)
gwas_file <- "/proj/sens2017538/nobackup/yaqi_d/SHBG/pre_shbg.RData"
load(gwas_file) # pre_shbg_result
for (snp in snp_list){
  extract_row <- pre_shbg_result[pre_shbg_result$ID == snp, ]
  new_row <- data.frame(snp_id = snp, intercept = 0, beta = extract_row$beta,
  se = extract_row$SE, l95 = extract_row$beta-1.96*extract_row$SE, u95 = extract_row$beta+1.96*extract_row$SE,
  p_val = extract_row$p.value)
  model_data <- rbind(model_data, new_row)
}
f_stat <- (model_data$beta)^2 / (model_data$se)^2
model_data <- cbind(model_data, f_stat)
write.table(model_data, file = paste0(tobit_dir, "/pre_shbg_tobit.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
rm(pre_shbg_result)

# for hrt
model_data <- data.frame(
  snp_id = character(), intercept = numeric(), slope = numeric(),
  se = numeric(), l95 = numeric(), u95 = numeric(),
  p_val = numeric(), stringsAsFactors = FALSE
)
gwas_file <- "/proj/sens2017538/nobackup/yaqi_d/SHBG/hrt_shbg.RData"
load(gwas_file) # hrt_shbg_result
for (snp in snp_list){
  extract_row <- hrt_shbg_result[hrt_shbg_result$ID == snp, ]
  new_row <- data.frame(snp_id = snp, intercept = 0, beta = extract_row$beta,
  se = extract_row$SE, l95 = extract_row$beta-1.96*extract_row$SE, u95 = extract_row$beta+1.96*extract_row$SE,
  p_val = extract_row$p.value)
  model_data <- rbind(model_data, new_row)
}
f_stat <- (model_data$beta)^2 / (model_data$se)^2
model_data <- cbind(model_data, f_stat)
write.table(model_data, file = paste0(tobit_dir, "/hrt_shbg_tobit.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
rm(hrt_shbg_result)

