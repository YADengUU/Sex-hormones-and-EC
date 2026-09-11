# run locally
# use data from Ramachandran 2025 (PMID 40633141)
# the outcome data
library(data.table)
library(TwoSampleMR)
library(tidyr)
meta_dir <- "/MR/ramachandran2025"
gcst_outcome <- fread(paste0(meta_dir, "/GCST90454186.tsv.gz"))

source("helper_MR.R")
###############
# prepare exposure data from the Tobit results
results_loc <- "/Tobit_results"
tobit_loc <- paste0(results_loc, "/tobit_results")
clump_loc <- paste0(results_loc, "/clumped_snps")
info_loc <- paste0(results_loc, "/candidates_info")

# estimates of all SNP
# estradiol
post_e_tobit_all <- read.table(paste0(tobit_loc,"/post_estradiol_tobit.txt"), header=TRUE)
peri_e_tobit_all <- read.table(paste0(tobit_loc,"/peri_estradiol_tobit.txt"), header=TRUE)
pre_e_tobit_all <- read.table(paste0(tobit_loc,"/pre_estradiol_tobit.txt"), header=TRUE)
hrt_e_tobit_all <- read.table(paste0(tobit_loc,"/hrt_estradiol_tobit.txt"), header=TRUE)
# testosterone
post_testo_tobit_all <- read.table(paste0(tobit_loc,"/post_testo_tobit.txt"), header=TRUE)
peri_testo_tobit_all <- read.table(paste0(tobit_loc,"/peri_testo_tobit.txt"), header=TRUE)
pre_testo_tobit_all <- read.table(paste0(tobit_loc,"/pre_testo_tobit.txt"), header=TRUE)
hrt_testo_tobit_all <- read.table(paste0(tobit_loc,"/hrt_testo_tobit.txt"), header=TRUE)
# shbg
post_shbg_tobit_all <- read.table(paste0(tobit_loc,"/post_shbg_tobit.txt"), header=TRUE)
peri_shbg_tobit_all <- read.table(paste0(tobit_loc,"/peri_shbg_tobit.txt"), header=TRUE)
pre_shbg_tobit_all <- read.table(paste0(tobit_loc,"/pre_shbg_tobit.txt"), header=TRUE)
hrt_shbg_tobit_all <- read.table(paste0(tobit_loc,"/hrt_shbg_tobit.txt"), header=TRUE)

# clean the snp names for estradiol and testosterone
post_e_tobit_all <- format_snpids(tobit_result=post_e_tobit_all, id_column = "snp_id")
peri_e_tobit_all <- format_snpids(tobit_result=peri_e_tobit_all, id_column = "snp_id")
pre_e_tobit_all <- format_snpids(tobit_result=pre_e_tobit_all, id_column = "snp_id")
hrt_e_tobit_all <- format_snpids(tobit_result=hrt_e_tobit_all, id_column = "snp_id")

post_testo_tobit_all <- format_snpids(tobit_result=post_testo_tobit_all, id_column = "snp_id")
peri_testo_tobit_all <- format_snpids(tobit_result=peri_testo_tobit_all, id_column = "snp_id")
pre_testo_tobit_all <- format_snpids(tobit_result=pre_testo_tobit_all, id_column = "snp_id")
hrt_testo_tobit_all <- format_snpids(tobit_result=hrt_testo_tobit_all, id_column = "snp_id")

post_shbg_tobit_all <- remove_suffix_number(tobit_result=post_shbg_tobit_all, id_column = "snp_id")
peri_shbg_tobit_all <- remove_suffix_number(tobit_result=peri_shbg_tobit_all, id_column = "snp_id")
pre_shbg_tobit_all <- remove_suffix_number(tobit_result=pre_shbg_tobit_all, id_column = "snp_id")
hrt_shbg_tobit_all <- remove_suffix_number(tobit_result=hrt_shbg_tobit_all, id_column = "snp_id")

# for each hormone, each group
# estradiol
post_e_snps <- c("rs12432278", "rs118109109")
peri_e_snps <- c("rs758982947", "rs58400555", "rs75770066", "rs1647104", "rs16991615")
pre_e_snps <- c("rs11031005", "rs1799941")
hrt_e_snps <- c("rs45446698")

post_e_specific <- post_e_tobit_all[post_e_tobit_all$snp_id%in%post_e_snps,]
peri_e_specific <- peri_e_tobit_all[peri_e_tobit_all$snp_id%in%peri_e_snps,]
pre_e_specific <- pre_e_tobit_all[pre_e_tobit_all$snp_id%in%pre_e_snps,]
hrt_e_specific <- hrt_e_tobit_all[hrt_e_tobit_all$snp_id %in% hrt_e_snps, ]

# testosterone
post_testo_snps <- read.table(paste0(clump_loc,"/postmp_testo_clumped.txt"), header=TRUE)
post_testo_snps <- remove_suffix_number(post_testo_snps, "ID")
post_testo_snps <-post_testo_snps$ID
peri_testo_snps <- read.table(paste0(clump_loc,"/perimp_testo_clumped.txt"), header=TRUE)
peri_testo_snps <- remove_suffix_number(peri_testo_snps, "ID")
peri_testo_snps <-peri_testo_snps$ID
pre_testo_snps <- read.table(paste0(clump_loc,"/premp_testo_clumped.txt"), header=TRUE)
pre_testo_snps <- remove_suffix_number(pre_testo_snps, "ID")
pre_testo_snps <-pre_testo_snps$ID
hrt_testo_snps <- read.table(paste0(clump_loc,"/hrt_testo_clumped.txt"), header=TRUE)
hrt_testo_snps <- remove_suffix_number(hrt_testo_snps, "ID")
hrt_testo_snps <-hrt_testo_snps$ID

post_testo_specific <- post_testo_tobit_all[post_testo_tobit_all$snp_id%in%post_testo_snps,] # 127
peri_testo_specific <- peri_testo_tobit_all[peri_testo_tobit_all$snp_id%in%peri_testo_snps,] # 21
pre_testo_specific <- pre_testo_tobit_all[pre_testo_tobit_all$snp_id%in%pre_testo_snps,] # 30
hrt_testo_specific <- hrt_testo_tobit_all[hrt_testo_tobit_all$snp_id%in%hrt_testo_snps,] # 5

# shbg
post_shbg_snps <- read.table(paste0(clump_loc,"/postmp_shbg_clumped.txt"), header=TRUE)
post_shbg_snps <- remove_suffix_number(post_shbg_snps, "ID")
post_shbg_snps <-post_shbg_snps$ID
peri_shbg_snps <- read.table(paste0(clump_loc,"/perimp_shbg_clumped.txt"), header=TRUE)
peri_shbg_snps <- remove_suffix_number(peri_shbg_snps, "ID")
peri_shbg_snps <-peri_shbg_snps$ID
pre_shbg_snps <- read.table(paste0(clump_loc,"/premp_shbg_clumped.txt"), header=TRUE)
pre_shbg_snps <- remove_suffix_number(pre_shbg_snps, "ID")
pre_shbg_snps <-pre_shbg_snps$ID
hrt_shbg_snps <- read.table(paste0(clump_loc,"/hrt_shbg_clumped.txt"), header=TRUE)
hrt_shbg_snps <- remove_suffix_number(hrt_shbg_snps, "ID")
hrt_shbg_snps <-hrt_shbg_snps$ID

post_shbg_specific <- post_shbg_tobit_all[post_shbg_tobit_all$snp_id%in%post_shbg_snps,] # 182
peri_shbg_specific <- peri_shbg_tobit_all[peri_shbg_tobit_all$snp_id%in%peri_shbg_snps,] # 31
pre_shbg_specific <- pre_shbg_tobit_all[pre_shbg_tobit_all$snp_id%in%pre_shbg_snps,] # 33
hrt_shbg_specific <- hrt_shbg_tobit_all[hrt_shbg_tobit_all$snp_id %in% hrt_shbg_snps, ] # 3

# for mvmr, prepare for each group
# some variants are overlapping at a loci, excluded them according to "secondary clumping"
secondary_clump_loc <- paste0(results_loc, "/secondary_clump")
secondary_clump <- read.table(paste0(secondary_clump_loc, "/secondary_clump_chr1.clumps"), header=TRUE, comment.char = "")
for (i in c(2:22, "X")){
  secondary_clump <- rbind(secondary_clump, read.table(paste0(secondary_clump_loc, "/secondary_clump_chr", i,".clumps"), header=TRUE, comment.char = ""))
}# 308
secondary_clump <- remove_suffix_number(secondary_clump, "ID")
secondary_clump <- as.data.frame(secondary_clump)

# Clean secondary_clump
secondary_clump <- secondary_clump %>%
  mutate(
    ID  = as.character(ID),
    SP2 = as.character(SP2)
  )

# Expand SP2 and clean
proxy_map <- secondary_clump %>%
  select(Master_SNP = ID, SP2) %>%
  separate_rows(SP2, sep = ",") %>%
  mutate(SP2 = str_trim(gsub("\\(.*\\)", "", SP2))) 

# Remove truly empty proxies, but keep "." for self-mapping
proxy_map <- proxy_map %>%
  filter(SP2 != "" & SP2 != "NONE") 

# Add self-mapping for all lead SNPs
self_map <- secondary_clump %>%
  transmute(Master_SNP = ID, SP2 = ID)

mapping_table <- bind_rows(proxy_map, self_map)

# Remove duplicates, keeping self-mapping priority
mapping_table <- mapping_table %>%
  arrange(SP2, desc(Master_SNP == SP2)) %>%
  distinct(SP2, .keep_all = TRUE)
mapping_table<-remove_suffix_number(mapping_table,"SP2")
# Create named vector
id_map <- setNames(mapping_table$Master_SNP, mapping_table$SP2)

# postmenopausal
post_snps <- unique(c(post_e_snps, post_testo_snps, post_shbg_snps)) # 310
post_snps <- unique(id_map[post_snps]) # 296
post_e_mvmr <- post_e_tobit_all[post_e_tobit_all$snp_id%in%post_snps,] # 296
post_testo_mvmr <- post_testo_tobit_all[post_testo_tobit_all$snp_id%in%post_snps,] # 295
post_shbg_mvmr <- post_shbg_tobit_all[post_shbg_tobit_all$snp_id%in%post_snps,] # 295
# perimenopausal
peri_snps <- unique(c(peri_e_snps, peri_testo_snps, peri_shbg_snps)) # 57
peri_snps <- unique(id_map[peri_snps]) # 56
peri_e_mvmr <- peri_e_tobit_all[peri_e_tobit_all$snp_id%in%peri_snps,] # 56
peri_testo_mvmr <- peri_testo_tobit_all[peri_testo_tobit_all$snp_id%in%peri_snps,] # 56
peri_shbg_mvmr <- peri_shbg_tobit_all[peri_shbg_tobit_all$snp_id%in%peri_snps,] # 56
# premenopausal
pre_snps <- unique(c(pre_e_snps, pre_testo_snps, pre_shbg_snps)) # 63
pre_snps <- unique(id_map[pre_snps]) # 60
pre_e_mvmr <- pre_e_tobit_all[pre_e_tobit_all$snp_id%in%pre_snps,] 
pre_testo_mvmr <- pre_testo_tobit_all[pre_testo_tobit_all$snp_id%in%pre_snps,]
pre_shbg_mvmr <- pre_shbg_tobit_all[pre_shbg_tobit_all$snp_id%in%pre_snps,]

# hrt
hrt_snps <- unique(c(hrt_e_snps, hrt_testo_snps, hrt_shbg_snps)) # 8
hrt_snps <- unique(id_map[hrt_snps]) # 7
hrt_e_mvmr <- hrt_e_tobit_all[hrt_e_tobit_all$snp_id%in%hrt_snps,] 
hrt_testo_mvmr <- hrt_testo_tobit_all[hrt_testo_tobit_all$snp_id%in%hrt_snps,]
hrt_shbg_mvmr <- hrt_shbg_tobit_all[hrt_shbg_tobit_all$snp_id%in%hrt_snps,]

# merge with the SNP information
post_e_info <- read.table(paste0(info_loc, "/candidates_info_e2_postmp.txt"), header=TRUE)
peri_e_info <- read.table(paste0(info_loc, "/candidates_info_e2_perimp.txt"), header=TRUE)
pre_e_info <- read.table(paste0(info_loc, "/candidates_info_e2_premp.txt"), header=TRUE)
hrt_e_info <- read.table(paste0(info_loc, "/candidates_info_e2_hrt.txt"), header=TRUE)

post_testo_info <- read.table(paste0(info_loc, "/candidates_info_testo_postmp.txt"), header=TRUE)
peri_testo_info <- read.table(paste0(info_loc, "/candidates_info_testo_perimp.txt"), header=TRUE)
pre_testo_info <- read.table(paste0(info_loc, "/candidates_info_testo_premp.txt"), header=TRUE)
hrt_testo_info <- read.table(paste0(info_loc, "/candidates_info_testo_hrt.txt"), header=TRUE)

post_shbg_info <- read.table(paste0(info_loc, "/candidates_info_shbg_postmp.txt"), header=TRUE)
peri_shbg_info <- read.table(paste0(info_loc, "/candidates_info_shbg_perimp.txt"), header=TRUE)
pre_shbg_info <- read.table(paste0(info_loc, "/candidates_info_shbg_premp.txt"), header=TRUE)
hrt_shbg_info <- read.table(paste0(info_loc, "/candidates_info_shbg_hrt.txt"), header=TRUE)


info_colnames <- c("CHR", "POS", "snp_id", "Tested_Allele", "Other_Allele", "EAF", "N")
colnames(post_e_info) <-info_colnames
colnames(peri_e_info) <-info_colnames
colnames(pre_e_info) <-info_colnames
colnames(hrt_e_info) <-info_colnames
colnames(post_testo_info) <-info_colnames
colnames(peri_testo_info) <-info_colnames
colnames(pre_testo_info) <-info_colnames
colnames(hrt_testo_info) <-info_colnames
colnames(post_shbg_info) <-info_colnames
colnames(peri_shbg_info) <-info_colnames
colnames(pre_shbg_info) <-info_colnames
colnames(hrt_shbg_info) <-info_colnames
# tidy the entries
post_e_info <- remove_suffix_number(post_e_info, "snp_id")
peri_e_info <- remove_suffix_number(peri_e_info, "snp_id")
pre_e_info <- remove_suffix_number(pre_e_info, "snp_id")
hrt_e_info <- remove_suffix_number(hrt_e_info, "snp_id")
post_testo_info <- remove_suffix_number(post_testo_info, "snp_id")
peri_testo_info <- remove_suffix_number(peri_testo_info, "snp_id")
pre_testo_info <- remove_suffix_number(pre_testo_info, "snp_id")
hrt_testo_info <- remove_suffix_number(hrt_testo_info, "snp_id")
post_shbg_info <- remove_suffix_number(post_shbg_info, "snp_id")
peri_shbg_info <- remove_suffix_number(peri_shbg_info, "snp_id")
pre_shbg_info <- remove_suffix_number(pre_shbg_info, "snp_id")
hrt_shbg_info <- remove_suffix_number(hrt_shbg_info, "snp_id")


# for svmr
post_e_specific <- merge(post_e_specific, post_e_info, by="snp_id", all.x=TRUE)
peri_e_specific <- merge(peri_e_specific, peri_e_info, by="snp_id", all.x=TRUE)
pre_e_specific <- merge(pre_e_specific, pre_e_info, by="snp_id", all.x=TRUE)
hrt_e_specific <- merge(hrt_e_specific, hrt_e_info, by="snp_id", all.x=TRUE)

post_testo_specific <- merge(post_testo_specific, post_testo_info, by="snp_id", all.x=TRUE)
peri_testo_specific <- merge(peri_testo_specific, peri_testo_info, by="snp_id", all.x=TRUE)
pre_testo_specific <- merge(pre_testo_specific, pre_testo_info, by="snp_id", all.x=TRUE)
hrt_testo_specific <- merge(hrt_testo_specific, hrt_testo_info, by="snp_id", all.x=TRUE)

post_shbg_specific <- merge(post_shbg_specific, post_shbg_info, by="snp_id", all.x=TRUE)
peri_shbg_specific <- merge(peri_shbg_specific, peri_shbg_info, by="snp_id", all.x=TRUE)
pre_shbg_specific <- merge(pre_shbg_specific, pre_shbg_info, by="snp_id", all.x=TRUE)
hrt_shbg_specific <- merge(hrt_shbg_specific, hrt_shbg_info, by="snp_id", all.x=TRUE)

# for mvmr
post_e_mvmr <- merge(post_e_mvmr, post_e_info, by="snp_id", all.x=TRUE)
peri_e_mvmr <- merge(peri_e_mvmr, peri_e_info, by="snp_id", all.x=TRUE)
pre_e_mvmr <- merge(pre_e_mvmr, pre_e_info, by="snp_id", all.x=TRUE)
hrt_e_mvmr <- merge(hrt_e_mvmr, hrt_e_info, by="snp_id", all.x=TRUE)

post_testo_mvmr <- merge(post_testo_mvmr, post_testo_info, by="snp_id", all.x=TRUE)
peri_testo_mvmr <- merge(peri_testo_mvmr, peri_testo_info, by="snp_id", all.x=TRUE)
pre_testo_mvmr <- merge(pre_testo_mvmr, pre_testo_info, by="snp_id", all.x=TRUE)
hrt_testo_mvmr <- merge(hrt_testo_mvmr, hrt_testo_info, by="snp_id", all.x=TRUE)

post_shbg_mvmr <- merge(post_shbg_mvmr, post_shbg_info, by="snp_id", all.x=TRUE)
peri_shbg_mvmr <- merge(peri_shbg_mvmr, peri_shbg_info, by="snp_id", all.x=TRUE)
pre_shbg_mvmr <- merge(pre_shbg_mvmr, pre_shbg_info, by="snp_id", all.x=TRUE)
hrt_shbg_mvmr <- merge(hrt_shbg_mvmr, hrt_shbg_info, by="snp_id", all.x=TRUE)

# output these files to proceed to run functions from TwoSampleMR package
exposure_loc <- paste0(results_loc, "/exposure_files")

write.table(post_e_specific, file=paste0(exposure_loc, "/post_e_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_e_specific, file=paste0(exposure_loc, "/peri_e_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_e_specific, file=paste0(exposure_loc, "/pre_e_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hrt_e_specific, file=paste0(exposure_loc, "/hrt_e_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

write.table(post_testo_specific, file=paste0(exposure_loc, "/post_testo_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_testo_specific, file=paste0(exposure_loc, "/peri_testo_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_testo_specific, file=paste0(exposure_loc, "/pre_testo_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hrt_testo_specific, file=paste0(exposure_loc, "/hrt_testo_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

write.table(post_shbg_specific, file=paste0(exposure_loc, "/post_shbg_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_shbg_specific, file=paste0(exposure_loc, "/peri_shbg_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_shbg_specific, file=paste0(exposure_loc, "/pre_shbg_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hrt_shbg_specific, file=paste0(exposure_loc, "/hrt_shbg_svmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)


write.table(post_e_mvmr, file=paste0(exposure_loc, "/post_e_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_e_mvmr, file=paste0(exposure_loc, "/peri_e_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_e_mvmr, file=paste0(exposure_loc, "/pre_e_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hrt_e_mvmr, file=paste0(exposure_loc, "/hrt_e_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

write.table(post_testo_mvmr, file=paste0(exposure_loc, "/post_testo_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_testo_mvmr, file=paste0(exposure_loc, "/peri_testo_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_testo_mvmr, file=paste0(exposure_loc, "/pre_testo_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hrt_testo_mvmr, file=paste0(exposure_loc, "/hrt_testo_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

write.table(post_shbg_mvmr, file=paste0(exposure_loc, "/post_shbg_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_shbg_mvmr, file=paste0(exposure_loc, "/peri_shbg_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_shbg_mvmr, file=paste0(exposure_loc, "/pre_shbg_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(hrt_shbg_mvmr, file=paste0(exposure_loc, "/hrt_shbg_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)


# the exposure data
# estradiol
post_e_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/post_e_svmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
post_e_exp_svmr$exposure <- "estradiol"
post_e_exp_svmr$chr.exposure[post_e_exp_svmr$chr.exposure==23] <- "X"
peri_e_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/peri_e_svmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
peri_e_exp_svmr$exposure <- "estradiol"
peri_e_exp_svmr$chr.exposure[peri_e_exp_svmr$chr.exposure==23] <- "X"
pre_e_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_e_svmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
pre_e_exp_svmr$exposure <- "estradiol"
pre_e_exp_svmr$chr.exposure[pre_e_exp_svmr$chr.exposure==23] <- "X"
hrt_e_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/hrt_e_svmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
hrt_e_exp_svmr$exposure <- "estradiol"
hrt_e_exp_svmr$chr.exposure[hrt_e_exp_svmr$chr.exposure==23] <- "X"
# testosterone
post_testo_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/post_testo_svmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
post_testo_exp_svmr$exposure <- "testosterone"
post_testo_exp_svmr$chr.exposure[post_testo_exp_svmr$chr.exposure==23] <- "X"
peri_testo_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/peri_testo_svmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
peri_testo_exp_svmr$exposure <- "testosterone"
peri_testo_exp_svmr$chr.exposure[peri_testo_exp_svmr$chr.exposure==23] <- "X"
pre_testo_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_testo_svmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
pre_testo_exp_svmr$exposure <- "testosterone"
pre_testo_exp_svmr$chr.exposure[pre_testo_exp_svmr$chr.exposure==23] <- "X"
hrt_testo_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/hrt_testo_svmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
hrt_testo_exp_svmr$exposure <- "testosterone"
hrt_testo_exp_svmr$chr.exposure[hrt_testo_exp_svmr$chr.exposure==23] <- "X"
# shbg
post_shbg_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/post_shbg_svmr.txt"),
                                          sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                          effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                          eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                          samplesize_col = "N")
post_shbg_exp_svmr$exposure <- "shbg"
post_shbg_exp_svmr$chr.exposure[post_shbg_exp_svmr$chr.exposure==23] <- "X"
peri_shbg_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/peri_shbg_svmr.txt"),
                                          sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                          effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                          eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                          samplesize_col = "N")
peri_shbg_exp_svmr$exposure <- "shbg"
peri_shbg_exp_svmr$chr.exposure[peri_shbg_exp_svmr$chr.exposure==23] <- "X"
pre_shbg_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_shbg_svmr.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
pre_shbg_exp_svmr$exposure <- "shbg"
pre_shbg_exp_svmr$chr.exposure[pre_shbg_exp_svmr$chr.exposure==23] <- "X"
hrt_shbg_exp_svmr <- read_exposure_data(filename=paste0(exposure_loc, "/hrt_shbg_svmr.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
hrt_shbg_exp_svmr$exposure <- "shbg"
hrt_shbg_exp_svmr$chr.exposure[hrt_shbg_exp_svmr$chr.exposure==23] <- "X"


# quickly check f_stat
length(which(!post_e_specific$f_stat>10)) # 0
length(which(!peri_e_specific$f_stat>10)) # 0
length(which(!pre_e_specific$f_stat>10)) # 0
length(which(!hrt_e_specific$f_stat>10)) # 0
length(which(!post_testo_specific$f_stat>10)) # 0
length(which(!peri_testo_specific$f_stat>10)) # 0
length(which(!pre_testo_specific$f_stat>10)) # 0
length(which(!hrt_testo_specific$f_stat>10)) # 0
length(which(!post_shbg_specific$f_stat>10)) # 0
length(which(!peri_shbg_specific$f_stat>10)) # 0
length(which(!pre_shbg_specific$f_stat>10)) # 0
length(which(!hrt_shbg_specific$f_stat>10)) # 0

#######
# Steiger filtering
# Add the ncase and ncontrol to gcst_outcome
gcst_outcome$ncase <- 17278 
gcst_outcome$ncontrol <- 289180

# liftover is not needed, Ramachandran et al. 2025 used GRCh37, but it is still run here
post_e_svmr_coords <- perform_liftover(post_e_exp_svmr)
peri_e_svmr_coords <- perform_liftover(peri_e_exp_svmr)
pre_e_svmr_coords <- perform_liftover(pre_e_exp_svmr)
hrt_e_svmr_coords <- perform_liftover(hrt_e_exp_svmr)

post_testo_svmr_coords <- perform_liftover(post_testo_exp_svmr)
peri_testo_svmr_coords <- perform_liftover(peri_testo_exp_svmr)
pre_testo_svmr_coords <- perform_liftover(pre_testo_exp_svmr)
hrt_testo_svmr_coords <- perform_liftover(hrt_testo_exp_svmr)

post_shbg_svmr_coords <- perform_liftover(post_shbg_exp_svmr)
peri_shbg_svmr_coords <- perform_liftover(peri_shbg_exp_svmr)
pre_shbg_svmr_coords <- perform_liftover(pre_shbg_exp_svmr)
hrt_shbg_svmr_coords <- perform_liftover(hrt_shbg_exp_svmr)

outcome_loc <- paste0(results_loc, "/outcome_files")

# make the outcome files
make_outcome_files <- function(exposure_data, outcome_full, coords_df, out_chr, out_pos, out_ea, out_oa, stratum, exposure_name,mr_type){
  
  outcome_extracted <- match_rsid_outcome(exp_df=exposure_data, coords_df=coords_df, outcome_df=outcome_full, chr_col=out_chr, pos_col=out_pos, ea_col=out_ea, oa_col=out_oa)
  outcome_filename <- paste0(outcome_loc, "/", stratum, "_", exposure_name, "_", mr_type, "_EC.txt")
  write.table(outcome_extracted$outcome_extracted, file=outcome_filename, sep="\t", col.names = TRUE, row.names = FALSE, quote = FALSE)
  return(list(snps_present=outcome_extracted$snps_present, snps_missing=outcome_extracted$snps_missing))
}

post_e_match <- make_outcome_files(exposure_data=post_e_exp_svmr, outcome_full=gcst_outcome, coords_df=post_e_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="post",exposure_name = "e", mr_type="svmr")
peri_e_match <- make_outcome_files(exposure_data=peri_e_exp_svmr, outcome_full=gcst_outcome, coords_df=peri_e_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "e", mr_type="svmr")
pre_e_match <- make_outcome_files(exposure_data=pre_e_exp_svmr, outcome_full=gcst_outcome, coords_df=pre_e_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "e", mr_type="svmr")
hrt_e_match <- make_outcome_files(exposure_data=hrt_e_exp_svmr, outcome_full=gcst_outcome, coords_df=hrt_e_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="hrt",exposure_name = "e", mr_type="svmr")

post_testo_match <- make_outcome_files(exposure_data=post_testo_exp_svmr, outcome_full=gcst_outcome, coords_df=post_testo_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="post",exposure_name = "testo", mr_type="svmr")
peri_testo_match <- make_outcome_files(exposure_data=peri_testo_exp_svmr, outcome_full=gcst_outcome, coords_df=peri_testo_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "testo", mr_type="svmr")
pre_testo_match <- make_outcome_files(exposure_data=pre_testo_exp_svmr, outcome_full=gcst_outcome, coords_df=pre_testo_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "testo", mr_type="svmr")
hrt_testo_match <- make_outcome_files(exposure_data=hrt_testo_exp_svmr, outcome_full=gcst_outcome, coords_df=hrt_testo_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="hrt",exposure_name = "testo", mr_type="svmr")

post_shbg_match <- make_outcome_files(exposure_data=post_shbg_exp_svmr, outcome_full=gcst_outcome, coords_df=post_shbg_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="post",exposure_name = "shbg", mr_type="svmr")
peri_shbg_match <- make_outcome_files(exposure_data=peri_shbg_exp_svmr, outcome_full=gcst_outcome, coords_df=peri_shbg_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "shbg", mr_type="svmr")
pre_shbg_match <- make_outcome_files(exposure_data=pre_shbg_exp_svmr, outcome_full=gcst_outcome, coords_df=pre_shbg_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "shbg", mr_type="svmr")
hrt_shbg_match <- make_outcome_files(exposure_data=hrt_shbg_exp_svmr, outcome_full=gcst_outcome, coords_df=hrt_shbg_svmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="hrt",exposure_name = "shbg", mr_type="svmr")

# harmonize
post_e_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/post_e_svmr_EC.txt"), sep="\t",
                                     snp_col = "SNP", beta_col = "beta",
                                     se_col= "standard_error",
                                     effect_allele_col = "EA", other_allele_col = "OA",
                                     pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                     chr_col = "chromosome", pos_col = "base_pair_location",
                                     eaf_col = "effect_allele_frequency")
post_e_out_svmr$outcome <- "EC"
peri_e_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/peri_e_svmr_EC.txt"), sep="\t",
                                     snp_col = "SNP", beta_col = "beta",
                                     se_col= "standard_error",
                                     effect_allele_col = "EA", other_allele_col = "OA",
                                     pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                     chr_col = "chromosome", pos_col = "base_pair_location",
                                     eaf_col = "effect_allele_frequency")
peri_e_out_svmr$outcome <- "EC"
pre_e_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/pre_e_svmr_EC.txt"), sep="\t",
                                     snp_col = "SNP", beta_col = "beta",
                                     se_col= "standard_error",
                                     effect_allele_col = "EA", other_allele_col = "OA",
                                     pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                     chr_col = "chromosome", pos_col = "base_pair_location",
                                     eaf_col = "effect_allele_frequency")
pre_e_out_svmr$outcome <- "EC"
hrt_e_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/hrt_e_svmr_EC.txt"), sep="\t",
                                    snp_col = "SNP", beta_col = "beta",
                                    se_col= "standard_error",
                                    effect_allele_col = "EA", other_allele_col = "OA",
                                    pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                    chr_col = "chromosome", pos_col = "base_pair_location",
                                    eaf_col = "effect_allele_frequency")
hrt_e_out_svmr$outcome <- "EC"

post_testo_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/post_testo_svmr_EC.txt"), sep="\t",
                                     snp_col = "SNP", beta_col = "beta",
                                     se_col= "standard_error",
                                     effect_allele_col = "EA", other_allele_col = "OA",
                                     pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                     chr_col = "chromosome", pos_col = "base_pair_location",
                                     eaf_col = "effect_allele_frequency")
post_testo_out_svmr$outcome <- "EC"
peri_testo_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/peri_testo_svmr_EC.txt"), sep="\t",
                                     snp_col = "SNP", beta_col = "beta",
                                     se_col= "standard_error",
                                     effect_allele_col = "EA", other_allele_col = "OA",
                                     pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                     chr_col = "chromosome", pos_col = "base_pair_location",
                                     eaf_col = "effect_allele_frequency")
peri_testo_out_svmr$outcome <- "EC"
pre_testo_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/pre_testo_svmr_EC.txt"), sep="\t",
                                    snp_col = "SNP", beta_col = "beta",
                                    se_col= "standard_error",
                                    effect_allele_col = "EA", other_allele_col = "OA",
                                    pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                    chr_col = "chromosome", pos_col = "base_pair_location",
                                    eaf_col = "effect_allele_frequency")
pre_testo_out_svmr$outcome <- "EC"
hrt_testo_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/hrt_testo_svmr_EC.txt"), sep="\t",
                                    snp_col = "SNP", beta_col = "beta",
                                    se_col= "standard_error",
                                    effect_allele_col = "EA", other_allele_col = "OA",
                                    pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                    chr_col = "chromosome", pos_col = "base_pair_location",
                                    eaf_col = "effect_allele_frequency")
hrt_testo_out_svmr$outcome <- "EC"

post_shbg_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/post_shbg_svmr_EC.txt"), sep="\t",
                                         snp_col = "SNP", beta_col = "beta",
                                         se_col= "standard_error",
                                         effect_allele_col = "EA", other_allele_col = "OA",
                                         pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                         chr_col = "chromosome", pos_col = "base_pair_location",
                                         eaf_col = "effect_allele_frequency")
post_shbg_out_svmr$outcome <- "EC"
peri_shbg_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/peri_shbg_svmr_EC.txt"), sep="\t",
                                         snp_col = "SNP", beta_col = "beta",
                                         se_col= "standard_error",
                                         effect_allele_col = "EA", other_allele_col = "OA",
                                         pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                         chr_col = "chromosome", pos_col = "base_pair_location",
                                         eaf_col = "effect_allele_frequency")
peri_shbg_out_svmr$outcome <- "EC"
pre_shbg_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/pre_shbg_svmr_EC.txt"), sep="\t",
                                        snp_col = "SNP", beta_col = "beta",
                                        se_col= "standard_error",
                                        effect_allele_col = "EA", other_allele_col = "OA",
                                        pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                        chr_col = "chromosome", pos_col = "base_pair_location",
                                        eaf_col = "effect_allele_frequency")
pre_shbg_out_svmr$outcome <- "EC"
hrt_shbg_out_svmr <- read_outcome_data(filename = paste0(outcome_loc, "/hrt_shbg_svmr_EC.txt"), sep="\t",
                                        snp_col = "SNP", beta_col = "beta",
                                        se_col= "standard_error",
                                        effect_allele_col = "EA", other_allele_col = "OA",
                                        pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                        chr_col = "chromosome", pos_col = "base_pair_location",
                                        eaf_col = "effect_allele_frequency")
hrt_shbg_out_svmr$outcome <- "EC"

post_e_harmo <- steiger_filtering(harmonise_data(post_e_exp_svmr, post_e_out_svmr, action = 1))
# length(which(!post_e_harmo$steiger_dir)) 0
peri_e_harmo <- steiger_filtering(harmonise_data(peri_e_exp_svmr, peri_e_out_svmr, action = 1))
# length(which(!peri_e_harmo$steiger_dir)) 0
pre_e_harmo <- steiger_filtering(harmonise_data(pre_e_exp_svmr, pre_e_out_svmr, action = 1))
# length(which(!pre_e_harmo$steiger_dir))
hrt_e_harmo <- steiger_filtering(harmonise_data(hrt_e_exp_svmr, hrt_e_out_svmr, action = 1))
# length(which(!hrt_e_harmo$steiger_dir)) 0
post_testo_harmo <- steiger_filtering(harmonise_data(post_testo_exp_svmr, post_testo_out_svmr, action = 1))
# length(which(!post_testo_harmo$steiger_dir)) 0
peri_testo_harmo <- steiger_filtering(harmonise_data(peri_testo_exp_svmr, peri_testo_out_svmr, action = 1))
# length(which(!peri_testo_harmo$steiger_dir)) 0
pre_testo_harmo <- steiger_filtering(harmonise_data(pre_testo_exp_svmr, pre_testo_out_svmr, action = 1))
# length(which(!pre_testo_harmo$steiger_dir)) 0
hrt_testo_harmo <- steiger_filtering(harmonise_data(hrt_testo_exp_svmr, hrt_testo_out_svmr, action = 1))
# length(which(!hrt_testo_harmo$steiger_dir))  0
post_shbg_harmo <- steiger_filtering(harmonise_data(post_shbg_exp_svmr, post_shbg_out_svmr, action = 1))
# length(which(!post_shbg_harmo$steiger_dir)) 0
peri_shbg_harmo <- steiger_filtering(harmonise_data(peri_shbg_exp_svmr, peri_shbg_out_svmr, action = 1))
# length(which(!peri_shbg_harmo$steiger_dir)) 0
pre_shbg_harmo <- steiger_filtering(harmonise_data(pre_shbg_exp_svmr, pre_shbg_out_svmr, action = 1))
# length(which(!pre_shbg_harmo$steiger_dir)) 0
hrt_shbg_harmo <- steiger_filtering(harmonise_data(hrt_shbg_exp_svmr, hrt_shbg_out_svmr, action = 1))
# length(which(!hrt_shbg_harmo$steiger_dir)) 

# all pasted Steiger filter

############################
# for SVMR: check for heterogeneity
post_e_het_test <- mr_heterogeneity(post_e_harmo)
peri_e_het_test <- mr_heterogeneity(peri_e_harmo)
pre_e_het_test <- mr_heterogeneity(pre_e_harmo)
hrt_e_het_test <- mr_heterogeneity(hrt_e_harmo) # we only had one IV here

post_testo_het_test <- mr_heterogeneity(post_testo_harmo)
peri_testo_het_test <- mr_heterogeneity(peri_testo_harmo)
pre_testo_het_test <- mr_heterogeneity(pre_testo_harmo)
hrt_testo_het_test <- mr_heterogeneity(hrt_testo_harmo)

post_shbg_het_test <- mr_heterogeneity(post_shbg_harmo)
peri_shbg_het_test <- mr_heterogeneity(peri_shbg_harmo)
pre_shbg_het_test <- mr_heterogeneity(pre_shbg_harmo)
hrt_shbg_het_test <- mr_heterogeneity(hrt_shbg_harmo)

post_e_het_test$Q_pval<0.05 # FALSE
peri_e_het_test$Q_pval<0.05 # FALSE (MR Egger) FALSE (IVW)
pre_e_het_test$Q_pval<0.05 # TRUE (IVW)

post_testo_het_test$Q_pval<0.05 # TRUE TRUE
peri_testo_het_test$Q_pval<0.05 # TRUE TRUE
pre_testo_het_test$Q_pval<0.05 # TRUE TRUE
hrt_testo_het_test$Q_pval<0.05 # FALSE FALSE

post_shbg_het_test$Q_pval<0.05 # TRUE TRUE
peri_shbg_het_test$Q_pval<0.05 # TRUE TRUE
pre_shbg_het_test$Q_pval<0.05 # TRUE TRUE
hrt_shbg_het_test$Q_pval<0.05 # TRUE TRUE

# pleiotrpy tests to get the Egger intercepts
post_e_pleio <- mr_pleiotropy_test(post_e_harmo) # NA
peri_e_pleio <- mr_pleiotropy_test(peri_e_harmo)
pre_e_pleio <- mr_pleiotropy_test(pre_e_harmo)# NA

post_testo_pleio <- mr_pleiotropy_test(post_testo_harmo) # -0.007363857 0.003939026 0.06397592
peri_testo_pleio <- mr_pleiotropy_test(peri_testo_harmo) # 0.003446123 0.0116946 0.7716126
pre_testo_pleio <- mr_pleiotropy_test(pre_testo_harmo) # -0.01100527 0.01008071 0.2846044
hrt_testo_pleio <- mr_pleiotropy_test(hrt_testo_harmo) # -0.02220743 0.03185887 0.5359278

post_shbg_pleio <- mr_pleiotropy_test(post_shbg_harmo) # 0.001114082 0.00305757 0.7160411
peri_shbg_pleio <- mr_pleiotropy_test(peri_shbg_harmo) # 0.005931997 0.008609518 0.4977128
pre_shbg_pleio <- mr_pleiotropy_test(pre_shbg_harmo) # -0.00105035 0.009111282 0.9089912
hrt_shbg_pleio <- mr_pleiotropy_test(hrt_shbg_harmo) # -0.1071067 0.09380605 0.4579163

# the default MR methods
post_e_svmr_res <- mr(post_e_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
peri_e_svmr_res <- mr(peri_e_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
pre_e_svmr_res <- mr(pre_e_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median")) # IVW
hrt_e_svmr_res <- mr(hrt_e_harmo, method_list = c("mr_wald_ratio"))

# not enough IVs to run mr_presso
pre_e_svmr_loo <- mr_leaveoneout(pre_e_harmo)

post_testo_svmr_res <- mr(post_testo_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
peri_testo_svmr_res <- mr(peri_testo_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
pre_testo_svmr_res <- mr(pre_testo_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
hrt_testo_svmr_res <- mr(hrt_testo_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))

# except hrt, we run mr_presso
post_testo_svmr_presso <- run_mr_presso(post_testo_harmo)
peri_testo_svmr_presso <- run_mr_presso(peri_testo_harmo)
pre_testo_svmr_presso <- run_mr_presso(pre_testo_harmo)
hrt_testo_svmr_loo <- mr_leaveoneout(hrt_testo_harmo)

post_shbg_svmr_res <- mr(post_shbg_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
peri_shbg_svmr_res <- mr(peri_shbg_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
pre_shbg_svmr_res <- mr(pre_shbg_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
hrt_shbg_svmr_res <- mr(hrt_shbg_harmo, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))

post_shbg_svmr_presso <- run_mr_presso(post_shbg_harmo)
peri_shbg_svmr_presso <- run_mr_presso(peri_shbg_harmo)
pre_shbg_svmr_presso <- run_mr_presso(pre_shbg_harmo)
# hrt_shbg_svmr_presso <- run_mr_presso(hrt_shbg_harmo) # not enough IV
hrt_shbg_svmr_loo <- mr_leaveoneout(hrt_shbg_harmo)

#########
# MVMR
post_e_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/post_e_mvmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N") #292
post_e_exp_mvmr$exposure <- "estradiol"
peri_e_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/peri_e_mvmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N") #56
peri_e_exp_mvmr$exposure <- "estradiol"
pre_e_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_e_mvmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
pre_e_exp_mvmr$exposure <- "estradiol"
hrt_e_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/hrt_e_mvmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
hrt_e_exp_mvmr$exposure <- "estradiol"

post_testo_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/post_testo_mvmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
post_testo_exp_mvmr$exposure <- "testosterone"
peri_testo_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/peri_testo_mvmr.txt"),
                                      sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                      effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                      eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                      samplesize_col = "N")
peri_testo_exp_mvmr$exposure <- "testosterone"
pre_testo_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_testo_mvmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
pre_testo_exp_mvmr$exposure <- "testosterone"
hrt_testo_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/hrt_testo_mvmr.txt"),
                                     sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                     effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                     eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                     samplesize_col = "N")
hrt_testo_exp_mvmr$exposure <- "testosterone"

post_shbg_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/post_shbg_mvmr.txt"),
                                          sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                          effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                          eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                          samplesize_col = "N")
post_shbg_exp_mvmr$exposure <- "SHBG"
peri_shbg_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/peri_shbg_mvmr.txt"),
                                          sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                          effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                          eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                          samplesize_col = "N")
peri_shbg_exp_mvmr$exposure <- "SHBG"
pre_shbg_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_shbg_mvmr.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
pre_shbg_exp_mvmr$exposure <- "SHBG"
hrt_shbg_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/hrt_shbg_mvmr.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
hrt_shbg_exp_mvmr$exposure <- "SHBG"

# before mvmr, check instrumentj correlation
library(weights)
calc_weighted_corr <- function(hormone1_exp, hormone2_exp){
  # Merge exposure datasets for two hormones
  merged <- merge(hormone1_exp, hormone2_exp, by="SNP")
  # Calculate correlation weighted by the precision (1/se^2) of the exposure
  balanced_weight <- 1 / (merged$se.exposure.x^2 + merged$se.exposure.y^2)
  
  w_cor <- wtd.cor(merged$beta.exposure.x, 
                   merged$beta.exposure.y, 
                   weight = balanced_weight)
  return(w_cor)
}
post_e_testo <- calc_weighted_corr(post_e_exp_mvmr, post_testo_exp_mvmr)
post_e_testo[,"p.value"]<0.05 # TRUE
post_e_testo[, "correlation"] #  0.3202768
post_e_shbg <- calc_weighted_corr(post_e_exp_mvmr, post_shbg_exp_mvmr)
post_e_shbg[,"p.value"]<0.05 # FALSE
post_testo_shbg <- calc_weighted_corr(post_testo_exp_mvmr, post_shbg_exp_mvmr)
post_testo_shbg[,"p.value"]<0.05 # FALSE
peri_e_testo <- calc_weighted_corr(peri_e_exp_mvmr, peri_testo_exp_mvmr)
peri_e_testo[,"p.value"]<0.05 # FALSE
peri_e_shbg <- calc_weighted_corr(peri_e_exp_mvmr, peri_shbg_exp_mvmr)
peri_e_shbg[,"p.value"]<0.05 # TRUE
peri_e_shbg[, "correlation"] # 0.5228281
peri_testo_shbg <- calc_weighted_corr(peri_testo_exp_mvmr, peri_shbg_exp_mvmr)
peri_testo_shbg[,"p.value"]<0.05 # FALSE
pre_e_testo <- calc_weighted_corr(pre_e_exp_mvmr, pre_testo_exp_mvmr)
pre_e_testo[,"p.value"]<0.05 # TRUE
pre_e_testo[, "correlation"] #0.32778
pre_e_shbg <- calc_weighted_corr(pre_e_exp_mvmr, pre_shbg_exp_mvmr)
pre_e_shbg[,"p.value"]<0.05 # TRUE
pre_e_shbg[, "correlation"] # 0.7718625
pre_testo_shbg <- calc_weighted_corr(pre_testo_exp_mvmr, pre_shbg_exp_mvmr)
pre_testo_shbg[,"p.value"]<0.05 # FALSE
hrt_e_testo <- calc_weighted_corr(hrt_e_exp_mvmr, hrt_testo_exp_mvmr)
hrt_e_testo[,"p.value"]<0.05 #  FALSE
hrt_e_shbg <- calc_weighted_corr(hrt_e_exp_mvmr, hrt_shbg_exp_mvmr)
hrt_e_shbg[,"p.value"]<0.05 # FALSE
hrt_testo_shbg <- calc_weighted_corr(hrt_testo_exp_mvmr, hrt_shbg_exp_mvmr)
hrt_testo_shbg[,"p.value"]<0.05 # FALSE

# make outcome files
post_testo_exp_mvmr$chr.exposure[post_testo_exp_mvmr$chr.exposure==23] <- "X"
post_mvmr_coords <- perform_liftover(post_testo_exp_mvmr)
peri_testo_exp_mvmr$chr.exposure[peri_testo_exp_mvmr$chr.exposure==23] <- "X"
peri_mvmr_coords <- perform_liftover(peri_testo_exp_mvmr)
pre_testo_exp_mvmr$chr.exposure[pre_testo_exp_mvmr$chr.exposure==23] <- "X"
pre_mvmr_coords <- perform_liftover(pre_testo_exp_mvmr)
hrt_testo_exp_mvmr$chr.exposure[hrt_testo_exp_mvmr$chr.exposure==23] <- "X"
hrt_mvmr_coords <- perform_liftover(hrt_testo_exp_mvmr)

post_mvmr_match <- make_outcome_files(exposure_data=post_testo_exp_mvmr, outcome_full=gcst_outcome, coords_df=post_mvmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="post",exposure_name = "multi", mr_type="mvmr")
peri_mvmr_match <- make_outcome_files(exposure_data=peri_testo_exp_mvmr, outcome_full=gcst_outcome, coords_df=peri_mvmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "multi", mr_type="mvmr")
pre_mvmr_match <- make_outcome_files(exposure_data=pre_testo_exp_mvmr, outcome_full=gcst_outcome, coords_df=pre_mvmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "multi", mr_type="mvmr")
hrt_mvmr_match <- make_outcome_files(exposure_data=hrt_testo_exp_mvmr, outcome_full=gcst_outcome, coords_df=hrt_mvmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="hrt",exposure_name = "multi", mr_type="mvmr")

# read outcome data
post_out_mvmr <- read_outcome_data(filename = paste0(outcome_loc, "/post_multi_mvmr_EC.txt"), sep="\t",
                                     snp_col = "SNP", beta_col = "beta",
                                     se_col= "standard_error",
                                     effect_allele_col = "EA", other_allele_col = "OA",
                                     pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                     chr_col = "chromosome", pos_col = "base_pair_location",
                                     eaf_col = "effect_allele_frequency")
post_out_mvmr$outcome <- "EC"
peri_out_mvmr <- read_outcome_data(filename = paste0(outcome_loc, "/peri_multi_mvmr_EC.txt"), sep="\t",
                                   snp_col = "SNP", beta_col = "beta",
                                   se_col= "standard_error",
                                   effect_allele_col = "EA", other_allele_col = "OA",
                                   pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                   chr_col = "chromosome", pos_col = "base_pair_location",
                                   eaf_col = "effect_allele_frequency")
peri_out_mvmr$outcome <- "EC"
pre_out_mvmr <- read_outcome_data(filename = paste0(outcome_loc, "/pre_multi_mvmr_EC.txt"), sep="\t",
                                   snp_col = "SNP", beta_col = "beta",
                                   se_col= "standard_error",
                                   effect_allele_col = "EA", other_allele_col = "OA",
                                   pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                   chr_col = "chromosome", pos_col = "base_pair_location",
                                   eaf_col = "effect_allele_frequency")
pre_out_mvmr$outcome <- "EC"
hrt_out_mvmr <- read_outcome_data(filename = paste0(outcome_loc, "/hrt_multi_mvmr_EC.txt"), sep="\t",
                                  snp_col = "SNP", beta_col = "beta",
                                  se_col= "standard_error",
                                  effect_allele_col = "EA", other_allele_col = "OA",
                                  pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                  chr_col = "chromosome", pos_col = "base_pair_location",
                                  eaf_col = "effect_allele_frequency")
hrt_out_mvmr$outcome <- "EC"

# merge mvmr data
colnames(post_e_exp_mvmr)[-1] <- paste0(colnames(post_e_exp_mvmr)[-1], "_e")
colnames(post_testo_exp_mvmr)[-1] <- paste0(colnames(post_testo_exp_mvmr)[-1], "_testo")
colnames(post_shbg_exp_mvmr)[-1] <- paste0(colnames(post_shbg_exp_mvmr)[-1], "_shbg")
colnames(peri_e_exp_mvmr)[-1] <- paste0(colnames(peri_e_exp_mvmr)[-1], "_e")
colnames(peri_testo_exp_mvmr)[-1] <- paste0(colnames(peri_testo_exp_mvmr)[-1], "_testo")
colnames(peri_shbg_exp_mvmr)[-1] <- paste0(colnames(peri_shbg_exp_mvmr)[-1], "_shbg")
colnames(pre_e_exp_mvmr)[-1] <- paste0(colnames(pre_e_exp_mvmr)[-1], "_e")
colnames(pre_testo_exp_mvmr)[-1] <- paste0(colnames(pre_testo_exp_mvmr)[-1], "_testo")
colnames(pre_shbg_exp_mvmr)[-1] <- paste0(colnames(pre_shbg_exp_mvmr)[-1], "_shbg")
colnames(hrt_e_exp_mvmr)[-1] <- paste0(colnames(hrt_e_exp_mvmr)[-1], "_e")
colnames(hrt_testo_exp_mvmr)[-1] <- paste0(colnames(hrt_testo_exp_mvmr)[-1], "_testo")
colnames(hrt_shbg_exp_mvmr)[-1] <- paste0(colnames(hrt_shbg_exp_mvmr)[-1], "_shbg")

library(dplyr)
post_exp_mvmr <- post_e_exp_mvmr %>%
  inner_join(post_testo_exp_mvmr, by = "SNP") %>%
  inner_join(post_shbg_exp_mvmr, by = "SNP")
post_mvmr_data <- post_exp_mvmr %>%
  inner_join(post_out_mvmr, by = "SNP")
peri_exp_mvmr <- peri_e_exp_mvmr %>%
  inner_join(peri_testo_exp_mvmr, by = "SNP") %>%
  inner_join(peri_shbg_exp_mvmr, by = "SNP")
peri_mvmr_data <- peri_exp_mvmr %>%
  inner_join(peri_out_mvmr, by = "SNP")
pre_exp_mvmr <- pre_e_exp_mvmr %>%
  inner_join(pre_testo_exp_mvmr, by = "SNP") %>%
  inner_join(pre_shbg_exp_mvmr, by = "SNP")
pre_mvmr_data <- pre_exp_mvmr %>%
  inner_join(pre_out_mvmr, by = "SNP")
hrt_exp_mvmr <- hrt_e_exp_mvmr %>%
  inner_join(hrt_testo_exp_mvmr, by = "SNP") %>%
  inner_join(hrt_shbg_exp_mvmr, by = "SNP")
hrt_mvmr_data <- hrt_exp_mvmr %>%
  inner_join(hrt_out_mvmr, by = "SNP")

library(MVMR)
build_mvmr_data <- function(merged_mvmr_data){
  BXgs_matrix <- as.matrix(merged_mvmr_data[, c("beta.exposure_e", 
                                          "beta.exposure_testo", 
                                          "beta.exposure_shbg")])
  
  # Define the Standard Error matrix
  seBXgs_matrix <- as.matrix(merged_mvmr_data[, c("se.exposure_e", 
                                            "se.exposure_testo", 
                                            "se.exposure_shbg")])
  mvmr_ready <- format_mvmr(
    BXGs = BXgs_matrix,
    BYG = merged_mvmr_data$beta.outcome,
    seBXGs = seBXgs_matrix,
    seBYG = merged_mvmr_data$se.outcome,
    RSID = merged_mvmr_data$SNP
  )
  return(mvmr_ready)
}

post_mvmr_prepared <- build_mvmr_data(post_mvmr_data)
peri_mvmr_prepared <- build_mvmr_data(peri_mvmr_data)
pre_mvmr_prepared <- build_mvmr_data(pre_mvmr_data)
hrt_mvmr_prepared <- build_mvmr_data(hrt_mvmr_data)

# test for weak IVs
# the phenotypic correlation matrix (calculated with consideration of censoring by lvm)
rho_post <- matrix(c(
  1, 0.17565, 0.03904,
  0.17565, 1, -0.01385,
  0.03904, -0.01385, 1
), nrow = 3, ncol = 3)
rho_peri <- matrix(c(
  1, 0.21041, 0.25806,
  0.21041, 1, -0.04108,
  0.25806, -0.04108, 1
), nrow = 3, ncol = 3)
rho_pre <- matrix(c(
  1, 0.23525, 0.19373,
  0.23525, 1, -0.07444,
  0.19373, -0.07444, 1
), nrow = 3, ncol = 3)
rho_hrt <- matrix(c(
  1, 0.10159, 0.45593,
  0.10159, 1, -0.02355,
  0.45593, -0.02355, 1
), nrow = 3, ncol = 3)

post_Xcovmat <- phenocov_mvmr(rho_post, post_mvmr_prepared[,7:9])
peri_Xcovmat <- phenocov_mvmr(rho_peri, peri_mvmr_prepared[,7:9])
pre_Xcovmat <- phenocov_mvmr(rho_pre, pre_mvmr_prepared[,7:9])
hrt_Xcovmat <- phenocov_mvmr(rho_hrt, hrt_mvmr_prepared[,7:9])


post_sres <- strength_mvmr(post_mvmr_prepared, gencov = post_Xcovmat)
post_pleio_mvmr <- pleiotropy_mvmr(post_mvmr_prepared, gencov = post_Xcovmat)
peri_sres <- strength_mvmr(peri_mvmr_prepared, gencov = peri_Xcovmat)
peri_pleio_mvmr <- pleiotropy_mvmr(peri_mvmr_prepared, gencov = peri_Xcovmat)
pre_sres <- strength_mvmr(pre_mvmr_prepared, gencov = pre_Xcovmat)
pre_pleio_mvmr <- pleiotropy_mvmr(pre_mvmr_prepared, gencov = pre_Xcovmat)
hrt_sres <- strength_mvmr(hrt_mvmr_prepared, gencov = hrt_Xcovmat)
hrt_pleio_mvmr <- pleiotropy_mvmr(hrt_mvmr_prepared, gencov = hrt_Xcovmat)

# run testosterone and SHBG for post- and peri-menopausal
# run all three for HRT

# subset the information for post- and peri-menopausal
post_snps_final <- unique(c(post_testo_snps, post_shbg_snps)) # 308
post_snps_final <- unique(id_map[post_snps_final]) # 294
post_testo_mvmr_final <- post_testo_tobit_all[post_testo_tobit_all$snp_id%in%post_snps_final,]
post_shbg_mvmr_final <- post_shbg_tobit_all[post_shbg_tobit_all$snp_id%in%post_snps_final,]

peri_snps_final <- unique(c(peri_testo_snps, peri_shbg_snps)) # 52
peri_snps_final <- unique(id_map[peri_snps_final]) # 51
peri_testo_mvmr_final <- peri_testo_tobit_all[peri_testo_tobit_all$snp_id%in%peri_snps_final,]
peri_shbg_mvmr_final <- peri_shbg_tobit_all[peri_shbg_tobit_all$snp_id%in%peri_snps_final,]

post_testo_mvmr_final <- merge(post_testo_mvmr_final, post_testo_info, by="snp_id", all.x=TRUE)
peri_testo_mvmr_final <- merge(peri_testo_mvmr_final, peri_testo_info, by="snp_id", all.x=TRUE)

post_shbg_mvmr_final <- merge(post_shbg_mvmr_final, post_shbg_info, by="snp_id", all.x=TRUE)
peri_shbg_mvmr_final <- merge(peri_shbg_mvmr_final, peri_shbg_info, by="snp_id", all.x=TRUE)

write.table(post_testo_mvmr_final, file=paste0(exposure_loc, "/post_testo_mvmr_final.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_testo_mvmr_final, file=paste0(exposure_loc, "/peri_testo_mvmr_final.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(post_shbg_mvmr_final, file=paste0(exposure_loc, "/post_shbg_mvmr_final.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_shbg_mvmr_final, file=paste0(exposure_loc, "/peri_shbg_mvmr_final.txt"), sep = "\t", row.names = FALSE, quote = FALSE)

post_testo_exp_mvmr_final <- read_exposure_data(filename=paste0(exposure_loc, "/post_testo_mvmr_final.txt"),
                                          sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                          effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                          eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                          samplesize_col = "N")
post_testo_exp_mvmr_final$exposure <- "testosterone"
peri_testo_exp_mvmr_final <- read_exposure_data(filename=paste0(exposure_loc, "/peri_testo_mvmr_final.txt"),
                                          sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                          effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                          eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                          samplesize_col = "N")
peri_testo_exp_mvmr_final$exposure <- "testosterone"

post_shbg_exp_mvmr_final <- read_exposure_data(filename=paste0(exposure_loc, "/post_shbg_mvmr_final.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
post_shbg_exp_mvmr_final$exposure <- "SHBG"
peri_shbg_exp_mvmr_final <- read_exposure_data(filename=paste0(exposure_loc, "/peri_shbg_mvmr_final.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
peri_shbg_exp_mvmr_final$exposure <- "SHBG"

post_testo_shbg_final <- calc_weighted_corr(post_testo_exp_mvmr_final, post_shbg_exp_mvmr_final)
post_testo_shbg_final[,"p.value"]<0.05 # FALSE
peri_testo_shbg_final <- calc_weighted_corr(peri_testo_exp_mvmr_final, peri_shbg_exp_mvmr_final)
peri_testo_shbg_final[,"p.value"]<0.05 # FALSE

# make outcome files
post_testo_exp_mvmr_final$chr.exposure[post_testo_exp_mvmr_final$chr.exposure==23] <- "X"
post_mvmr_coords_final <- perform_liftover(post_testo_exp_mvmr_final)
peri_testo_exp_mvmr_final$chr.exposure[peri_testo_exp_mvmr_final$chr.exposure==23] <- "X"
peri_mvmr_coords_final <- perform_liftover(peri_testo_exp_mvmr_final)
post_mvmr_match_final <- make_outcome_files(exposure_data=post_testo_exp_mvmr_final, outcome_full=gcst_outcome, coords_df=post_mvmr_coords_final$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="post",exposure_name = "multi", mr_type="mvmr")
peri_mvmr_match_final <- make_outcome_files(exposure_data=peri_testo_exp_mvmr_final, outcome_full=gcst_outcome, coords_df=peri_mvmr_coords_final$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "multi", mr_type="mvmr")

post_out_mvmr_final <- read_outcome_data(filename = paste0(outcome_loc, "/post_multi_mvmr_EC.txt"), sep="\t",
                                   snp_col = "SNP", beta_col = "beta",
                                   se_col= "standard_error",
                                   effect_allele_col = "EA", other_allele_col = "OA",
                                   pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                   chr_col = "chromosome", pos_col = "base_pair_location",
                                   eaf_col = "effect_allele_frequency")
post_out_mvmr_final$outcome <- "EC"
peri_out_mvmr_final <- read_outcome_data(filename = paste0(outcome_loc, "/peri_multi_mvmr_EC.txt"), sep="\t",
                                   snp_col = "SNP", beta_col = "beta",
                                   se_col= "standard_error",
                                   effect_allele_col = "EA", other_allele_col = "OA",
                                   pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                   chr_col = "chromosome", pos_col = "base_pair_location",
                                   eaf_col = "effect_allele_frequency")
peri_out_mvmr_final$outcome <- "EC"

colnames(post_testo_exp_mvmr_final)[-1] <- paste0(colnames(post_testo_exp_mvmr_final)[-1], "_testo")
colnames(post_shbg_exp_mvmr_final)[-1] <- paste0(colnames(post_shbg_exp_mvmr_final)[-1], "_shbg")
colnames(peri_testo_exp_mvmr_final)[-1] <- paste0(colnames(peri_testo_exp_mvmr_final)[-1], "_testo")
colnames(peri_shbg_exp_mvmr_final)[-1] <- paste0(colnames(peri_shbg_exp_mvmr_final)[-1], "_shbg")

post_exp_mvmr_final <- post_testo_exp_mvmr_final %>%
  inner_join(post_shbg_exp_mvmr_final, by = "SNP")
post_mvmr_data_final <- post_exp_mvmr_final %>%
  inner_join(post_out_mvmr_final, by = "SNP")
peri_exp_mvmr_final <- peri_testo_exp_mvmr_final %>%
  inner_join(peri_shbg_exp_mvmr_final, by = "SNP")
peri_mvmr_data_final <- peri_exp_mvmr_final %>%
  inner_join(peri_out_mvmr_final, by = "SNP")

build_mvmr_data_final <- function(merged_mvmr_data){
  BXgs_matrix <- as.matrix(merged_mvmr_data[, c("beta.exposure_testo", 
                                                "beta.exposure_shbg")])
  
  # Define the Standard Error matrix
  seBXgs_matrix <- as.matrix(merged_mvmr_data[, c("se.exposure_testo", 
                                                  "se.exposure_shbg")])
  mvmr_ready <- format_mvmr(
    BXGs = BXgs_matrix,
    BYG = merged_mvmr_data$beta.outcome,
    seBXGs = seBXgs_matrix,
    seBYG = merged_mvmr_data$se.outcome,
    RSID = merged_mvmr_data$SNP
  )
  return(mvmr_ready)
}
post_mvmr_prepared_final <- build_mvmr_data_final(post_mvmr_data_final)
peri_mvmr_prepared_final <- build_mvmr_data_final(peri_mvmr_data_final)
rho_post_final <- matrix(c(
  1, -0.01385,
  -0.01385, 1
), nrow = 2, ncol = 2)
rho_peri_final <- matrix(c(
  1, -0.04108,
  -0.04108, 1
), nrow = 2, ncol = 2)
post_Xcovmat_final <- phenocov_mvmr(rho_post_final, post_mvmr_prepared_final[,6:7])
peri_Xcovmat_final <- phenocov_mvmr(rho_peri_final, peri_mvmr_prepared_final[,6:7])
post_sres_final <- strength_mvmr(post_mvmr_prepared_final, gencov = post_Xcovmat_final)
post_pleio_mvmr_final <- pleiotropy_mvmr(post_mvmr_prepared_final, gencov = post_Xcovmat_final)
peri_sres_final <- strength_mvmr(peri_mvmr_prepared_final, gencov = peri_Xcovmat_final)
peri_pleio_mvmr_final <- pleiotropy_mvmr(peri_mvmr_prepared_final, gencov = peri_Xcovmat_final)

# run mvmr; switch to MendelianRandomization package
library(MendelianRandomization)
# postmenopausal
bx_mat <- as.matrix(post_mvmr_data_final[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(post_mvmr_data_final[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- post_mvmr_data_final$beta.outcome
byse_vec <- post_mvmr_data_final$se.outcome
post_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Testosterone", "SHBG"),
                           outcome="EC", snps=post_mvmr_data_final$SNP)

post_mvivw <- mr_mvivw(post_mvinput)
post_mvlasso <- mr_mvlasso(post_mvinput)
post_mvegger <- mr_mvegger(post_mvinput)
post_mvmedian <- mr_mvmedian(post_mvinput)
#post_mvmr_res <- ivw_mvmr(r_input=post_mvmr_prepared_final)
#post_mvmr_res1 <- qhet_mvmr(post_mvmr_prepared_final, rho_post_final, CI = FALSE, iterations = 100)

# perimenopausal
bx_mat <- as.matrix(peri_mvmr_data_final[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(peri_mvmr_data_final[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- peri_mvmr_data_final$beta.outcome
byse_vec <- peri_mvmr_data_final$se.outcome
peri_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Testosterone", "SHBG"),
                           outcome="EC", snps=peri_mvmr_data_final$SNP)

peri_mvivw <- mr_mvivw(peri_mvinput)
peri_mvlasso <- mr_mvlasso(peri_mvinput)
peri_mvegger <- mr_mvegger(peri_mvinput)
peri_mvmedian <- mr_mvmedian(peri_mvinput)

# premenopausal
pre_snps <- unique(c(pre_testo_snps, pre_shbg_snps)) # 61
pre_snps <- unique(id_map[pre_snps]) # 59
pre_testo_mvmr <- pre_testo_tobit_all[pre_testo_tobit_all$snp_id%in%pre_snps,]
pre_shbg_mvmr <- pre_shbg_tobit_all[pre_shbg_tobit_all$snp_id%in%pre_snps,]

pre_testo_mvmr <- merge(pre_testo_mvmr, pre_testo_info, by="snp_id", all.x=TRUE)

pre_shbg_mvmr <- merge(pre_shbg_mvmr, pre_shbg_info, by="snp_id", all.x=TRUE)

write.table(pre_testo_mvmr, file=paste0(exposure_loc, "/pre_testo_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_shbg_mvmr, file=paste0(exposure_loc, "/pre_shbg_mvmr.txt"), sep = "\t", row.names = FALSE, quote = FALSE)


pre_testo_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_testo_mvmr.txt"),
                                         sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                         effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                         eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                         samplesize_col = "N")
pre_testo_exp_mvmr$exposure <- "testosterone"

pre_shbg_exp_mvmr <- read_exposure_data(filename=paste0(exposure_loc, "/pre_shbg_mvmr.txt"),
                                        sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                        effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                        eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                        samplesize_col = "N")
pre_shbg_exp_mvmr$exposure <- "SHBG"

pre_testo_shbg <- calc_weighted_corr(pre_testo_exp_mvmr, pre_shbg_exp_mvmr)
pre_testo_shbg[,"p.value"]<0.05 # FALSE

# make outcome files
pre_testo_exp_mvmr$chr.exposure[pre_testo_exp_mvmr$chr.exposure==23] <- "X"
pre_mvmr_coords <- perform_liftover(pre_testo_exp_mvmr)

pre_mvmr_match <- make_outcome_files(exposure_data=pre_testo_exp_mvmr, outcome_full=gcst_outcome, coords_df=pre_mvmr_coords$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "multi", mr_type="mvmr")

# read outcome data
pre_out_mvmr <- read_outcome_data(filename = paste0(outcome_loc, "/pre_multi_mvmr_EC.txt"), sep="\t",
                                  snp_col = "SNP", beta_col = "beta",
                                  se_col= "standard_error",
                                  effect_allele_col = "EA", other_allele_col = "OA",
                                  pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                  chr_col = "chromosome", pos_col = "base_pair_location",
                                  eaf_col = "effect_allele_frequency")
pre_out_mvmr$outcome <- "EC"

# merge mvmr data
colnames(pre_testo_exp_mvmr)[-1] <- paste0(colnames(pre_testo_exp_mvmr)[-1], "_testo")
colnames(pre_shbg_exp_mvmr)[-1] <- paste0(colnames(pre_shbg_exp_mvmr)[-1], "_shbg")

pre_exp_mvmr <- pre_testo_exp_mvmr %>%
  inner_join(pre_shbg_exp_mvmr, by = "SNP")
pre_mvmr_data <- pre_exp_mvmr %>%
  inner_join(pre_out_mvmr, by = "SNP")

pre_mvmr_prepared <- build_mvmr_data_final(pre_mvmr_data)

pre_Xcovmat <- phenocov_mvmr(rho_pre[2:3,2:3], pre_mvmr_prepared[,6:7])

pre_sres <- strength_mvmr(pre_mvmr_prepared, gencov = pre_Xcovmat)
pre_pleio_mvmr <- pleiotropy_mvmr(pre_mvmr_prepared, gencov = pre_Xcovmat)

bx_mat <- as.matrix(pre_mvmr_data[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(pre_mvmr_data[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- pre_mvmr_data$beta.outcome
byse_vec <- pre_mvmr_data$se.outcome
pre_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                          exposure=c("Testosterone", "SHBG"),
                          outcome="EC", snps=pre_mvmr_data$SNP)

pre_mvivw <- mr_mvivw(pre_mvinput)
pre_mvlasso <- mr_mvlasso(pre_mvinput)
pre_mvegger <- mr_mvegger(pre_mvinput)
pre_mvmedian <- mr_mvmedian(pre_mvinput)

# hrt
bx_mat <- as.matrix(hrt_mvmr_data[, c("beta.exposure_e", "beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(hrt_mvmr_data[, c("se.exposure_e", "se.exposure_testo", "se.exposure_shbg")])
by_vec <- hrt_mvmr_data$beta.outcome
byse_vec <- hrt_mvmr_data$se.outcome
hrt_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Estradiol","Testosterone", "SHBG"),
                           outcome="EC", snps=hrt_mvmr_data$SNP)
hrt_mvivw <- mr_mvivw(hrt_mvinput)
hrt_mvlasso <- mr_mvlasso(hrt_mvinput)
hrt_mvegger <- mr_mvegger(hrt_mvinput)
hrt_mvmedian <- mr_mvmedian(hrt_mvinput)

########
# mr clust
# library(devtools)
# install_github("cnfoley/mrclust", build_vignettes = FALSE)
library(mrclust)
library(ieugwasr)
run_mr_clust <- function(harmo_data){
  bx <- harmo_data$beta.exposure
  bxse <- harmo_data$se.exposure
  by <- harmo_data$beta.outcome
  byse <- harmo_data$se.outcome
  ratio_est <- by/bx
  ratio_est_se <- byse/abs(bx)
  snp_names <- harmo_data$SNP
  res_em = mr_clust_em(theta = ratio_est, theta_se = ratio_est_se, bx = bx,
                                 by = by, bxse = bxse, byse = byse, obs_names = snp_names)
  return(res_em)
}
################
# for the perimenopausal shbg
exposure="SHBG"
peri_shbg_res_em <- run_mr_clust(peri_shbg_harmo)

peri_shbg_res_em$plots$two_stage +
  ggplot2::xlim(0, max(abs(bx) + 2*bxse)) +
  ggplot2::xlab(paste0("Genetic association with ", exposure)) +
  ggplot2::ylab("Genetic association with EC") +
  ggplot2::ggtitle("")

peri_shbg_cluster1_snps <- peri_shbg_res_em$results$best$observation[peri_shbg_res_em$results$best$cluster_class=="1"] #16
peri_shbg_cluster1_snps[1]<-toupper(peri_shbg_cluster1_snps[1])

# for testosterone too
exposure="testo"
peri_testo_res_em <- run_mr_clust(peri_testo_harmo) # 20

peri_testo_res_em$plots$two_stage +
  ggplot2::xlim(0, max(abs(bx) + 2*bxse)) +
  ggplot2::xlab(paste0("Genetic association with ", exposure)) +
  ggplot2::ylab("Genetic association with EC") +
  ggplot2::ggtitle("")

peri_testo_cluster1_snps <- peri_testo_res_em$results$best$observation[peri_testo_res_em$results$best$cluster_class=="1"] # 2
peri_testo_cluster2_snps <- peri_testo_res_em$results$best$observation[peri_testo_res_em$results$best$cluster_class=="2"] # 13
peri_testo_cluster2_snps[1:2]<-toupper(peri_testo_cluster2_snps[1:2])


# secondary MVMR
# SHBG Cluster 1 + Testosterone Cluster 1
peri_mvmr_snps_mrclust11 <- unique(c(peri_testo_cluster1_snps, peri_shbg_cluster1_snps)) # 17
peri_mvmr_snps_mrclust11 <- unique(id_map[peri_mvmr_snps_mrclust11]) # 17
# extract data
peri_testo_mvmr_mrclust <- peri_testo_tobit_all[peri_testo_tobit_all$snp_id%in%peri_mvmr_snps_mrclust11,]
peri_shbg_mvmr_mrclust <- peri_shbg_tobit_all[peri_shbg_tobit_all$snp_id%in%peri_mvmr_snps_mrclust11,]
peri_testo_mvmr_mrclust <- merge(peri_testo_mvmr_mrclust, peri_testo_info, by="snp_id", all.x=TRUE)
peri_shbg_mvmr_mrclust <- merge(peri_shbg_mvmr_mrclust, peri_shbg_info, by="snp_id", all.x=TRUE)
write.table(peri_testo_mvmr_mrclust, file=paste0(exposure_loc, "/peri_testo_mvmr_mrclust11.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_shbg_mvmr_mrclust, file=paste0(exposure_loc, "/peri_shbg_mvmr_mrclust11.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
peri_testo_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/peri_testo_mvmr_mrclust11.txt"),
                                                  sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                                  effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                  eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                  samplesize_col = "N")
peri_testo_exp_mvmr_mrclust$exposure <- "testosterone"
peri_shbg_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/peri_shbg_mvmr_mrclust11.txt"),
                                                 sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                                 effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                 eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                 samplesize_col = "N")
peri_shbg_exp_mvmr_mrclust$exposure <- "SHBG"
peri_testo_shbg_mrclust11 <- calc_weighted_corr(peri_testo_exp_mvmr_mrclust, peri_shbg_exp_mvmr_mrclust)
peri_testo_shbg_mrclust11[,"p.value"]<0.05 # false

# make outcome files
peri_testo_exp_mvmr_mrclust$chr.exposure[peri_testo_exp_mvmr_mrclust$chr.exposure==23] <- "X"
peri_mvmr_coords_mrclust <- perform_liftover(peri_testo_exp_mvmr_mrclust)
peri_mvmr_match_mrclust <- make_outcome_files(exposure_data=peri_testo_exp_mvmr_mrclust, outcome_full=gcst_outcome, coords_df=peri_mvmr_coords_mrclust$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "multi11", mr_type="mvmr")
peri_out_mvmr_mrclust <- read_outcome_data(filename = paste0(outcome_loc, "/peri_multi11_mvmr_EC.txt"), sep="\t",
                                           snp_col = "SNP", beta_col = "beta",
                                           se_col= "standard_error",
                                           effect_allele_col = "EA", other_allele_col = "OA",
                                           pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                           chr_col = "chromosome", pos_col = "base_pair_location",
                                           eaf_col = "effect_allele_frequency")
peri_out_mvmr_mrclust$outcome <- "EC"
colnames(peri_testo_exp_mvmr_mrclust)[-1] <- paste0(colnames(peri_testo_exp_mvmr_mrclust)[-1], "_testo")
colnames(peri_shbg_exp_mvmr_mrclust)[-1] <- paste0(colnames(peri_shbg_exp_mvmr_mrclust)[-1], "_shbg")
peri_exp_mvmr_mrclust <- peri_testo_exp_mvmr_mrclust %>%
  inner_join(peri_shbg_exp_mvmr_mrclust, by = "SNP")
peri_mvmr_data_mrclust <- peri_exp_mvmr_mrclust %>%
  inner_join(peri_out_mvmr_mrclust, by = "SNP") 
peri_mvmr_prepared_mrclust <- build_mvmr_data_final(peri_mvmr_data_mrclust)
peri_Xcovmat_mrclust <- phenocov_mvmr(rho_peri_final, peri_mvmr_prepared_mrclust[,6:7])
peri_sres_mrclust11 <- strength_mvmr(peri_mvmr_prepared_mrclust, gencov = peri_Xcovmat_mrclust)
peri_pleio_mvmr_mrclust11 <- pleiotropy_mvmr(peri_mvmr_prepared_mrclust, gencov = peri_Xcovmat_mrclust)
# exposure 1 gets f-stat < 10
bx_mat <- as.matrix(peri_mvmr_data_mrclust[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(peri_mvmr_data_mrclust[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- peri_mvmr_data_mrclust$beta.outcome
byse_vec <- peri_mvmr_data_mrclust$se.outcome
peri_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Testosterone", "SHBG"),
                           outcome="EC", snps=peri_mvmr_data_mrclust$SNP)

peri_mvivw_mrclust11 <- mr_mvivw(peri_mvinput)
peri_mvlasso_mrclust11 <- mr_mvlasso(peri_mvinput)
peri_mvegger_mrclust11 <- mr_mvegger(peri_mvinput)
peri_mvmedian_mrclust11 <- mr_mvmedian(peri_mvinput)

# SHBG Cluster 1 + Testosterone Cluster 2
peri_mvmr_snps_mrclust12 <- unique(c(peri_testo_cluster2_snps, peri_shbg_cluster1_snps)) # 28
peri_mvmr_snps_mrclust12 <- unique(id_map[peri_mvmr_snps_mrclust12]) # 28
# extract data
peri_testo_mvmr_mrclust <- peri_testo_tobit_all[peri_testo_tobit_all$snp_id%in%peri_mvmr_snps_mrclust12,]
peri_shbg_mvmr_mrclust <- peri_shbg_tobit_all[peri_shbg_tobit_all$snp_id%in%peri_mvmr_snps_mrclust12,]
peri_testo_mvmr_mrclust <- merge(peri_testo_mvmr_mrclust, peri_testo_info, by="snp_id", all.x=TRUE)
peri_shbg_mvmr_mrclust <- merge(peri_shbg_mvmr_mrclust, peri_shbg_info, by="snp_id", all.x=TRUE)
write.table(peri_testo_mvmr_mrclust, file=paste0(exposure_loc, "/peri_testo_mvmr_mrclust12.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(peri_shbg_mvmr_mrclust, file=paste0(exposure_loc, "/peri_shbg_mvmr_mrclust12.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
peri_testo_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/peri_testo_mvmr_mrclust12.txt"),
                                                  sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                                  effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                  eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                  samplesize_col = "N")
peri_testo_exp_mvmr_mrclust$exposure <- "testosterone"
peri_shbg_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/peri_shbg_mvmr_mrclust12.txt"),
                                                 sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                                 effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                 eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                 samplesize_col = "N")
peri_shbg_exp_mvmr_mrclust$exposure <- "SHBG"
peri_testo_shbg_mrclust12 <- calc_weighted_corr(peri_testo_exp_mvmr_mrclust, peri_shbg_exp_mvmr_mrclust)
peri_testo_shbg_mrclust12[,"p.value"]<0.05 # false
# make outcome files
peri_testo_exp_mvmr_mrclust$chr.exposure[peri_testo_exp_mvmr_mrclust$chr.exposure==23] <- "X"
peri_mvmr_coords_mrclust <- perform_liftover(peri_testo_exp_mvmr_mrclust)
peri_mvmr_match_mrclust <- make_outcome_files(exposure_data=peri_testo_exp_mvmr_mrclust, outcome_full=gcst_outcome, coords_df=peri_mvmr_coords_mrclust$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="peri",exposure_name = "multi12", mr_type="mvmr")
peri_out_mvmr_mrclust <- read_outcome_data(filename = paste0(outcome_loc, "/peri_multi12_mvmr_EC.txt"), sep="\t",
                                           snp_col = "SNP", beta_col = "beta",
                                           se_col= "standard_error",
                                           effect_allele_col = "EA", other_allele_col = "OA",
                                           pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                           chr_col = "chromosome", pos_col = "base_pair_location",
                                           eaf_col = "effect_allele_frequency") # 28
peri_out_mvmr_mrclust$outcome <- "EC"
colnames(peri_testo_exp_mvmr_mrclust)[-1] <- paste0(colnames(peri_testo_exp_mvmr_mrclust)[-1], "_testo")
colnames(peri_shbg_exp_mvmr_mrclust)[-1] <- paste0(colnames(peri_shbg_exp_mvmr_mrclust)[-1], "_shbg")
peri_exp_mvmr_mrclust <- peri_testo_exp_mvmr_mrclust %>%
  inner_join(peri_shbg_exp_mvmr_mrclust, by = "SNP")
peri_mvmr_data_mrclust <- peri_exp_mvmr_mrclust %>%
  inner_join(peri_out_mvmr_mrclust, by = "SNP") 
peri_mvmr_prepared_mrclust <- build_mvmr_data_final(peri_mvmr_data_mrclust)
peri_Xcovmat_mrclust <- phenocov_mvmr(rho_peri_final, peri_mvmr_prepared_mrclust[,6:7])
peri_sres_mrclust12 <- strength_mvmr(peri_mvmr_prepared_mrclust, gencov = peri_Xcovmat_mrclust)
peri_pleio_mvmr_mrclust12 <- pleiotropy_mvmr(peri_mvmr_prepared_mrclust, gencov = peri_Xcovmat_mrclust)
# pleio test still show p-value < 0.05
bx_mat <- as.matrix(peri_mvmr_data_mrclust[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(peri_mvmr_data_mrclust[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- peri_mvmr_data_mrclust$beta.outcome
byse_vec <- peri_mvmr_data_mrclust$se.outcome
peri_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Testosterone", "SHBG"),
                           outcome="EC", snps=peri_mvmr_data_mrclust$SNP)

peri_mvivw_mrclust12 <- mr_mvivw(peri_mvinput)
peri_mvlasso_mrclust12 <- mr_mvlasso(peri_mvinput)
peri_mvegger_mrclust12 <- mr_mvegger(peri_mvinput)
peri_mvmedian_mrclust12 <- mr_mvmedian(peri_mvinput)

# do the same for premenopausal
exposure="testo"
pre_testo_res_em <- run_mr_clust(pre_testo_harmo)
pre_testo_res_em$plots$two_stage +
  ggplot2::xlim(0, max(abs(bx) + 2*bxse)) +
  ggplot2::xlab("Genetic association with testosterone") +
  ggplot2::ylab("Genetic association with EC") +
  ggplot2::ggtitle("")

pre_testo_cluster1_snps <- pre_testo_res_em$results$best$observation[pre_testo_res_em$results$best$cluster_class=="1"] #7
pre_testo_cluster2_snps <- pre_testo_res_em$results$best$observation[pre_testo_res_em$results$best$cluster_class=="2"] #21

exposure="shbg"
pre_shbg_res_em <- run_mr_clust(pre_shbg_harmo)

pre_shbg_res_em$plots$two_stage +
  ggplot2::xlim(0, max(abs(bx) + 2*bxse)) +
  ggplot2::xlab("Genetic association with shbg") +
  ggplot2::ylab("Genetic association with EC") +
  ggplot2::ggtitle("")

pre_shbg_cluster1_snps <- pre_shbg_res_em$results$best$observation[pre_shbg_res_em$results$best$cluster_class=="1"] #29

# SHBG Cluster 1 + Testosterone Cluster 1
pre_mvmr_snps_mrclust11 <- unique(c(pre_testo_cluster1_snps, pre_shbg_cluster1_snps)) # 36
pre_mvmr_snps_mrclust11 <- unique(id_map[pre_mvmr_snps_mrclust11]) # 36
# extract data
pre_testo_mvmr_mrclust <- pre_testo_tobit_all[pre_testo_tobit_all$snp_id%in%pre_mvmr_snps_mrclust11,]
pre_shbg_mvmr_mrclust <- pre_shbg_tobit_all[pre_shbg_tobit_all$snp_id%in%pre_mvmr_snps_mrclust11,]
pre_testo_mvmr_mrclust <- merge(pre_testo_mvmr_mrclust, pre_testo_info, by="snp_id", all.x=TRUE)
pre_shbg_mvmr_mrclust <- merge(pre_shbg_mvmr_mrclust, pre_shbg_info, by="snp_id", all.x=TRUE)
write.table(pre_testo_mvmr_mrclust, file=paste0(exposure_loc, "/pre_testo_mvmr_mrclust11.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_shbg_mvmr_mrclust, file=paste0(exposure_loc, "/pre_shbg_mvmr_mrclust11.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
pre_testo_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/pre_testo_mvmr_mrclust11.txt"),
                                                  sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                                  effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                  eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                  samplesize_col = "N")
pre_testo_exp_mvmr_mrclust$exposure <- "testosterone"
pre_shbg_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/pre_shbg_mvmr_mrclust11.txt"),
                                                 sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                                 effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                 eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                 samplesize_col = "N")
pre_shbg_exp_mvmr_mrclust$exposure <- "SHBG"
pre_testo_shbg_mrclust11 <- calc_weighted_corr(pre_testo_exp_mvmr_mrclust, pre_shbg_exp_mvmr_mrclust)
pre_testo_shbg_mrclust11[,"p.value"]<0.05 # false
# make outcome files
pre_testo_exp_mvmr_mrclust$chr.exposure[pre_testo_exp_mvmr_mrclust$chr.exposure==23] <- "X"
pre_mvmr_coords_mrclust <- perform_liftover(pre_testo_exp_mvmr_mrclust)
pre_mvmr_match_mrclust <- make_outcome_files(exposure_data=pre_testo_exp_mvmr_mrclust, outcome_full=gcst_outcome, coords_df=pre_mvmr_coords_mrclust$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "multi11", mr_type="mvmr")
pre_out_mvmr_mrclust <- read_outcome_data(filename = paste0(outcome_loc, "/pre_multi11_mvmr_EC.txt"), sep="\t",
                                           snp_col = "SNP", beta_col = "beta",
                                           se_col= "standard_error",
                                           effect_allele_col = "EA", other_allele_col = "OA",
                                           pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                           chr_col = "chromosome", pos_col = "base_pair_location",
                                           eaf_col = "effect_allele_frequency")
pre_out_mvmr_mrclust$outcome <- "EC"
colnames(pre_testo_exp_mvmr_mrclust)[-1] <- paste0(colnames(pre_testo_exp_mvmr_mrclust)[-1], "_testo")
colnames(pre_shbg_exp_mvmr_mrclust)[-1] <- paste0(colnames(pre_shbg_exp_mvmr_mrclust)[-1], "_shbg")
pre_exp_mvmr_mrclust <- pre_testo_exp_mvmr_mrclust %>%
  inner_join(pre_shbg_exp_mvmr_mrclust, by = "SNP")
pre_mvmr_data_mrclust <- pre_exp_mvmr_mrclust %>%
  inner_join(pre_out_mvmr_mrclust, by = "SNP") 
pre_mvmr_prepared_mrclust <- build_mvmr_data_final(pre_mvmr_data_mrclust)
pre_Xcovmat_mrclust <- phenocov_mvmr(rho_pre[2:3,2:3], pre_mvmr_prepared_mrclust[,6:7])
pre_sres_mrclust11 <- strength_mvmr(pre_mvmr_prepared_mrclust, gencov = pre_Xcovmat_mrclust)
pre_pleio_mvmr_mrclust11 <- pleiotropy_mvmr(pre_mvmr_prepared_mrclust, gencov = pre_Xcovmat_mrclust) #significant
bx_mat <- as.matrix(pre_mvmr_data_mrclust[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(pre_mvmr_data_mrclust[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- pre_mvmr_data_mrclust$beta.outcome
byse_vec <- pre_mvmr_data_mrclust$se.outcome
pre_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Testosterone", "SHBG"),
                           outcome="EC", snps=pre_mvmr_data_mrclust$SNP)

pre_mvivw_mrclust11 <- mr_mvivw(pre_mvinput)
pre_mvlasso_mrclust11 <- mr_mvlasso(pre_mvinput)
pre_mvegger_mrclust11 <- mr_mvegger(pre_mvinput)
pre_mvmedian_mrclust11 <- mr_mvmedian(pre_mvinput)

# SHBG Cluster 1 + Testosterone Cluster 2
pre_mvmr_snps_mrclust12 <- unique(c(pre_testo_cluster2_snps, pre_shbg_cluster1_snps))
pre_mvmr_snps_mrclust12 <- unique(id_map[pre_mvmr_snps_mrclust12]) # 48
# extract data
pre_testo_mvmr_mrclust <- pre_testo_tobit_all[pre_testo_tobit_all$snp_id%in%pre_mvmr_snps_mrclust12,]
pre_shbg_mvmr_mrclust <- pre_shbg_tobit_all[pre_shbg_tobit_all$snp_id%in%pre_mvmr_snps_mrclust12,]
pre_testo_mvmr_mrclust <- merge(pre_testo_mvmr_mrclust, pre_testo_info, by="snp_id", all.x=TRUE)
pre_shbg_mvmr_mrclust <- merge(pre_shbg_mvmr_mrclust, pre_shbg_info, by="snp_id", all.x=TRUE)
write.table(pre_testo_mvmr_mrclust, file=paste0(exposure_loc, "/pre_testo_mvmr_mrclust12.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pre_shbg_mvmr_mrclust, file=paste0(exposure_loc, "/pre_shbg_mvmr_mrclust12.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
pre_testo_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/pre_testo_mvmr_mrclust12.txt"),
                                                  sep="\t", snp_col="snp_id", beta_col="slope", se_col="se",
                                                  effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                  eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                  samplesize_col = "N")
pre_testo_exp_mvmr_mrclust$exposure <- "testosterone"
pre_shbg_exp_mvmr_mrclust <- read_exposure_data(filename=paste0(exposure_loc, "/pre_shbg_mvmr_mrclust12.txt"),
                                                 sep="\t", snp_col="snp_id", beta_col="beta", se_col="se",
                                                 effect_allele_col="Tested_Allele", other_allele_col="Other_Allele",
                                                 eaf_col="EAF",chr_col="CHR",pval_col = "p_val",pos_col = "POS",
                                                 samplesize_col = "N")
pre_shbg_exp_mvmr_mrclust$exposure <- "SHBG"
pre_testo_shbg_mrclust12 <- calc_weighted_corr(pre_testo_exp_mvmr_mrclust, pre_shbg_exp_mvmr_mrclust)
pre_testo_shbg_mrclust12[,"p.value"]<0.05 # false
# make outcome files
pre_testo_exp_mvmr_mrclust$chr.exposure[pre_testo_exp_mvmr_mrclust$chr.exposure==23] <- "X"
pre_mvmr_coords_mrclust <- perform_liftover(pre_testo_exp_mvmr_mrclust)
pre_mvmr_match_mrclust <- make_outcome_files(exposure_data=pre_testo_exp_mvmr_mrclust, outcome_full=gcst_outcome, coords_df=pre_mvmr_coords_mrclust$coords_37, out_chr="chromosome", out_pos="base_pair_location", out_ea ="effect_allele", out_oa="other_allele", stratum="pre",exposure_name = "multi12", mr_type="mvmr")
pre_out_mvmr_mrclust <- read_outcome_data(filename = paste0(outcome_loc, "/pre_multi12_mvmr_EC.txt"), sep="\t",
                                           snp_col = "SNP", beta_col = "beta",
                                           se_col= "standard_error",
                                           effect_allele_col = "EA", other_allele_col = "OA",
                                           pval_col = "p_value", ncase_col = "ncase", ncontrol_col = "ncontrol",
                                           chr_col = "chromosome", pos_col = "base_pair_location",
                                           eaf_col = "effect_allele_frequency") # 28
pre_out_mvmr_mrclust$outcome <- "EC"
colnames(pre_testo_exp_mvmr_mrclust)[-1] <- paste0(colnames(pre_testo_exp_mvmr_mrclust)[-1], "_testo")
colnames(pre_shbg_exp_mvmr_mrclust)[-1] <- paste0(colnames(pre_shbg_exp_mvmr_mrclust)[-1], "_shbg")
pre_exp_mvmr_mrclust <- pre_testo_exp_mvmr_mrclust %>%
  inner_join(pre_shbg_exp_mvmr_mrclust, by = "SNP")
pre_mvmr_data_mrclust <- pre_exp_mvmr_mrclust %>%
  inner_join(pre_out_mvmr_mrclust, by = "SNP") 
pre_mvmr_prepared_mrclust <- build_mvmr_data_final(pre_mvmr_data_mrclust)
pre_Xcovmat_mrclust <- phenocov_mvmr(rho_pre[2:3,2:3], pre_mvmr_prepared_mrclust[,6:7])
pre_sres_mrclust12 <- strength_mvmr(pre_mvmr_prepared_mrclust, gencov = pre_Xcovmat_mrclust)
pre_pleio_mvmr_mrclust12 <- pleiotropy_mvmr(pre_mvmr_prepared_mrclust, gencov = pre_Xcovmat_mrclust) # significant
# pleio test still show p-value < 0.05
bx_mat <- as.matrix(pre_mvmr_data_mrclust[, c("beta.exposure_testo", "beta.exposure_shbg")])
bxse_mat <- as.matrix(pre_mvmr_data_mrclust[, c("se.exposure_testo", "se.exposure_shbg")])
by_vec <- pre_mvmr_data_mrclust$beta.outcome
byse_vec <- pre_mvmr_data_mrclust$se.outcome
pre_mvinput <- mr_mvinput(bx=bx_mat, bxse=bxse_mat, by=by_vec, byse=byse_vec,
                           exposure=c("Testosterone", "SHBG"),
                           outcome="EC", snps=pre_mvmr_data_mrclust$SNP)

pre_mvivw_mrclust12 <- mr_mvivw(pre_mvinput)
pre_mvlasso_mrclust12 <- mr_mvlasso(pre_mvinput)
pre_mvegger_mrclust12 <- mr_mvegger(pre_mvinput)
pre_mvmedian_mrclust12 <- mr_mvmedian(pre_mvinput)
