# for MVMR we want variants to be independent too, but by merging the clumped snps
# we have gotten several SNPs falling in one loci, so a secondary clumping is needed

# from the full info file (e.g., postmenopausal), we divide them into different chromosomes, we don't need to consider p-values now
post_testo_info <- read.table(paste0("candidates_info_testo_postmp.txt"), header=TRUE)
info_colnames <- c("CHR", "POS", "snp_id", "Tested_Allele", "Other_Allele", "EAF", "N")
colnames(post_testo_info) <- info_colnames

# add just 0s as the p-value field
post_testo_info$P <- 0
post_testo_info$CHR[post_testo_info$CHR==23]<-"X"
# separate by chromosomes
for (i in c(1:22, "X")){
  sub <- post_testo_info[post_testo_info$CHR==i,]
  write.table(sub, file=paste0("for_2nd_clump_chr", i, ".txt"), col.names=TRUE, row.names=FALSE, quote=FALSE)
}