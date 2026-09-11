# output the combined GWAS results to tsv file to run LDSC

# estradiol
load("postmp_gwas.RData")
postmp_result<- data.frame(SNP=postmp_result$MarkerID, CHR = postmp_result$CHR, BP=postmp_result$POS, A1 = postmp_result$Allele1, A2 = postmp_result$Allele2, BETA=postmp_result$BETA, P=postmp_result$p.value,N=postmp_result$N)
write.table(postmp_result, file="postmp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("perimp_gwas.RData")
perimp_result<- data.frame(SNP=perimp_result$MarkerID, CHR = perimp_result$CHR, BP=perimp_result$POS, A1 = perimp_result$Allele1, A2 = perimp_result$Allele2, BETA=perimp_result$BETA, P=perimp_result$p.value,N=perimp_result$N)
write.table(perimp_result, file="perimp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("premp_gwas.RData")
premp_result<- data.frame(SNP=premp_result$MarkerID, CHR = premp_result$CHR, BP=premp_result$POS, A1 = premp_result$Allele1, A2 = premp_result$Allele2, BETA=premp_result$BETA, P=premp_result$p.value,N=premp_result$N)
write.table(premp_result, file="premp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("hrt_gwas.RData")
hrt_result<- data.frame(SNP=hrt_result$MarkerID, CHR = hrt_result$CHR, BP=hrt_result$POS, A1 = hrt_result$Allele1, A2 = hrt_result$Allele2, BETA=hrt_result$BETA, P=hrt_result$p.value,N=hrt_result$N)
write.table(hrt_result, file="hrt_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)


# testosterone
load("/TESTOSTERONE/postmp_gwas.RData")
postmp_result<- data.frame(SNP=postmp_result$MarkerID, CHR = postmp_result$CHR, BP=postmp_result$POS, A1 = postmp_result$Allele1, A2 = postmp_result$Allele2, BETA=postmp_result$BETA, P=postmp_result$p.value,N=postmp_result$N)
write.table(postmp_result, file="/TESTOSTERONE/postmp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("/TESTOSTERONE/perimp_gwas.RData")
perimp_result<- data.frame(SNP=perimp_result$MarkerID, CHR = perimp_result$CHR, BP=perimp_result$POS, A1 = perimp_result$Allele1, A2 = perimp_result$Allele2, BETA=perimp_result$BETA, P=perimp_result$p.value,N=perimp_result$N)
write.table(perimp_result, file="/TESTOSTERONE/perimp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("/TESTOSTERONE/premp_gwas.RData")
premp_result<- data.frame(SNP=premp_result$MarkerID, CHR = premp_result$CHR, BP=premp_result$POS, A1 = premp_result$Allele1, A2 = premp_result$Allele2, BETA=premp_result$BETA, P=premp_result$p.value,N=premp_result$N)
write.table(premp_result, file="/TESTOSTERONE/premp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("/TESTOSTERONE/hrt_gwas.RData")
hrt_result<- data.frame(SNP=hrt_result$MarkerID, CHR = hrt_result$CHR, BP=hrt_result$POS, A1 = hrt_result$Allele1, A2 = hrt_result$Allele2, BETA=hrt_result$BETA, P=hrt_result$p.value,N=hrt_result$N)
write.table(hrt_result, file="/TESTOSTERONE/hrt_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

# shbg
load("/SHBG/postmp_gwas.RData")
postmp_result<- data.frame(SNP=postmp_result$MarkerID, CHR = postmp_result$CHR, BP=postmp_result$POS, A1 = postmp_result$Allele1, A2 = postmp_result$Allele2, BETA=postmp_result$BETA, P=postmp_result$p.value,N=postmp_result$N)
write.table(postmp_result, file="/SHBG/postmp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("/SHBG/perimp_gwas.RData")
perimp_result<- data.frame(SNP=perimp_result$MarkerID, CHR = perimp_result$CHR, BP=perimp_result$POS, A1 = perimp_result$Allele1, A2 = perimp_result$Allele2, BETA=perimp_result$BETA, P=perimp_result$p.value,N=perimp_result$N)
write.table(perimp_result, file="/SHBG/perimp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("/SHBG/premp_gwas.RData")
premp_result<- data.frame(SNP=premp_result$MarkerID, CHR = premp_result$CHR, BP=premp_result$POS, A1 = premp_result$Allele1, A2 = premp_result$Allele2, BETA=premp_result$BETA, P=premp_result$p.value,N=premp_result$N)
write.table(premp_result, file="/SHBG/premp_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

load("/SHBG/hrt_gwas.RData")
hrt_result<- data.frame(SNP=hrt_result$MarkerID, CHR = hrt_result$CHR, BP=hrt_result$POS, A1 = hrt_result$Allele1, A2 = hrt_result$Allele2, BETA=hrt_result$BETA, P=hrt_result$p.value,N=hrt_result$N)
write.table(hrt_result, file="/SHBG/hrt_result.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)
