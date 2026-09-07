# record the inclusion and exclusion of individuals for testosterone GWAS

# `temp` is the loaded full UKB phenotyping data
temp <- temp[, c("f.eid", "f.31.0.0", "f.22001.0.0", "f.21003.0.0", "f.34.0.0",
  "f.22009.0.1", "f.22009.0.2", "f.22009.0.3", "f.22009.0.4", "f.22009.0.5",
  "f.22009.0.6", "f.22009.0.7", "f.22009.0.8", "f.22009.0.9", "f.22009.0.10",
  "f.22009.0.11", "f.22009.0.12", "f.22009.0.13", "f.22009.0.14", "f.22009.0.15", "f.22009.0.16",
  "f.22000.0.0","f.22006.0.0", "f.21000.0.0", "f.20115.0.0",
  "f.2804.0.0", "f.2784.0.0", "f.10132.0.0", "f.3546.0.0", "f.2814.0.0", "f.3536.0.0",
  "f.30850.0.0", "f.30856.0.0",
  "f.21001.0.0", "f.20116.0.0", "f.1249.0.0", "f.1239.0.0",
  "f.20004.0.0", "f.20011.0.0" , "f.6153.0.0", "f.20003.0.0", "f.137.0.0",
  "f.3140.0.0", "f.20002.0.0"
)]
colnames(temp) <- c(
  "IID", "sex", "genetic_sex", "age", "yob",
  "PC1", "PC2", "PC3", "PC4", "PC5",
  "PC6", "PC7", "PC8", "PC9", "PC10",
  "PC11", "PC12", "PC13", "PC14", "PC15", "PC16",
  "batch_gene", "caucasian", "sp_ethnicity", "country_birth",
  "age_last_oc", "ever_oc", "progestan_oc", "age_last_hrt", "ever_hrt", "age_started_hrt",
  "testo_lev", "testo_rep",
  "bmi", "sp_smoking", "tobacco_past", "tobacco_current",
  "operation_code", "operation_age", "more_medication", "interview_medication", "num_medication",
  "pregnant", "illness"
)
temp$sp_smoking[which(temp$sp_smoking < 0)] <- NA

N <- length(temp$IID)
print(paste0("The total initial sample size is ", N, "."))
samples_X_from_headerless <- read.table("ukb41143_imp_chrX_v3_s486617.sample", header = FALSE)
samples_X_from_headerless <- samples_X_from_headerless$V2
samples_X_from_headerless <- samples_X_from_headerless[3:length(samples_X_from_headerless)]
print(paste0("There are ", length(which(!temp$IID %in% samples_X_from_headerless)), " individuals with unavailable genotyping."))
temp <- temp[which(temp$IID %in% samples_X_from_headerless), ]
print(paste0("After removing those without genotyping data, there are ", nrow(temp), " individuals left."))

# add ethnicity, based on prive et al 2022
PC_UKBB <- temp[, c("IID", paste0("PC", 1:16))]
all_pc <- complete.cases(PC_UKBB)
iid_all_pc <- PC_UKBB[all_pc, "IID"]
PC_UKBB <- PC_UKBB[all_pc, -1]
print(paste0(nrow(PC_UKBB), " participants have all 16 PCs available."))

all_centers <- read.csv("pop_centers.csv", stringsAsFactors = FALSE)

all_sq_dist <- apply(all_centers[-1], 1, function(one_center) {
  rowSums(sweep(PC_UKBB, 2, one_center, '-')^2)
})
thr_sq_dist <- max(dist(all_centers[-1])^2) * 0.002 / 0.16
group <- apply(all_sq_dist, 1, function(x) {
  grp <- NA
  ind <- which.min(x)
  if (isTRUE(x[ind] < thr_sq_dist)) {
    grp <- all_centers$Ancestry[ind]
    # We used a more stringent cutoff for the Ashkenazi group
    if (grp == "Ashkenazi" && x[ind] > 12.5^2) grp <- NA
  }
  grp
})

prive_group <- data.frame(IID = iid_all_pc, Popn_Center = group)
# remove those who do not have all PCs available; we've already done this
temp <- temp[which(temp$IID %in% iid_all_pc), ]
# merge ethnicity column
temp <- merge(temp, prive_group, by = "IID", all.x = TRUE)

# further group the 9 centers into 5 groups
group_ethnicity <- function(df) {
  groups <- rep(NA, nrow(df))
  groups[which(df$Popn_Center == "United Kingdom" | df$Popn_Center == "Italy" | df$Popn_Center == "Poland" | df$Popn_Center == "Ashkenazi")] <- "European"
  groups[which(df$Popn_Center == "Iran")] <- "Middle Eastern"
  groups[which(df$Popn_Center == "India")] <- "South Asian"
  groups[which(df$Popn_Center == "China")] <- "East Asian"
  groups[which(df$Popn_Center == "Nigeria" | df$Popn_Center == "Caribbean")] <- "African"
  df <- cbind(df, groups)
  return(df)
}

temp <- group_ethnicity(temp)
print(paste0("There are ", length(which(is.na(temp$groups))), " individuals without classifiable ethnicity, remove them."))
# remove those without classifiable ethnicity
temp <- temp[which(!is.na(temp$groups)), ]

smoke <- rep(NA, nrow(temp)) # 197577
smoke[which(temp$sp_smoking == 0| temp$tobacco_past == 4 | temp$tobacco_current == 0)] <- "never"
smoke[which(temp$sp_smoking == 1 | temp$tobacco_past != 4)] <- "previous"
smoke[which(temp$sp_smoking == 2 | temp$tobacco_current == 1)] <- "current"
smoke[which(temp$tobacco_current == 2)] <- "occasional"
temp <- cbind(temp, smoke)
print(paste0("There are ", length(which(is.na(temp$smoke)|is.na(temp$age)|is.na(temp$bmi))), " individuals without smoking, age, bmi data, removed."))
temp <- temp[which(!is.na(temp$smoke)), ]
temp <- temp[which(!is.na(temp$bmi)), ]
temp <- temp[which(!is.na(temp$age)), ]

print(paste0("There are ", length(which(is.na(temp$sex)|is.na(temp$genetic_sex))), " without sex data."))
print(paste0("There are ", length(which(temp$sex!=temp$genetic_sex)), " individuals with unmatching genetic sex and self-reported sex."))
print(paste0("In total, there are ", length(which(is.na(temp$sex)|is.na(temp$genetic_sex)|temp$sex!=temp$genetic_sex)), " individuals need to be excluded."))
temp <- temp[which(temp$sex==temp$genetic_sex&(!is.na(temp$sex)&!is.na(temp$genetic_sex))), ]

testo_binary <- rep(NA, nrow(temp))
testo_binary[which(temp$testo_rep == 2 | temp$testo_rep == 4)] <- 0 # too low, below DT
testo_binary[which(temp$testo_rep == 3 | temp$testo_rep == 5)] <- 1 # too high, but not reportable
testo_binary[which(temp$testo_rep == 1)] <- 1
temp <- cbind(temp, testo_binary)
print(paste0("There are ", length(which(is.na(temp$testo_binary))), " individuals without testosterone binary data."))


temp <- temp[which(!is.na(temp$testo_binary)), ]
print(paste0("Now we have ", nrow(temp), " individuals left."))


females <- temp[which(temp$sex == 0 & temp$genetic_sex == 0), ]
print(paste0("There are ", nrow(females), " females."))
males <- temp[which(temp$sex == 1 & temp$genetic_sex == 1), c("IID","age", "bmi", "smoke", "testo_binary", "testo_lev", "groups", "Popn_Center" , "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "PC11", "PC12", "PC13", "PC14", "PC15", "PC16", "batch_gene")]
print(paste0("There are ", nrow(males), " males."))
print(paste0("There are ", length(which(males$testo_binary ==1& is.na(males$testo_lev))), " with too-high testosterone level data."))
males <- males[which(!(males$testo_binary == 1 & is.na(males$testo_lev))), ]

print(paste0("There are ", length(which(females$pregnant==1|is.na(females$pregnant)|females$pregnant==2)), " pregnant females or NA, exclude them."))
females <- females[which(females$pregnant==0), ]

females_mp_status <- read.table("/proj/sens2017538/nobackup/yaqi_d/ESTRADIOL/females_mp_status.txt", header = TRUE, stringsAsFactors = FALSE, sep = "\t")
females <- merge(females, females_mp_status, by = "IID", all.x = TRUE)

using_HRT <- rep(0, times = nrow(females))
using_HRT[which(females$age_last_hrt == -3)] <- NA
using_HRT[which(females$age_last_hrt == -11)] <- 1
using_HRT[which(females$more_medication == 4 & females$age_last_hrt == females$age)] <- 1

print(paste0("There are ", length(which(using_HRT==1)), " females using HRT."))

females_hrt <- females[which(using_HRT==1), c("IID","age", "bmi", "smoke", "testo_binary", "testo_lev", "groups", "Popn_Center", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "batch_gene",
                                               "hysterectomy", "oophorectomy", "menopause")]

print(paste0("There are ", length(which(is.na(females_hrt$hysterectomy))), " without hysterectomy history data."))
print(paste0("There are ", length(which(is.na(females_hrt$oophorectomy))), " without oophorectomy history data."))
print(paste0("In total we need to exclude ", nrow(females_hrt)-length(which(!is.na(females_hrt$hysterectomy)&!is.na(females_hrt$oophorectomy))), " individuals."))
females_hrt <- females_hrt[which(!is.na(females_hrt$hysterectomy)&!is.na(females_hrt$oophorectomy)), ]
print(paste0("There are now ", nrow(females_hrt), " hrt-females in this stratum."))
# now we group the non-HRT users
print(paste0("There are ", length(which(is.na(using_HRT))), " without HRT data."))
non_hrt <- females[which(using_HRT==0),]
print(paste0("There are ", nrow(non_hrt), " non-HRT users."))
post_mp <- non_hrt[which(non_hrt$menopause == 1),]
print(paste0("There are ", nrow(post_mp), " postmenopausal females."))
print(paste0("In post_mp, there are ", length(which(is.na(post_mp$oophorectomy))), " without oophorectomy data."))
print(paste0("In post_mp, there are ", length(which(is.na(post_mp$hysterectomy))), " without hysterectomy data."))
#print(paste0("In post_mp, there are ", length(which(is.na(post_mp$age_menopause))), " without age of menopause data."))
print(paste0("Excluding ", nrow(post_mp)-length(which(!is.na(post_mp$oophorectomy)&!is.na(post_mp$hysterectomy))), " individuals."))
post_mp <- post_mp[which(!is.na(post_mp$oophorectomy)&!is.na(post_mp$hysterectomy)),]
print(paste0("End up with ", nrow(post_mp), " postmenopausal females."))

pre_mp <- non_hrt[which(non_hrt$menopause == 0),]
print(paste0("There are ", nrow(pre_mp), " premenopausal females."))
using_OC <- rep(0, times = nrow(pre_mp))
using_OC[which(pre_mp$age_last_oc == -3)] <- NA # prefer not to answer
using_OC[which(pre_mp$age_last_oc == -11)] <- 1
using_OC[which(pre_mp$more_medication == 5 & pre_mp$age_last_oc == pre_mp$age)] <- 1
pHighEst <- rep("Other", nrow(pre_mp))
# 1-5 menstrual phase, 22-28 and beyond late luteal/pre-menses phase - level Low
pHighEst[which(pre_mp$days_last_cycle < 6 | pre_mp$days_last_cycle >= 22 | pre_mp$menstruating == 1)] <- "Low"
# 6-9 Early follicular phase, 16-21 early luteal - level Medium
pHighEst[which((pre_mp$days_last_cycle >= 6 & pre_mp$days_last_cycle < 10) | (pre_mp$days_last_cycle > 15 & pre_mp$days_last_cycle < 22))] <- "Medium"
# 10-15 late follicular and ovulation - level High
pHighEst[which(pre_mp$days_last_cycle >= 10 & pre_mp$days_last_cycle <= 15)] <- "High"
# special cases - hysterectomy, OC
pHighEst[which(pre_mp$hysterectomy==1)]<-"Hysterectomy"
pHighEst[which(using_OC == 1)] <- "OC"
pre_mp <- cbind(pre_mp, pHighEst)
print(paste0("End up with ", nrow(pre_mp), " premenopausal females."))

peri_mp <- non_hrt[which(non_hrt$menopause == 2), ]
print(paste0("There are ", nrow(peri_mp), " perimenopausal"))
using_OC <- rep(0, times = nrow(peri_mp))
using_OC[which(peri_mp$age_last_oc == -3)] <- NA # prefer not to answer
using_OC[which(peri_mp$age_last_oc == -11)] <- 1
using_OC[which(peri_mp$more_medication == 5 & peri_mp$age_last_oc == peri_mp$age)] <- 1 # 38 NA, 605 yes (511 from age last oc -11), 21392 no
peri_mp <- cbind(peri_mp, using_OC)
print(paste0("In peri_mp, there are ", length(which(is.na(peri_mp$hysterectomy))), " without hysterectomy data."))
print(paste0("In peri_mp, there are ", length(which(is.na(peri_mp$using_OC))), " without OC data."))
print(paste0("In total need to exclude ", nrow(peri_mp)-length(which(!is.na(peri_mp$hysterectomy)&!is.na(peri_mp$using_OC))), " individuals."))
peri_mp <- peri_mp[which(!is.na(peri_mp$hysterectomy)), ]
peri_mp <- peri_mp[which(!is.na(peri_mp$using_OC)), ]
print(paste0("End up with ", nrow(peri_mp), " perimenopausal females."))


# add batch information and censoring to the below-LOD, rank transform the levels

batch <- rep(NA, times=nrow(males))
batch[which(males$batch_gene <0)] <- "BiLEVE"
batch[which(males$batch_gene >0)] <- "AXIOM"
males$batch_gene <- batch

males_covar_pheno <- males[which(males$groups=="European"), c("IID","testo_binary", "testo_lev","Popn_Center", "age", "bmi", "smoke", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "batch_gene")]
FID <- males_covar_pheno$IID
males_covar_pheno <- cbind(FID, males_covar_pheno)
males_covar_pheno$testo_lev[which(males_covar_pheno$testo_binary ==0)] <- min(males_covar_pheno$testo_lev, na.rm = TRUE)
library(RNOmni)
testo_lev_tf1 <- RankNorm(males_covar_pheno$testo_lev, ties.method = "average")
testo_lev_tf2 <- RankNorm(males_covar_pheno$testo_lev, ties.method = "max")
males_covar_pheno <- cbind(males_covar_pheno, testo_lev_tf1, testo_lev_tf2)
males_covar_pheno$Popn_Center[which(males_covar_pheno$Popn_Center == "United Kingdom")] <- "UK"
write.table(males_covar_pheno, file="/TESTOSTERONE/males_covar_pheno.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

# hrt
batch <- rep(NA, times=nrow(females_hrt))
batch[which(females_hrt$batch_gene <0)] <- "BiLEVE"
batch[which(females_hrt$batch_gene >0)] <- "AXIOM"
females_hrt$batch_gene <- batch

hrt_covar_pheno <- females_hrt[which(females_hrt$groups=="European"), c("IID","testo_binary", "testo_lev", "Popn_Center","age", "bmi", "smoke", "hysterectomy", "oophorectomy", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "batch_gene")]
FID <- hrt_covar_pheno$IID
hrt_covar_pheno <- cbind(FID, hrt_covar_pheno)
hrt_covar_pheno$testo_lev[which(hrt_covar_pheno$testo_binary ==0)] <- min(hrt_covar_pheno$testo_lev, na.rm = TRUE)
testo_lev_tf1 <- RankNorm(hrt_covar_pheno$testo_lev, ties.method = "average")
testo_lev_tf2 <- RankNorm(hrt_covar_pheno$testo_lev, ties.method = "max")
hrt_covar_pheno<- cbind(hrt_covar_pheno, testo_lev_tf1, testo_lev_tf2)
hrt_covar_pheno$Popn_Center[which(hrt_covar_pheno$Popn_Center == "United Kingdom")] <- "UK"
write.table(hrt_covar_pheno, file="/TESTOSTERONE/hrt_covar_pheno.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)


# premp
batch <- rep(NA, times=nrow(pre_mp))
batch[which(pre_mp$batch_gene <0)] <- "BiLEVE"
batch[which(pre_mp$batch_gene >0)] <- "AXIOM"
pre_mp$batch_gene <- batch

pre_covar_pheno <- pre_mp[which(pre_mp$groups=="European"), c("IID","testo_binary", "testo_lev","Popn_Center", "age", "bmi", "smoke", "pHighEst", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "batch_gene")] 
FID <- pre_covar_pheno$IID
pre_covar_pheno <- cbind(FID, pre_covar_pheno)
pre_covar_pheno$testo_lev[which(pre_covar_pheno$testo_binary ==0)] <- min(pre_covar_pheno$testo_lev, na.rm = TRUE)
pre_covar_pheno$Popn_Center[which(pre_covar_pheno$Popn_Center == "United Kingdom")] <- "UK"

testo_lev_tf1 <- RankNorm(pre_covar_pheno$testo_lev, ties.method = "average")
testo_lev_tf2 <- RankNorm(pre_covar_pheno$testo_lev, ties.method = "max")
pre_covar_pheno<- cbind(pre_covar_pheno, testo_lev_tf1, testo_lev_tf2)
write.table(pre_covar_pheno, file="/TESTOSTERONE/pre_covar_pheno.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)


# postmp
batch <- rep(NA, times=nrow(post_mp))
batch[which(post_mp$batch_gene <0)] <- "BiLEVE"
batch[which(post_mp$batch_gene >0)] <- "AXIOM"
post_mp$batch_gene <- batch

post_covar_pheno <- post_mp[which(post_mp$groups=="European"), c("IID","testo_binary", "testo_lev","Popn_Center", "age", "bmi", "smoke", "hysterectomy", "oophorectomy", "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "batch_gene")]
FID <- post_covar_pheno$IID
post_covar_pheno <- cbind(FID, post_covar_pheno)
post_covar_pheno$testo_lev[which(post_covar_pheno$testo_binary ==0)] <- min(post_covar_pheno$testo_lev, na.rm = TRUE)
post_covar_pheno$Popn_Center[which(post_covar_pheno$Popn_Center == "United Kingdom")] <- "UK"

testo_lev_tf1 <- RankNorm(post_covar_pheno$testo_lev, ties.method = "average")
testo_lev_tf2 <- RankNorm(post_covar_pheno$testo_lev, ties.method = "max")
post_covar_pheno<- cbind(post_covar_pheno, testo_lev_tf1, testo_lev_tf2)
write.table(post_covar_pheno, file="/TESTOSTERONE/post_covar_pheno.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)


batch <- rep(NA, times=nrow(peri_mp))
batch[which(peri_mp$batch_gene <0)] <- "BiLEVE"
batch[which(peri_mp$batch_gene >0)] <- "AXIOM"
peri_mp$batch_gene <- batch
peri_covar_pheno <- peri_mp[which(peri_mp$groups=="European"), c("IID","testo_binary", "testo_lev","Popn_Center", "age", "bmi", "smoke", "hysterectomy", "using_OC","PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10", "batch_gene")] 
FID <- peri_covar_pheno$IID
peri_covar_pheno <- cbind(FID, peri_covar_pheno)
peri_covar_pheno$testo_lev[which(peri_covar_pheno$testo_binary ==0)] <- min(peri_covar_pheno$testo_lev, na.rm = TRUE)
peri_covar_pheno$Popn_Center[which(peri_covar_pheno$Popn_Center == "United Kingdom")] <- "UK"

testo_lev_tf1 <- RankNorm(peri_covar_pheno$testo_lev, ties.method = "average")
testo_lev_tf2 <- RankNorm(peri_covar_pheno$testo_lev, ties.method = "max")
peri_covar_pheno<- cbind(peri_covar_pheno, testo_lev_tf1, testo_lev_tf2)
write.table(peri_covar_pheno, file="/TESTOSTERONE/peri_covar_pheno.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)


# the headerless files with FID, IID, missingness, sex
samples<-read.table(file="ukb41143_imp_chr22_v3_s487268.sample",header=TRUE)

hrt_headerless <- samples[samples$ID_2 %in% hrt_covar_pheno$IID,]
write.table(hrt_headerless, file="/TESTOSTERONE/hrt_headerless.tsv", sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

males_headerless <- samples[samples$ID_2 %in% males_covar_pheno$IID,]
write.table(males_headerless, file="/TESTOSTERONE/males_headerless.tsv", sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

premp_headerless <- samples[samples$ID_2 %in% pre_covar_pheno$IID,]
write.table(premp_headerless, file="/TESTOSTERONE/premp_headerless.tsv", sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

postmp_headerless <- samples[samples$ID_2 %in% post_covar_pheno$IID,]
write.table(postmp_headerless, file="/TESTOSTERONE/postmp_headerless.tsv", sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

# IID file with header FID, IID
hrt_ids <- hrt_covar_pheno[, c("FID","IID")]
write.table(hrt_ids, file="/TESTOSTERONE/hrt_ids.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

males_ids <- males_covar_pheno[, c("FID","IID")]
write.table(males_ids, file="/TESTOSTERONE/males_ids.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

premp_ids <- pre_covar_pheno[, c("FID","IID")]
write.table(premp_ids, file="/TESTOSTERONE/premp_ids.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

postmp_ids <- post_covar_pheno[, c("FID","IID")]
write.table(postmp_ids, file="/TESTOSTERONE/postmp_ids.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)

perimp_ids <- peri_covar_pheno[, c("FID","IID")]
write.table(perimp_ids, file="/TESTOSTERONE/perimp_ids.tsv", sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)