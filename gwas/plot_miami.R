gwas_postmp <- data.frame()
for (chr in c(1:22, "X")) {
  if (chr=="X"){
    current_result <- read.table("ESTRADIOL/SAIGE/REVISION_NOV30/postmp_chrX_logistic.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }else{
    current_path <- paste0("ESTRADIOL/SAIGE/REVISION_NOV30/postmp_chr", chr, "_logistic.txt")
    current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }
  gwas_postmp <- rbind(gwas_postmp, current_result)
}
postmp_linear <- gwas_postmp
rm(gwas_postmp)
save(postmp_logistic, file = "ESTRADIOL/SAIGE/REVISION_NOV30/postmp_gwas_logistic.RData")


gwas_perimp <- data.frame()
for (chr in c(1:22, "X")) {
  if (chr=="X"){
    current_result <- read.table("ESTRADIOL/SAIGE/REVISION_NOV30/perimp_chrX_logistic.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }else{
    current_path <- paste0("ESTRADIOL/SAIGE/REVISION_NOV30/perimp_chr", chr, "_logistic.txt")
    current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }
  gwas_perimp <- rbind(gwas_perimp, current_result)
}
perimp_logistic <- gwas_perimp
rm(gwas_perimp)
save(perimp_logistic, file = "ESTRADIOL/SAIGE/REVISION_NOV30/perimp_gwas_logistic.RData")

gwas_premp <- data.frame()
for (chr in c(1:22, "X")) {
  if (chr=="X"){
    current_result <- read.table("ESTRADIOL/SAIGE/REVISION_NOV30/premp_chrX_logistic.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }else{
    current_path <- paste0("ESTRADIOL/SAIGE/REVISION_NOV30/premp_chr", chr, "_logistic.txt")
    current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }
  gwas_premp <- rbind(gwas_premp, current_result)
}
premp_logistic <- gwas_premp
rm(gwas_premp)
save(premp_logistic, file = "ESTRADIOL/SAIGE/REVISION_NOV30/premp_gwas_logistic.RData")

gwas_hrt <- data.frame()
for (chr in c(1:22, "X")) {
  if (chr=="X"){
    current_result <- read.table("ESTRADIOL/SAIGE/REVISION_NOV30/hrt_chrX_logistic.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }else{
    current_path <- paste0("ESTRADIOL/SAIGE/REVISION_NOV30/hrt_chr", chr, "_logistic.txt")
    current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  }
  gwas_hrt <- rbind(gwas_hrt, current_result)
}
hrt_logistic<-gwas_hrt
save(hrt_logistic, file = "ESTRADIOL/SAIGE/REVISION_NOV30/hrt_gwas_logistic.RData")

# moved to pelle
load("hrt_gwas_logistic.RData")
load("perimp_gwas_logistic.RData")
load("premp_gwas_logistic.RData")
load("postmp_gwas_logistic.RData")
load("hrt_gwas.RData")
hrt_linear<-hrt_result
rm(hrt_result)
load("perimp_gwas.RData")
perimp_linear<-perimp_result
rm(perimp_result)
load("premp_gwas.RData")
premp_linear<-premp_result
rm(premp_result)
load("postmp_gwas.RData")
postmp_linear<-postmp_result
rm(postmp_result)

hrt_logistic$CHR[hrt_logistic$CHR == "X"] <- 23
hrt_logistic$CHR <- as.numeric(hrt_logistic$CHR)
hrt_logistic$POS <- as.numeric(hrt_logistic$POS)


perimp_logistic$CHR[perimp_logistic$CHR == "X"] <- 23
perimp_logistic$CHR <- as.numeric(perimp_logistic$CHR)
perimp_logistic$POS <- as.numeric(perimp_logistic$POS)

premp_logistic$CHR[premp_logistic$CHR == "X"] <- 23
premp_logistic$CHR <- as.numeric(premp_logistic$CHR)
premp_logistic$POS <- as.numeric(premp_logistic$POS)

postmp_logistic$CHR[postmp_logistic$CHR == "X"] <- 23
postmp_logistic$CHR <- as.numeric(postmp_logistic$CHR)
postmp_logistic$POS <- as.numeric(postmp_logistic$POS)

library(gap)
library(qqman)
tiff(file="miami_post_e.tiff",width=180, height=110, units="mm", res=300)
par(mfrow=c(2,1))
par(mar=c(1,5,3,3))
manhattan(postmp_linear, ylim = c(0,10),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#48CCBC", "#A9E4D4"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2)
par(mar=c(3,5,1,3))
manhattan(postmp_logistic, ylim = c(10,0),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#F18121", "#fcb978"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2, xlab="",xaxt="n")
dev.off()

tiff(file="miami_peri_e.tiff",width=180, height=110, units="mm", res=300)
par(mfrow=c(2,1))
par(mar=c(1,5,3,3))
manhattan(perimp_linear, ylim = c(0,12),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#48CCBC", "#A9E4D4"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2)
par(mar=c(3,5,1,3))
manhattan(perimp_logistic, ylim = c(12,0),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#F18121", "#fcb978"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2, xlab="",xaxt="n")
dev.off()

tiff(file="miami_pre_e.tiff",width=180, height=110, units="mm", res=300)
par(mfrow=c(2,1))
par(mar=c(1,5,3,3))
manhattan(premp_linear, ylim = c(0,10),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#48CCBC", "#A9E4D4"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2)
par(mar=c(3,5,1,3))
manhattan(premp_logistic, ylim = c(10,0),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#F18121", "#fcb978"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2, xlab="",xaxt="n")
dev.off()

tiff(file="miami_hrt_e.tiff",width=180, height=110, units="mm", res=300)
par(mfrow=c(2,1))
par(mar=c(1,5,3,3))
manhattan(hrt_linear, ylim = c(0,35),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#48CCBC", "#A9E4D4"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2)
par(mar=c(3,5,1,3))
manhattan(hrt_logistic, ylim = c(35,0),chr = "CHR", bp = "POS", p = "p.value", snp = "MarkerID", col = c("#F18121", "#fcb978"),cex=0.3,cex.axis=0.46,cex.lab=0.8,las=2, xlab="",xaxt="n")
dev.off()

# extract the corresponding P-values

gwas_e <- list(
  post = postmp_linear,
  peri = perimp_linear,
  pre  = premp_linear,
  hrt  = hrt_linear
)


# Column names
lapply(gwas_e, names)

# Inspect the first few rows
head(gwas_e$post)

library(data.table)

targets <- fread("S2_GWAS_P_targets.csv")

extract_gwas_p <- function(gwas, target) {

  required <- c("MarkerID", "CHR", "POS",
                "Allele1", "Allele2", "p.value")

  stopifnot(all(required %in% names(gwas)))

  gwas <- as.data.table(gwas)

  # Extract only variants required for Table S2
  hits <- gwas[
    MarkerID %in% target$SNP,
    ..required
  ]

  # Standardise chromosome notation, e.g. 01 -> 1
  norm_chr <- function(x) {
    x <- sub("^chr", "", as.character(x), ignore.case = TRUE)
    sub("^0+", "", x)
  }

  hits[, CHR := norm_chr(CHR)]

  # Retain exact Table S2 ordering
  result <- copy(target)
  result[, P_GWAS := NA_real_]
  result[, match_status := "Not found"]

  for (i in seq_len(nrow(result))) {

    idx <- which(
      hits$MarkerID == result$SNP[i] &
      hits$CHR == norm_chr(result$CHR[i]) &
      hits$POS == result$POS[i] &
      (hits$Allele1 == result$EA[i] |
       hits$Allele2 == result$EA[i])
    )

    if (length(idx) == 1L) {

      result$P_GWAS[i] <- hits$p.value[idx]
      result$match_status[i] <- "Matched"

    } else if (length(idx) > 1L) {

      result$match_status[i] <- "Multiple matches"
    }
  }

  result
}

target_e <- targets[hormone == "estradiol"]

P_e <- data.table(
  SNP       = target_e$SNP,
  excel_row = target_e$excel_row
)

audit_e <- list()

for (s in names(gwas_e)) {

  tmp <- extract_gwas_p(gwas_e[[s]], target_e)

  P_e[, (s) := tmp$P_GWAS]

  tmp[, stratum := s]

  audit_e[[s]] <- tmp
}

print(P_e)

audit_e <- rbindlist(audit_e)

# Check matching success
audit_e[, .N, by = .(stratum, match_status)]

# Inspect any unmatched variants
audit_e[match_status != "Matched"]

dir.create("S2_GWAS_P", showWarnings = FALSE)

for (s in names(gwas_e)) {

  writeLines(
    format(P_e[[s]], scientific = TRUE, digits = 15, trim = TRUE),
    con = file.path(
      "S2_GWAS_P",
      paste0("estradiol_", s, "_P.txt")
    )
  )
}

# Also retain a complete reference table and matching audit
fwrite(P_e, "S2_GWAS_P/estradiol_all_P.csv")
fwrite(audit_e, "S2_GWAS_P/estradiol_matching_audit.csv")

extract_hormone_p <- function(gwas_list, hormone_name) {

  target <- targets[hormone == hormone_name]

  result <- target[, .(SNP, excel_row)]
  audit <- list()

  for (s in names(gwas_list)) {

    tmp <- extract_gwas_p(gwas_list[[s]], target)

    result[, (s) := tmp$P_GWAS]

    tmp[, stratum := s]
    audit[[s]] <- tmp
  }

  audit <- rbindlist(audit)

  print(audit[, .N, by = .(stratum, match_status)])

  fwrite(
    result,
    paste0("S2_", hormone_name, "_GWAS_P.csv")
  )

  fwrite(
    audit,
    paste0("S2_", hormone_name, "_matching_audit.csv")
  )

  return(result)
}

gwas_e <- list(
  post = postmp_linear,
  peri = perimp_linear,
  pre  = premp_linear,
  hrt  = hrt_linear
)