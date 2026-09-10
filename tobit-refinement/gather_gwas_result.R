# read the GWAS result textfiles to RData

postmp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("postmp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  postmp_result <- rbind(postmp_result, current_result)
}

postmp_result$CHR[postmp_result$CHR == "X"] <- 23

postmp_result$CHR <- as.numeric(postmp_result$CHR)
postmp_result$POS <- as.numeric(postmp_result$POS)

save(postmp_result, file = "postmp_gwas.RData")

perimp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("perimp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  perimp_result <- rbind(perimp_result, current_result)
}

perimp_result$CHR[perimp_result$CHR == "X"] <- 23

perimp_result$CHR <- as.numeric(perimp_result$CHR)
perimp_result$POS <- as.numeric(perimp_result$POS)

save(perimp_result, file = "perimp_gwas.RData")

premp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("premp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  premp_result <- rbind(premp_result, current_result)
}

premp_result$CHR[premp_result$CHR == "X"] <- 23

premp_result$CHR <- as.numeric(premp_result$CHR)
premp_result$POS <- as.numeric(premp_result$POS)

save(premp_result, file = "premp_gwas.RData")

hrt_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("hrt_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  hrt_result <- rbind(hrt_result, current_result)
}

hrt_result$CHR[hrt_result$CHR == "X"] <- 23

hrt_result$CHR <- as.numeric(hrt_result$CHR)
hrt_result$POS <- as.numeric(hrt_result$POS)

save(hrt_result, file = "hrt_gwas.RData")

######

postmp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/TESTOSTERONE/postmp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  postmp_result <- rbind(postmp_result, current_result)
}

postmp_result$CHR[postmp_result$CHR == "X"] <- 23

postmp_result$CHR <- as.numeric(postmp_result$CHR)
postmp_result$POS <- as.numeric(postmp_result$POS)

save(postmp_result, file = "/TESTOSTERONE/postmp_gwas.RData")

perimp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/TESTOSTERONE/perimp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  perimp_result <- rbind(perimp_result, current_result)
}

perimp_result$CHR[perimp_result$CHR == "X"] <- 23

perimp_result$CHR <- as.numeric(perimp_result$CHR)
perimp_result$POS <- as.numeric(perimp_result$POS)

save(perimp_result, file = "/TESTOSTERONE/perimp_gwas.RData")

premp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/TESTOSTERONE/premp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  premp_result <- rbind(premp_result, current_result)
}

premp_result$CHR[premp_result$CHR == "X"] <- 23

premp_result$CHR <- as.numeric(premp_result$CHR)
premp_result$POS <- as.numeric(premp_result$POS)

save(premp_result, file = "/TESTOSTERONE/premp_gwas.RData")

hrt_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/TESTOSTERONE/hrt_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  hrt_result <- rbind(hrt_result, current_result)
}

hrt_result$CHR[hrt_result$CHR == "X"] <- 23

hrt_result$CHR <- as.numeric(hrt_result$CHR)
hrt_result$POS <- as.numeric(hrt_result$POS)

save(hrt_result, file = "/TESTOSTERONE/hrt_gwas.RData")

######

postmp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/SHBG/postmp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  postmp_result <- rbind(postmp_result, current_result)
}

postmp_result$CHR[postmp_result$CHR == "X"] <- 23

postmp_result$CHR <- as.numeric(postmp_result$CHR)
postmp_result$POS <- as.numeric(postmp_result$POS)

save(postmp_result, file = "/SHBG/postmp_gwas.RData")

perimp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/SHBG/perimp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  perimp_result <- rbind(perimp_result, current_result)
}

perimp_result$CHR[perimp_result$CHR == "X"] <- 23

perimp_result$CHR <- as.numeric(perimp_result$CHR)
perimp_result$POS <- as.numeric(perimp_result$POS)

save(perimp_result, file = "/SHBG/perimp_gwas.RData")

premp_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/SHBG/premp_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  premp_result <- rbind(premp_result, current_result)
}

premp_result$CHR[premp_result$CHR == "X"] <- 23

premp_result$CHR <- as.numeric(premp_result$CHR)
premp_result$POS <- as.numeric(premp_result$POS)

save(premp_result, file = "/SHBG/premp_gwas.RData")

hrt_result <- data.frame()
for (chr in c(1:22, "X")) {
  current_path <- paste0("/SHBG/hrt_chr", chr, ".txt")
  current_result <- read.table(current_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  hrt_result <- rbind(hrt_result, current_result)
}

hrt_result$CHR[hrt_result$CHR == "X"] <- 23

hrt_result$CHR <- as.numeric(hrt_result$CHR)
hrt_result$POS <- as.numeric(hrt_result$POS)

save(hrt_result, file = "/SHBG/hrt_gwas.RData")

