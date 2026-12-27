# clumping with large window (5000kb), and stringent r^2 (0.0001)

module load bioinfo-tools plink2

# estradiol

for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump postmp_chr${chr}_linear.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out postmp_chr${chr} \

wait
done

for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump perimp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out perimp_chr${chr} \

wait
done

for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump premp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out premp_chr${chr} \

wait
done

for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump hrt_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out hrt_chr${chr} \

wait
done

# testosterone
# postmenopausal
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /TESTOSTERONE/postmp_chr${chr}_linear.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /TESTOSTERONE/postmp_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /TESTOSTERONE/postmp_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /TESTOSTERONE/postmp_chrX

# perimenopausal
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /TESTOSTERONE/perimp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /TESTOSTERONE/perimp_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /TESTOSTERONE/perimp_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /TESTOSTERONE/perimp_chrX

# premenopausal
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /TESTOSTERONE/premp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /TESTOSTERONE/premp_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /TESTOSTERONE/premp_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /TESTOSTERONE/premp_chrX

# hrt
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /TESTOSTERONE/hrt_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /TESTOSTERONE/hrt_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /TESTOSTERONE/hrt_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /TESTOSTERONE/hrt_chrX

# SHBG
# postmenopausal
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /SHBG/postmp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /SHBG/postmp_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /SHBG/postmp_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /SHBG/postmp_chrX

# perimenopausal
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /SHBG/perimp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /SHBG/perimp_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /SHBG/perimp_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /SHBG/perimp_chrX

# premenopausal
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /SHBG/premp_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /SHBG/premp_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /SHBG/premp_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /SHBG/premp_chrX

# hrt
for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump /SHBG/hrt_chr${chr}.txt \
  --clump-r2 0.0001 \
  --clump-kb 5000 \
  --clump-p1 5e-8 \
  --clump-p2 1e-4 \
  --clump-id-field MarkerID \
  --clump-p-field p.value \
  --clump-a1-field Allele2 \
  --out /SHBG/hrt_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump /SHBG/hrt_chrX --clump-r2 0.0001 --clump-kb 5000 --clump-p1 5e-8 --clump-p2 1e-4 --clump-id-field MarkerID --clump-p-field p.value --clump-a1-field Allele2 --out /SHBG/hrt_chrX

