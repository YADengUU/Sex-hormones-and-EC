for chr in {1..22}; do plink2 \
  --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.bed \
  --fam /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chr$chr.dedup.bim \
  --clump for_2nd_clump_chr${chr}.txt \
  --clump-r2 0.01 \
  --clump-kb 1000 \
  --clump-p1 1 \
  --clump-p2 1 \
  --clump-id-field snp_id \
  --clump-p-field P \
  --clump-a1-field Tested_Allele \
  --out secondary_clump_chr${chr} \

wait
done

plink2 --bed /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.bed --fam /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.chrX.fam --bim /UKBB_IMP_DOSAGE_V3_bim_bed/chrX.dedup.bim --clump for_2nd_clump_chrX.txt --clump-r2 0.01 --clump-kb 1000 --clump-p1 1 --clump-p2 1 --clump-id-field snp_id --clump-p-field P --clump-a1-field Tested_Allele --out secondary_clump_chrX