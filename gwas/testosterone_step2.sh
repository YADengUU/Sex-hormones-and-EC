# SAIGE step 2 for testosterone
# ${SLURM_ARRAY_TASK_ID} refers to the chromosome number being tested, as the jobs were submit with slurm array

container="saige_1.4.2.sif"
# postmenopausal
# autosomes
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.fam \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile /TESTOSTERONE/postmp_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/postmp_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/postmp_chr${chr}.txt \
  --LOCO TRUE

# x chromosome
headerless="/UKBB_IMP_BGEN/ukb41143_imp_chrX_v3_s486617.sample"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile $headerless \
  --GMMATmodelFile /TESTOSTERONE/postmp_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/postmp_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/postmp_chrX.txt

# perimenopausal
# autosomes
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.fam \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile /TESTOSTERONE/perimp_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/perimp_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/perimp_chr${chr}.txt \
  --LOCO TRUE

# x chromosome
headerless="/UKBB_IMP_BGEN/ukb41143_imp_chrX_v3_s486617.sample"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile $headerless \
  --GMMATmodelFile /TESTOSTERONE/perimp_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/perimp_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/perimp_chrX.txt

# premenopausal
# autosomes
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.fam \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile /TESTOSTERONE/premp_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/premp_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/premp_chr${chr}.txt \
  --LOCO TRUE

# x chromosome
headerless="/UKBB_IMP_BGEN/ukb41143_imp_chrX_v3_s486617.sample"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile $headerless \
  --GMMATmodelFile /TESTOSTERONE/premp_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/premp_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/premp_chrX.txt

# hrt
# autosomes
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.fam \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile /TESTOSTERONE/hrt_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/hrt_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/hrt_chr${chr}.txt \
  --LOCO TRUE

# x chromosome
headerless="/UKBB_IMP_BGEN/ukb41143_imp_chrX_v3_s486617.sample"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile $headerless \
  --GMMATmodelFile /TESTOSTERONE/hrt_null_model.rda \
  --varianceRatioFile /TESTOSTERONE/hrt_null_model.varianceRatio.txt \
  --SAIGEOutputFile /TESTOSTERONE/hrt_chrX.txt

