# linear
# postmenopausal
# autosomes
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile SHBG/postmp_null_model_linear.rda \
  --varianceRatioFile SHBG/postmp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile SHBG/postmp_chr${chr}_linear.txt \
  --LOCO TRUE

# X-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --sampleFile SHBG/chrX_sampleids.txt \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom X \
  --GMMATmodelFile "SHBG/postmp_null_model_linear.rda" \
  --varianceRatioFile "SHBG/postmp_null_model_linear.varianceRatio.txt" \
  --SAIGEOutputFile "SHBG/postmp_chrX_linear.txt" \
  --LOCO FALSE

# perimenopausal
# autosome
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile SHBG/perimp_null_model_linear.rda \
  --varianceRatioFile SHBG/perimp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile SHBG/perimp_chr${chr}.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile  SHBG/chrX_sampleids.txt \
  --GMMATmodelFile SHBG/perimp_null_model_linear.rda \
  --varianceRatioFile SHBG/perimp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile SHBG/perimp_chrX.txt

# premenopausal
# autosomes
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3/ukb41143.fam \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile SHBG/premp_null_model_linear.rda \
  --varianceRatioFile SHBG/premp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile SHBG/premp_chr${chr}.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile  SHBG/chrX_sampleids.txt \
  --GMMATmodelFile SHBG/premp_null_model_linear.rda \
  --varianceRatioFile SHBG/premp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile SHBG/premp_chrX.txt

# HRT
# autosome
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
singularity run $container step2_SPAtests.R \
  --bedFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.bed \
  --bimFile /UKBB_IMP_DOSAGE_V3_bim_bed/chr${chr}.dedup.bim \
  --famFile /UKBB_IMP_DOSAGE_V3_bim_bed/ukb41143.fam \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom ${chr} \
  --GMMATmodelFile SHBG/hrt_null_model.rda \
  --varianceRatioFile SHBG/hrt_null_model.varianceRatio.txt \
  --SAIGEOutputFile SHBG/hrt_chr${chr}.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile  SHBG/chrX_sampleids.txt \
  --GMMATmodelFile SHBG/hrt_null_model.rda \
  --varianceRatioFile SHBG/hrt_null_model.varianceRatio.txt \
  --SAIGEOutputFile SHBG/hrt_chrX.txt
