# SAIGE step 2 for estradiol
# ${SLURM_ARRAY_TASK_ID} refers to the chromosome number being tested, as the jobs were submit with slurm array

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
  --GMMATmodelFile postmp_null_model_linear.rda \
  --varianceRatioFile postmp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile postmp_chr${chr}_linear.txt \
  --LOCO TRUE

# X-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --sampleFile chrX_sampleids.txt \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom X \
  --GMMATmodelFile "postmp_null_model_linear.rda" \
  --varianceRatioFile "postmp_null_model_linear.varianceRatio.txt" \
  --SAIGEOutputFile "postmp_chrX_linear.txt" \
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
  --GMMATmodelFile perimp_null_model_linear.rda \
  --varianceRatioFile perimp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile perimp_chr${chr}.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile  chrX_sampleids.txt \
  --GMMATmodelFile perimp_null_model_linear.rda \
  --varianceRatioFile perimp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile perimp_chrX.txt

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
  --GMMATmodelFile premp_null_model_linear.rda \
  --varianceRatioFile premp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile premp_chr${chr}.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile  chrX_sampleids.txt \
  --GMMATmodelFile premp_null_model_linear.rda \
  --varianceRatioFile premp_null_model_linear.varianceRatio.txt \
  --SAIGEOutputFile premp_chrX.txt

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
  --GMMATmodelFile hrt_null_model.rda \
  --varianceRatioFile hrt_null_model.varianceRatio.txt \
  --SAIGEOutputFile hrt_chr${chr}.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --minMAF 0.01 \
  --chrom X \
  --AlleleOrder ref-first \
  --sampleFile  chrX_sampleids.txt \
  --GMMATmodelFile hrt_null_model.rda \
  --varianceRatioFile hrt_null_model.varianceRatio.txt \
  --SAIGEOutputFile hrt_chrX.txt

# logistic
# postmenopausal
# autosomes
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
chr_bgen=$(printf "%02d" "$chr")
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen.bgi \
  --sampleFile "${workdir}/autosome_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom "${chr_bgen}" \
  --GMMATmodelFile ${workdir}/postmp_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/postmp_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/postmp_chr${chr}_logistic.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --sampleFile "${workdir}/chrX_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom X \
  --GMMATmodelFile ${workdir}/postmp_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/postmp_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/postmp_chrX_logistic.txt \
  --LOCO FALSE

# perimenopausal
# autosomes
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
chr_bgen=$(printf "%02d" "$chr")
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen.bgi \
  --sampleFile "${workdir}/autosome_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom "${chr_bgen}" \
  --GMMATmodelFile ${workdir}/perimp_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/perimp_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/perimp_chr${chr}_logistic.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --sampleFile "${workdir}/chrX_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom X \
  --GMMATmodelFile ${workdir}/perimp_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/perimp_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/perimp_chrX_logistic.txt \
  --LOCO FALSE

# premenopausal
# autosomes
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
chr_bgen=$(printf "%02d" "$chr")
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"
singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen.bgi \
  --sampleFile "${workdir}/autosome_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom "${chr_bgen}" \
  --GMMATmodelFile ${workdir}/premp_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/premp_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/premp_chr${chr}_logistic.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --sampleFile "${workdir}/chrX_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom X \
  --GMMATmodelFile ${workdir}/premp_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/premp_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/premp_chrX_logistic.txt \
  --LOCO FALSE

# HRT
# autosome
container="saige_1.4.2.sif"
chr=${SLURM_ARRAY_TASK_ID}
chr_bgen=$(printf "%02d" "$chr")
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chr${chr}_v3.bgen.bgi \
  --sampleFile "${workdir}/autosome_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom "${chr_bgen}" \
  --GMMATmodelFile ${workdir}/hrt_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/hrt_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/hrt_chr${chr}_logistic.txt \
  --LOCO TRUE

# x-chrom
container="saige_1.4.2.sif"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step2_SPAtests.R \
  --bgenFile /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen \
  --bgenFileIndex /UKBB_IMP_BGEN/ukb_imp_chrX_v3.bgen.bgi \
  --sampleFile "${workdir}/chrX_sampleids.txt" \
  --AlleleOrder ref-first \
  --minMAF 0.01 \
  --chrom X \
  --GMMATmodelFile ${workdir}/hrt_null_model_logistic.rda \
  --varianceRatioFile ${workdir}/hrt_null_model_logistic.varianceRatio.txt \
  --SAIGEOutputFile ${workdir}/hrt_chrX_logistic.txt \
  --LOCO FALSE