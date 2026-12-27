# all are converted to slurm scripts
# SAIGE step 1 for estradiol (linear)

# postmenopausal (postmp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_postmps_ld"
pheno_covar="ESTRADIOL/post_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix postmp_null_model_linear

# perimenopausal (perimp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_perimps_ld"
pheno_covar="ESTRADIOL/peri_covar_pheno.tsv"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,using_OC,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "perimp_null_model_linear"

# premenopausal (premp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_premps_ld"
pheno_covar="ESTRADIOL/pre_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,pHighEst,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "premp_null_model_linear"

# hrt (hrt_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_hrts_ld"
pheno_covar="ESTRADIOL/hrt_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "hrt_null_model"

# logistic
# postmenopausal
merged_plink="ESTRADIOL/merged_postmps_ld"
pheno_covar="ESTRADIOL/post_covar_pheno.tsv"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_binary \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType binary \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix ${workdir}/postmp_null_model_logistic

# perimenopausal (perimp_e_1_log.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_perimps_ld"
pheno_covar="ESTRADIOL/peri_covar_pheno.tsv"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_binary \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,using_OC,batch_gene,Popn_Center \
  --traitType binary \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix ${workdir}/perimp_null_model_logistic

# premenopausal (premp_e_1_log.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_premps_ld"
pheno_covar="ESTRADIOL/pre_covar_pheno.tsv"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_binary \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,pHighEst,batch_gene,Popn_Center \
  --traitType binary \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix ${workdir}/premp_null_model_logistic

# hrt (hrt_e_1_log.sh)
container="saige_1.4.2.sif"
merged_plink="ESTRADIOL/merged_hrts_ld"
pheno_covar="ESTRADIOL/hrt_covar_pheno.tsv"
workdir="ESTRADIOL/SAIGE/REVISION_NOV30"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_binary \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType binary \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix ${workdir}/hrt_null_model_logistic


