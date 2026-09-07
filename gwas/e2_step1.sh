# SAIGE step 1 for estradiol
container="saige_1.4.2.sif"
# postmenopausal
merged_plink="merged_postmps_ld"
pheno_covar="post_covar_pheno.tsv"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,had_hysterectomy,had_oophorectomy,age_menopause,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "postmp_null_model"

# perimenopausal
merged_plink="merged_perimps_ld"
pheno_covar="peri_covar_pheno.tsv"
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
  --outputPrefix "perimp_null_model"

# premenopausal
merged_plink="merged_premps_ld"
pheno_covar="pre_covar_pheno.tsv"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "premp_null_model"

# hrt
merged_plink="merged_hrts_ld"
pheno_covar="hrt_covar_pheno.tsv"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol est_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,had_hysterectomy,had_oophorectomy,age_started_hrt,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "hrt_null_model"