# postmenopausal (postmp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="SHBG/merged_postmps_ld"
pheno_covar="SHBG/post_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol shbg_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix SHBG/postmp_null_model_linear

# perimenopausal (perimp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="SHBG/merged_perimps_ld"
pheno_covar="SHBG/peri_covar_pheno.tsv"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol shbg_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,using_OC,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "SHBG/perimp_null_model_linear"

# premenopausal (premp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="SHBG/merged_premps_ld"
pheno_covar="SHBG/pre_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol shbg_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,pHighEst,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "SHBG/premp_null_model_linear"

# hrt (hrt_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="SHBG/merged_hrts_ld"
pheno_covar="SHBG/hrt_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol shbg_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "SHBG/hrt_null_model"
