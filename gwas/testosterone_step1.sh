# postmenopausal (postmp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="TESTOSTERONE/merged_postmps_ld"
pheno_covar="TESTOSTERONE/post_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol testo_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix TESTOSTERONE/postmp_null_model_linear

# perimenopausal (perimp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="TESTOSTERONE/merged_perimps_ld"
pheno_covar="TESTOSTERONE/peri_covar_pheno.tsv"
singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol testo_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,using_OC,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,using_OC,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "TESTOSTERONE/perimp_null_model_linear"

# premenopausal (premp_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="TESTOSTERONE/merged_premps_ld"
pheno_covar="TESTOSTERONE/pre_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol testo_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,pHighEst,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,pHighEst,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "TESTOSTERONE/premp_null_model_linear"

# hrt (hrt_step1_linear.sh)
container="saige_1.4.2.sif"
merged_plink="TESTOSTERONE/merged_hrts_ld"
pheno_covar="TESTOSTERONE/hrt_covar_pheno.tsv"

singularity run $container step1_fitNULLGLMM.R \
  --plinkFile $merged_plink \
  --phenoFile $pheno_covar \
  --phenoCol testo_lev_tf1 \
  --sampleIDColinphenoFile IID \
  --covarColList age,bmi,smoke,hysterectomy,oophorectomy,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10,batch_gene,Popn_Center \
  --qCovarColList smoke,hysterectomy,oophorectomy,batch_gene,Popn_Center \
  --traitType quantitative \
  --invNormalize FALSE \
  --minMAFforGRM 0.01 \
  --LOCO TRUE \
  --nThreads 16 \
  --outputPrefix "TESTOSTERONE/hrt_null_model"
