module load bioinfo-tools
module load plink2

BFILE_PATH="/UKBB_geno/UKBB_geno_hard/UKBB_hard_plink_nosex/hardcalls_merged_nosex"
PRUNE_PATH="/LD_prune/plink2.prune.in"

plink2 --bfile $BFILE_PATH --keep hrt_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_hrts_ld
plink2 --bfile $BFILE_PATH --keep premp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_premps_ld
plink2 --bfile $BFILE_PATH --keep postmp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_postmps_ld
plink2 --bfile $BFILE_PATH --keep perimp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_perimps_ld

plink2 --bfile $BFILE_PATH --keep /TESTOSTERONE/hrt_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_hrts_ld
plink2 --bfile $BFILE_PATH --keep /TESTOSTERONE/premp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_premps_ld
plink2 --bfile $BFILE_PATH --keep /TESTOSTERONE/postmp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_postmps_ld
plink2 --bfile $BFILE_PATH --keep /TESTOSTERONE/perimp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_perimps_ld

plink2 --bfile $BFILE_PATH --keep /SHBG/hrt_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_hrts_ld
plink2 --bfile $BFILE_PATH --keep /SHBG/premp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_premps_ld
plink2 --bfile $BFILE_PATH --keep /SHBG/postmp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_postmps_ld
plink2 --bfile $BFILE_PATH --keep /SHBG/perimp_ids.tsv --extract $PRUNE_PATH --maf 0.01 --make-bed --out merged_perimps_ld

