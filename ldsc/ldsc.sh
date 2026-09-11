# estradiol
# premenopausal
munge_sumstats.py \
  --sumstats premp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/premp_estradiol

ldsc.py \
  --h2 /LDSC/premp_estradiol.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/premp_estradiol

# perimenopausal
munge_sumstats.py \
  --sumstats perimp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/perimp_estradiol

ldsc.py \
  --h2 /LDSC/perimp_estradiol.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/perimp_estradiol

# postmenopausal
munge_sumstats.py \
  --sumstats postmp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/postmp_estradiol

ldsc.py \
  --h2 /LDSC/postmp_estradiol.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/postmp_estradiol

# hrt
munge_sumstats.py \
  --sumstats hrt_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/hrt_estradiol

ldsc.py \
  --h2 /LDSC/hrt_estradiol.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/hrt_estradiol

# testosterone
# premenopausal
munge_sumstats.py \
  --sumstats /TESTOSTERONE/premp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/premp_testosterone

ldsc.py \
  --h2 /LDSC/premp_testosterone.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/premp_testosterone

# perimenopausal
munge_sumstats.py \
  --sumstats /TESTOSTERONE/perimp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/perimp_testosterone

ldsc.py \
  --h2 /LDSC/perimp_testosterone.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/perimp_testosterone

# postmenopausal
munge_sumstats.py \
  --sumstats /TESTOSTERONE/postmp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/postmp_testosterone

ldsc.py \
  --h2 /LDSC/postmp_testosterone.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/postmp_testosterone

# hrt
munge_sumstats.py \
  --sumstats /TESTOSTERONE/hrt_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/hrt_testosterone

ldsc.py \
  --h2 /LDSC/hrt_testosterone.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/hrt_testosterone

# SHBG
# premenopausal
munge_sumstats.py \
  --sumstats /SHBG/premp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/premp_shbg

ldsc.py \
  --h2 /LDSC/premp_shbg.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/premp_shbg

# perimenopausal
munge_sumstats.py \
  --sumstats /SHBG/perimp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/perimp_shbg

ldsc.py \
  --h2 /LDSC/perimp_shbg.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/perimp_shbg

# postmenopausal
munge_sumstats.py \
  --sumstats /SHBG/postmp_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/postmp_shbg

ldsc.py \
  --h2 /LDSC/postmp_shbg.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/postmp_shbg

# hrt
munge_sumstats.py \
  --sumstats /SHBG/hrt_result.tsv \
  --merge-alleles /Summary_stats_noUKBB/w_hm3.snplist \
  --chunksize 500000 \
  --out /LDSC/hrt_shbg

ldsc.py \
  --h2 /LDSC/hrt_shbg.sumstats.gz \
  --ref-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --w-ld-chr /Summary_stats_noUKBB/eur_w_ld_chr/ \
  --out /LDSC/hrt_shbg

