#!/usr/bin/env Rscript
# Step 20: Extract the original ten oestradiol discovery variants from
# postmenopausal binary GWAS. No MR, allele flipping or GWAS re-estimation.
# Requires data.table and awk (standard on macOS).
local({
  suppressPackageStartupMessages(library(data.table))
  INPUT <- '../Full_summary/postmp_estradiol_logistics.tsv'
  OUTPUT <- file.path(dirname(INPUT), '20_postmp_estradiol_logistics_original_leads.csv')
  leads <- data.table(
    rs_id_key = c('rs12432278','rs118109109','rs758982947','rs58400555',
                  'rs75770066','rs1647104','rs16991615','rs11031005',
                  'rs1799941','rs45446698'),
    original_discovery_stratum = rep(c('post','peri','pre','hrt'), c(2,5,2,1))
  )
  required <- c('chromosome','base_pair_location','effect_allele','other_allele',
                'beta','standard_error','effect_allele_frequency','p_value','rs_id','n')
  if (!file.exists(INPUT)) stop('Input not found: ', INPUT)
  if (!nzchar(Sys.which('awk'))) stop('awk not found on PATH')
  header <- names(fread(INPUT, nrows=0L, sep='\t', check.names=FALSE))
  if (!all(required %in% header) || anyDuplicated(header))
    stop('Unexpected header: ', paste(header, collapse=', '))
  # Stream through the full file without loading its entire contents into R.
  prog <- paste0(
    'BEGIN { FS="\\t"; n=split("', paste(leads$rs_id_key, collapse=" "),
    '", ids, " "); for(i=1;i<=n;i++) wanted[ids[i]]=1 } ',
    'NR==1 { for(i=1;i<=NF;i++) if($i=="rs_id") idx=i; ',
    'if(!idx) exit 2; print; next } ',
    '(tolower($idx) in wanted) { print }'
  )
  cmd <- paste(shQuote(Sys.which('awk')), shQuote(prog), shQuote(INPUT))
  d <- fread(cmd=cmd, sep='\t', check.names=FALSE,
             colClasses=list(character=c('rs_id','effect_allele','other_allele','chromosome')))
  if (!all(required %in% names(d))) stop('Unexpected extracted header')
  d <- d[, ..required]
  d[, rs_id_key := tolower(trimws(rs_id))]
  if (any(!d$rs_id_key %in% leads$rs_id_key)) stop('Unexpected SNP in extraction')
  d <- merge(leads, d, by='rs_id_key', all.y=TRUE, sort=FALSE)
  d[, discovery_order := match(rs_id_key, leads$rs_id_key)]
  setorder(d, discovery_order)
  d[, discovery_order := NULL]
  d[, rs_id_key := NULL]
  d[, `:=`(genome_wide_significant = is.finite(p_value) & p_value < 5e-8,
           z_wald = beta / standard_error)]
  # Preserve reported GWAS p-values (e.g. SPA-adjusted p-values may differ
  # from a p-value computed using the Wald z-statistic).
  fwrite(d, OUTPUT, na='NA')
  audit <- leads[, .(rs_id=rs_id_key, original_discovery_stratum)]
  audit[, n_matching_rows := vapply(rs_id, function(x) sum(tolower(d$rs_id)==x), integer(1))]
  print(audit)
  cat('\nPostmenopausal discovery SNPs:\n')
  print(d[original_discovery_stratum=='post', .(rs_id,effect_allele,other_allele,beta,standard_error,p_value,n,genome_wide_significant)])
  if (any(audit[original_discovery_stratum=='post', n_matching_rows]!=1L))
    warning('A postmenopausal lead is absent or has multiple rows; resolve before MR.')
  if (any(audit$n_matching_rows>1L)) warning('Duplicate rsIDs: all matching rows retained; use coordinates and alleles to resolve.')
  if (any(!is.finite(d$beta) | !is.finite(d$standard_error) | d$standard_error<=0))
    warning('Some association estimates or SEs are invalid; inspect before analysis.')
  cat('\nSaved: ', OUTPUT, '\n', sep='')
  cat('Confirm binary coding (above LOD = 1), genome build and covariates before interpretation.\n')
})
