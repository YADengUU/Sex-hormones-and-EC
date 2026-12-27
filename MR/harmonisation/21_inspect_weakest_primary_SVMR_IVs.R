# Inspect FINAL retained SVMR instruments, separately for the discovery
# linear GWAS and the BMI-unadjusted refits actually used in primary MR.
# No output modifies any original input.
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

project <- Sys.getenv("EC_PROJECT", unset = "..")
full_dir <- file.path(project, "Full_summary")
workflow <- file.path(project, "Tobit_Jan31", "NO_BMI_MR_workflow")
refit_dir <- file.path(workflow, "regression_results")
if (!dir.exists(refit_dir)) {
  refit_dir <- file.path(project, "Tobit_Jan31",
                         "NO_BMI_exposure_inputs", "regression_results")
}
# Change if your downloaded reconciled S4 is elsewhere.
s4_file <- file.path(project, "Supplementary_Table_S4_reconciled.xlsx")
if (!file.exists(s4_file)) {
  hits <- list.files(project, pattern="^Supplementary_Table_S4_reconciled[.]xlsx$",
                     recursive=TRUE, full.names=TRUE)
  if (length(hits) == 1L) s4_file <- hits
}
baseline_file <- file.path(workflow, "baseline", "SVMR_harmonised_all_actions.csv")
out_dir <- file.path(workflow, "weakest_IV_inspection")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
stopifnot(file.exists(s4_file), file.exists(baseline_file), dir.exists(refit_dir))

strata <- c("post","peri","pre","hrt")
hormones <- c("e","testo","shbg")
gwas_threshold <- 5e-8
overlap <- 0.108  # illustrative maximum, as provided by the co-supervisor
wald_cutoff <- qnorm(gwas_threshold/2, lower.tail=FALSE)^2

# Same variant-ID normalisation as our earlier 01_NO_BMI_prepare_MR_inputs.R.
norm_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^X([0-9]+)\\.([0-9]+)_", "\\1:\\2_", x, ignore.case=TRUE)
  x <- sub("^(rs[0-9]+)_[0-9]+$", "\\1", x, ignore.case=TRUE)
  toupper(x)
}
norm_chr <- function(x) sub("^CHR","",toupper(trimws(as.character(x))))
norm_allele <- function(x) toupper(trimws(as.character(x)))
is_yes <- function(x) !is.na(x) & trimws(as.character(x))=="1"

# 1. Use S4a-c FINAL retained membership, not all clumped candidates.
#    Each outcome block uses 4 identity columns, then 4 x 5 stratum columns.
sheet_map <- c(e="S4a Oestradiol", testo="S4b Testosterone", shbg="S4c SHBG")
retained <- rbindlist(lapply(hormones,function(h) {
  x <- as.data.table(read_excel(s4_file, sheet=sheet_map[[h]],
                               col_names=FALSE, col_types="text",
                               .name_repair="unique"))
  stopifnot(ncol(x)>=24L)
  block <- which(grepl(" — (Overall EC|Type I EC)$",x[[1L]]))
  if(length(block)!=2L) stop("Unexpected outcome blocks in ",sheet_map[[h]])
  rbindlist(lapply(seq_along(block),function(i) {
    rows <- seq.int(block[i]+3L, if(i<length(block)) block[i+1L]-1L else nrow(x))
    outcome <- sub("^.* — ","",x[[1L]][block[i]])
    rbindlist(lapply(seq_along(strata),function(j) {
      k <- rows[is_yes(x[[9L+5L*(j-1L)]][rows])]
      if(any(!is_yes(x[[5L+5L*(j-1L)]][k]))) stop("Non-lead retained in S4!")
      data.table(outcome=outcome,stratum=strata[j],hormone=h,
                 SNP=x[[1L]][k],chr=norm_chr(x[[2L]][k]),
                 pos=as.integer(x[[3L]][k]),ea_s4=norm_allele(x[[4L]][k]))
    }))
  }))
}))
retained[, key:=norm_id(SNP)]
stopifnot(!anyDuplicated(retained[,.(outcome,stratum,hormone,key)]))
print(retained[,.(n_IV=.N),by=.(outcome,stratum,hormone)])
# Expected with archived S4: 414 Overall EC + 419 Type I EC.
# Read reference allele pair from earlier harmonisation (not its BMI-adjusted effects).
base <- fread(baseline_file)
base <- base[action==2]
base[, key:=norm_id(SNP)]
base <- unique(base[,.(stratum,hormone,key,chr=norm_chr(chr),pos=as.integer(pos),
                  ref_ea=norm_allele(reference_effect_allele),
                  ref_oa=norm_allele(reference_other_allele))])
stopifnot(!anyDuplicated(base[,.(stratum,hormone,key,chr,pos)]))
retained <- merge(retained,base,by=c("stratum","hormone","key","chr","pos"),all.x=TRUE)
stopifnot(!anyNA(retained$ref_ea), !anyNA(retained$ref_oa),
          all(retained$ea_s4==retained$ref_ea | retained$ea_s4==retained$ref_oa))

# 2. Read the exact NO_BMI refitted association files.
suffix <- c(e="estradiol_tobit.txt",testo="testo_tobit.txt",
            shbg="shbg_linear_from_testo_raw.txt")
refits <- rbindlist(lapply(strata,function(st) {
  rbindlist(lapply(hormones,function(h) {
    f <- file.path(refit_dir,paste0(st,"_",suffix[[h]]))
    z <- fread(f)
    stopifnot(all(c("snp_id","slope","se","p_val","f_stat") %in% names(z)))
    z[, key:=norm_id(sub("_[ACGT]+$","",snp_id,ignore.case=TRUE))]
    if(anyDuplicated(z$key)) stop("Duplicated normalised IDs: ",f)
    if("status" %in% names(z) && any(z$status!="ok",na.rm=TRUE)) stop("Failed fits: ",f)
    z[,.(stratum=st,hormone=h,key,raw_refit_id=snp_id,
         counted_allele=norm_allele(sub("^.*_","",snp_id)),
         refit_beta=slope,refit_se=se,refit_p=p_val,
         refit_stat=(slope/se)^2,refit_stat_saved=f_stat,
         refit_model=if(h=="shbg") "linear" else "Tobit")]
  }))
}))
res <- merge(retained,refits,by=c("stratum","hormone","key"),all.x=TRUE)
stopifnot(nrow(res)==nrow(retained),
          all(is.finite(res$refit_beta)),all(is.finite(res$refit_se)&res$refit_se>0),
          all(res$counted_allele==res$ref_ea | res$counted_allele==res$ref_oa),
          all(abs(res$refit_stat-res$refit_stat_saved)<1e-7*pmax(1,res$refit_stat)))
fwrite(res,file.path(out_dir,"01_refit_all_retained_IVs.csv"))

summarise_refit <- function(d) {
  w <- which.min(d$refit_stat)
  p <- which.max(d$refit_p)
  data.table(n_IV=nrow(d),min_stat=d$refit_stat[w],weakest_SNP=d$SNP[w],
             weakest_p=d$refit_p[w],max_p=d$refit_p[p],max_p_SNP=d$SNP[p],
             n_stat_below_10=sum(d$refit_stat<10),
             n_stat_below_GWS=sum(d$refit_stat<wald_cutoff))
}
refit_summary <- res[,summarise_refit(.SD),by=.(outcome,stratum,hormone)]
refit_global <- res[,summarise_refit(.SD),by=outcome]
# Heuristic only: not a formal bound or a conditional F for MVMR.
refit_global[, illustrative_relative_bias_pct:=100*overlap/min_stat]
fwrite(refit_summary,file.path(out_dir,"02_refit_summary_by_group.csv"))
fwrite(refit_global,file.path(out_dir,"03_refit_summary_by_outcome.csv"))
print(refit_summary)
print(refit_global)

# 3. Discovery linear GWAS. These are EXISTING SAIGE/TSV files.
# Their BMI-adjustment status is NOT inferred from filenames.
# Mark "BMI-adjusted" or "BMI-unadjusted" only after confirming GWAS covariates.
prefix <- c(post="postmp",peri="perimp",pre="premp",hrt="hrt")
trait_name <- c(e="estradiol",testo="testosterone",shbg="shbg")
sources <- CJ(stratum=strata,hormone=hormones)
sources[, path:=file.path(full_dir,
                paste0(prefix[stratum],"_",trait_name[hormone],"_linear.tsv"))]
sources[, adjustment:="unverified"]
# For example, ONLY if verified:
# sources[stratum=="pre" & hormone=="e", adjustment:="BMI-unadjusted"]

post_rdata <- file.path(full_dir,"gwas_data2","postmp_gwas_linear.RData")
# If postmenopausal TSVs are absent, provide exact table paths from the
# inventory below (object or object/list_element). Do not infer trait from
# object order. A merged long/wide table may need explicit subsetting.
post_table <- c(e=NA_character_,testo=NA_character_,shbg=NA_character_)
# Example once known: post_table["e"] <- "postmp_linear/estradiol"
# Set sources[stratum=="post",adjustment:="..."] only if verified.

# Inventory without dumping all GWAS rows.
table_inventory <- function(x,path,depth=0L) {
  if(is.data.frame(x) || is.matrix(x)) {
    return(data.table(table_path=path,n=nrow(x),p=ncol(x),
                      columns=paste(colnames(x),collapse=" | ")))
  }
  if(is.list(x) && depth<3L && !is.null(names(x))) {
    return(rbindlist(lapply(names(x),function(n)
      table_inventory(x[[n]],paste(path,n,sep="/"),depth+1L)),fill=TRUE))
  }
  data.table(table_path=path,n=NA_integer_,p=NA_integer_,
             columns=paste(class(x),collapse=" | "))
}
env_post <- new.env(parent=emptyenv())
if(file.exists(post_rdata)) {
  objs <- load(post_rdata,envir=env_post)
  inventory <- rbindlist(lapply(objs,function(n)
    table_inventory(get(n,envir=env_post),n)),fill=TRUE)
  fwrite(inventory,file.path(out_dir,"04_post_RData_inventory.csv"))
  print(inventory)
}
get_post <- function(path) {
  parts <- strsplit(path,"/",fixed=TRUE)[[1]]
  obj <- get(parts[1],envir=env_post)
  if(length(parts)>1L) for(p in parts[-1]) obj <- obj[[p]]
  obj
}

# Support the supplied standard TSV schema and SAIGE schema.
# A merged/wide RData table must first be mapped to a single hormone.
gwas_cols <- function(nms) {
  pick <- function(choices) {
    found <- match(tolower(choices),tolower(nms),nomatch=0L)
    found <- found[found>0L]
    if(!length(found)) stop("Missing column: ",paste(choices,collapse=" / "))
    nms[found[1L]]
  }
  c(id=pick(c("rs_id","MarkerID","SNP","rsid")),
    chr=pick(c("chromosome","CHR")), pos=pick(c("base_pair_location","POS")),
    ea=pick(c("effect_allele","Allele2")), oa=pick(c("other_allele","Allele1")),
    beta=pick(c("beta","BETA","effect")), se=pick(c("standard_error","SE")),
    p=pick(c("p_value","p.value","P")))
}
standardise <- function(a,iv) {
  if(is.matrix(a)) a <- as.data.frame(a)
  cc <- gwas_cols(colnames(a))
  # Restrict to final IV coordinates before constructing the matched candidate data.
  a_chr <- norm_chr(a[[cc["chr"]]])
  a_pos <- as.integer(a[[cc["pos"]]])
  keep <- paste(a_chr,a_pos,sep=":") %chin% paste(iv$chr,iv$pos,sep=":")
  data.table(gwas_id=as.character(a[[cc["id"]]][keep]),
             chr=a_chr[keep],pos=a_pos[keep],
             gwas_ea=norm_allele(a[[cc["ea"]]][keep]),
             gwas_oa=norm_allele(a[[cc["oa"]]][keep]),
             linear_beta=as.numeric(a[[cc["beta"]]][keep]),
             linear_se=as.numeric(a[[cc["se"]]][keep]),
             linear_p=as.numeric(a[[cc["p"]]][keep]))
}
# Use chromosome/position AND allele pair, prioritise same normalised ID.
# No automatic strand complementation or genome build conversion.
match_linear <- function(iv,a) {
  if(is.null(a)) return(iv[,.(outcome,stratum,hormone,SNP,key,linear_status="source_unavailable")])
  rbindlist(lapply(seq_len(nrow(iv)),function(i) {
    v <- iv[i]
    b <- a[chr==v$chr & pos==v$pos &
           ((gwas_ea==v$ref_ea & gwas_oa==v$ref_oa) |
            (gwas_ea==v$ref_oa & gwas_oa==v$ref_ea))]
    hit <- b[norm_id(gwas_id)==v$key]
    if(nrow(hit)) b <- hit
    b <- unique(b)
    meta <- v[,.(outcome,stratum,hormone,SNP,key)]
    if(nrow(b)!=1L) {
      meta[,linear_status:=if(nrow(b)==0L) "no_pos_allele_match" else "ambiguous_match"]
      return(meta)
    }
    if(!is.finite(b$linear_beta) || !is.finite(b$linear_se) || b$linear_se<=0 ||
       !is.finite(b$linear_p) || b$linear_p<0 || b$linear_p>1) {
      meta[,linear_status:="invalid_effect"]
      return(meta)
    }
    b[,linear_stat:=(linear_beta/linear_se)^2]
    b[,linear_status:=if(norm_id(gwas_id)==v$key) "matched_ID_position_alleles" else
         "matched_position_alleles_ID_differs"]
    # Align the beta for comparisons (strength and P unchanged).
    b[,linear_beta_aligned:=ifelse(gwas_ea==v$ref_ea,linear_beta,-linear_beta)]
    cbind(meta,b[,setdiff(names(b),c("chr","pos")),with=FALSE])
  }),fill=TRUE)
}
lin <- rbindlist(lapply(seq_len(nrow(sources)),function(i) {
  row <- sources[i]
  iv <- res[stratum==row$stratum & hormone==row$hormone]
  a <- NULL
  src <- row$path
  if(file.exists(src)) {
    cc <- gwas_cols(names(fread(src,nrows=0)))
    raw <- fread(src,select=unname(cc))
    a <- standardise(raw,iv)
    rm(raw)
  } else if(row$stratum=="post" && file.exists(post_rdata) &&
            !is.na(post_table[[row$hormone]])) {
    src <- paste(post_rdata,post_table[[row$hormone]],sep="::")
    a <- standardise(get_post(post_table[[row$hormone]]),iv)
  }
  d <- match_linear(iv,a)
  d[, `:=`(linear_source=src,linear_adjustment=row$adjustment)]
  d
}),fill=TRUE)
all_iv <- merge(res,lin,by=c("outcome","stratum","hormone","SNP","key"),all.x=TRUE)
# Ensure columns exist even if none of the discovery sources could be read.
if(!"linear_stat" %in% names(all_iv)) all_iv[,linear_stat:=NA_real_]
if(!"linear_p" %in% names(all_iv)) all_iv[,linear_p:=NA_real_]
linear_summary <- all_iv[,{
  v <- .SD[is.finite(linear_stat)]
  if(nrow(v)) {
    w <- which.min(v$linear_stat); p <- which.max(v$linear_p)
    list(n_IV=.N,n_matched=nrow(v),min_linear_stat=v$linear_stat[w],
         weakest_linear_SNP=v$SNP[w],weakest_linear_p=v$linear_p[w],
         max_linear_p=v$linear_p[p],max_p_SNP=v$SNP[p],
         n_linear_p_not_GWS=sum(v$linear_p>=gwas_threshold))
  } else list(n_IV=.N,n_matched=0L,min_linear_stat=NA_real_,
              weakest_linear_SNP=NA_character_,weakest_linear_p=NA_real_,
              max_linear_p=NA_real_,max_p_SNP=NA_character_,n_linear_p_not_GWS=NA_integer_)
},by=.(outcome,stratum,hormone,linear_adjustment)]
fwrite(all_iv,file.path(out_dir,"05_linear_and_refit_IVs.csv"))
fwrite(linear_summary,file.path(out_dir,"06_linear_GWAS_summary_by_group.csv"))
fwrite(all_iv[!startsWith(linear_status,"matched")],
       file.path(out_dir,"07_linear_unmatched_IVs.csv"))
print(linear_summary)
cat("\nOutput directory:",out_dir,"\n")
cat("IMPORTANT: Do not describe unverified SAIGE/TSV files as BMI-unadjusted.\n")
cat("For incomplete matching, linear minima are only among matched IVs.\n")
cat("For Tobit refits, statistic is squared Wald Z, not a literal first-stage F.\n")
