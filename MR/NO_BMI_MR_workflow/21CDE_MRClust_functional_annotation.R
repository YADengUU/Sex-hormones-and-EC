# Steps 21C-E: functional characterisation of MR-Clust groups
# Inputs: the two Step 21A CSVs; no OpenGWAS token or new GWAS needed.
# Run from NO_BMI_MR_workflow, or edit INPUT_DIR below.
# install.packages(c("data.table", "gprofiler2"))

INPUT_DIR <- "."
OUT_DIR <- "results/mrclust_functional_annotation"
RUN_TYPE1 <- TRUE  # secondary, not independent replication
REUSE_CACHE <- TRUE  # cached successful service calls with identical inputs
MIN_QUERY_GENES <- 2L
SOURCES <- c("GO:BP", "REAC", "KEGG")
FDR_THRESHOLD <- 0.05

run_functional_annotation <- function() {
  stopifnot(requireNamespace("data.table", quietly = TRUE),
            requireNamespace("gprofiler2", quietly = TRUE))
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  cache_dir <- file.path(OUT_DIR, "cache")
  dir.create(cache_dir, showWarnings = FALSE)
  read_input <- function(f) {
    path <- file.path(INPUT_DIR, f)
    if (!file.exists(path)) stop("Missing input: ", path)
    read.csv(path, colClasses = "character", check.names = FALSE,
             na.strings = c("", "NA"), stringsAsFactors = FALSE)
  }
  write_csv <- function(x, f) {
    if (is.null(x)) x <- data.frame(status = character())
    x <- as.data.frame(x)
    for (j in names(x)) if (is.list(x[[j]]))
      x[[j]] <- vapply(x[[j]], function(v) paste(unlist(v), collapse = "; "), character(1))
    data.table::fwrite(x, file.path(OUT_DIR, f), na = "")
  }
  bind <- function(x) {
    x <- Filter(function(y) !is.null(y) && nrow(y) > 0L, x)
    if (!length(x)) return(NULL)
    as.data.frame(data.table::rbindlist(x, use.names = TRUE, fill = TRUE))
  }
  check_cols <- function(d, cols) {
    if (!all(cols %in% names(d))) stop("Missing columns: ", paste(setdiff(cols, names(d)), collapse = ", "))
  }
  bool <- function(x) {
    z <- tolower(trimws(as.character(x)))
    if (any(is.na(z) | !z %in% c("true", "false", "1", "0"))) stop("Invalid logical field")
    z %in% c("true", "1")
  }
  split_genes <- function(x) {
    if (length(x) == 0L || is.na(x) || !nzchar(x)) return(character())
    z <- trimws(strsplit(x, "[;,]", perl = TRUE)[[1]])
    sort(unique(z[nzchar(z) & !is.na(z)]))
  }
  collapse <- function(x) paste(sort(unique(x[!is.na(x) & nzchar(x)])), collapse = ";")
  group_cols <- c("outcome", "stratum", "hormone")
  key <- function(d, cols) do.call(paste, c(d[cols], sep = "|"))
  a <- read_input("21A_MRClust_annotated_assignments.csv")
  g <- read_input("21A_MRClust_enrichment_inputs.csv")
  check_cols(a, c(group_cols, "SNP", "chr", "pos", "cluster_class", "probability", "cluster_mean",
                  "is_substantive", "eligible_cluster_member", "near_genes", "eq_genes", "nearest", "eqtl"))
  check_cols(g, c(group_cols, "cluster", "mapping", "gene", "in_query", "eligible_cluster",
                  "n_cluster_snps", "cluster_mean"))
  if (anyDuplicated(key(a, c(group_cols, "SNP")))) stop("Duplicate assignment records")
  if (anyDuplicated(key(g, c(group_cols, "cluster", "mapping", "gene")))) stop("Duplicate gene inventory records")
  a$eligible <- bool(a$eligible_cluster_member)
  a$substantive <- bool(a$is_substantive)
  a$probability <- as.numeric(a$probability)
  a$cluster_mean <- as.numeric(a$cluster_mean)
  g$in_query <- bool(g$in_query)
  g$eligible_cluster <- bool(g$eligible_cluster)
  if (anyNA(a$probability) || anyNA(a$cluster_mean)) stop("Missing cluster probability or mean")
  if (any(a$eligible & (!a$substantive | a$probability < 0.8))) stop("Eligibility disagrees with posterior threshold")
  # Build a SNP-to-gene map from the original parsed annotations; preserve the original annotation strings.
  long <- bind(lapply(c(proximity = "near_genes", eqtl = "eq_genes"), function(col) {
    genes <- lapply(a[[col]], split_genes)
    idx <- rep(seq_len(nrow(a)), lengths(genes))
    z <- a[idx, c(group_cols, "SNP", "chr", "pos", "cluster_class", "probability", "cluster_mean", "eligible", "nearest", "eqtl"), drop = FALSE]
    z$mapping <- if (col == "near_genes") "proximity" else "eqtl"
    z$gene <- unlist(genes, use.names = FALSE)
    z
  }))
  if (is.null(long)) stop("No parsed gene annotations")
  # Confirm every supplied query/background list against the SNP-level annotations.
  spec_cols <- c(group_cols, "cluster", "mapping")
  specs <- unique(g[spec_cols])
  specs$analysis_id <- key(specs, spec_cols)
  specs$analysis_id <- gsub("[|]", "_", specs$analysis_id)
  g$spec_key <- key(g, spec_cols)
  long$group_key <- key(long, c(group_cols, "mapping"))
  a$group_key <- key(a, group_cols)
  spec_list <- vector("list", nrow(specs))
  for (i in seq_len(nrow(specs))) {
    s <- specs[i, , drop = FALSE]
    z <- g[g$spec_key == key(s, spec_cols), , drop = FALSE]
    q <- sort(unique(z$gene[z$in_query])); bg <- sort(unique(z$gene))
    lm <- long[long$group_key == key(s, c(group_cols, "mapping")), , drop = FALSE]
    aa <- a[a$group_key == key(s, group_cols), , drop = FALSE]
    hp <- aa$substantive & aa$cluster_class == s$cluster & aa$probability >= 0.8
    expected_q <- sort(unique(lm$gene[lm$SNP %in% aa$SNP[hp]]))
    if (!setequal(bg, lm$gene) || !setequal(q, expected_q)) stop("Gene inventory mismatch: ", s$analysis_id)
    eligible <- length(unique(z$eligible_cluster)) == 1L && all(z$eligible_cluster)
    if (length(unique(z$eligible_cluster)) != 1L || eligible != (sum(hp) >= 4L)) stop("Eligibility mismatch: ", s$analysis_id)
    if (any(as.integer(z$n_cluster_snps) != sum(hp))) stop("Cluster size mismatch: ", s$analysis_id)
    if (eligible && !setequal(aa$SNP[hp], aa$SNP[aa$eligible & aa$cluster_class == s$cluster])) stop("Eligible SNPs mismatch")
    mu <- unique(aa$cluster_mean[hp]); if (length(mu) != 1L) stop("Unexpected cluster mean")
    spec_list[[i]] <- list(s = s, q = q, bg = bg, lm = lm, aa = aa,
                          hp = hp, eligible = eligible, mu = mu)
  }
  message("Validated ", nrow(a), " assignment rows and ", nrow(specs), " mapping-specific inventories.")
  # Record source and settings for reproducibility.
  paths <- file.path(INPUT_DIR, c("21A_MRClust_annotated_assignments.csv", "21A_MRClust_enrichment_inputs.csv"))
  write_csv(data.frame(file = paths, md5 = unname(tools::md5sum(paths))), "21C_input_manifest.csv")
  writeLines(c(capture.output(sessionInfo()), "", paste("gprofiler2:", packageVersion("gprofiler2")),
               paste("Sources:", paste(SOURCES, collapse = ",")), "FDR: g:Profiler per call/source; no pooled correction claimed",
               "Domain: custom_annotated; queries unordered; all overlapping returned terms retained"),
             file.path(OUT_DIR, "21C_session_info.txt"))

  # -------- 21C: resolve gene IDs, run all eligible enrichment tests --------
  symbols <- sort(unique(long$gene))
  convert_cache <- file.path(cache_dir, "gene_conversion.rds")
  cached <- if (REUSE_CACHE && file.exists(convert_cache)) readRDS(convert_cache) else NULL
  if (!is.null(cached) && identical(cached$symbols, symbols)) {
    converted <- cached$result
  } else {
    # g:Convert accepts gene symbols/aliases and returns Ensembl gene identifiers.
    chunks <- split(symbols, ceiling(seq_along(symbols) / 200L))
    converted <- bind(lapply(chunks, function(v) {
      x <- gprofiler2::gconvert(v, organism = "hsapiens", target = "ENSG", mthreshold = Inf, filter_na = FALSE)
      if (is.null(x) || !nrow(x)) stop("g:Convert returned no rows; check connection and rerun")
      check_cols(x, c("input", "target", "name"))
      if (any(!x$input %in% v)) stop("Unexpected returned input identifier in g:Convert")
      x
    }))
    saveRDS(list(symbols = symbols, result = converted, time = Sys.time()), convert_cache)
  }
  valid <- converted[!is.na(converted$target) & grepl("^ENSG[0-9]+$", converted$target), , drop = FALSE]
  # A symbol with multiple distinct ENSG mappings is not arbitrarily expanded or assigned.
  audit <- bind(lapply(symbols, function(sym) {
    z <- valid[valid$input == sym, , drop = FALSE]
    ids <- sort(unique(z$target))
    data.frame(gene = sym, status = if (!length(ids)) "unmapped" else if (length(ids) > 1L) "ambiguous" else "unique",
               n_targets = length(ids), candidate_ENSG = collapse(ids),
               ensg = if (length(ids) == 1L) ids else NA_character_,
               current_names = collapse(z$name))
  }))
  write_csv(converted, "21C_gene_conversion_raw.csv")
  write_csv(audit, "21C_gene_identifier_audit.csv")
  message("Gene IDs: ", paste(names(table(audit$status)), table(audit$status), collapse = "; "))
  long <- merge(long, audit, by = "gene", all.x = TRUE, sort = FALSE)
  write_csv(long, "21D_SNP_gene_inventory.csv")
  map_ids <- function(v) as.character(sort(unique(na.omit(audit$ensg[match(v, audit$gene)]))))
  all_res <- list(); statuses <- list(); queries <- list(); metas <- list()
  for (i in seq_along(spec_list)) {
    x <- spec_list[[i]]; s <- x$s; id <- s$analysis_id
    q <- map_ids(x$q); bg <- map_ids(x$bg)
    if (!all(q %in% bg)) stop("Mapped query is not a subset of background: ", id)
    qinfo <- audit[match(x$bg, audit$gene), , drop = FALSE]
    queries[[i]] <- cbind(s[rep(1L, nrow(qinfo)), , drop = FALSE], qinfo,
                          in_query = qinfo$gene %in% x$q)
    st <- cbind(s, direction = if (x$mu > 0) "positive" else if (x$mu < 0) "negative" else "zero",
                cluster_mean = x$mu, n_cluster_snps = sum(x$hp), n_background_snps = nrow(x$aa),
                n_query_symbols = length(x$q), n_background_symbols = length(x$bg),
                n_query_ensg = length(q), n_background_ensg = length(bg),
                n_query_unresolved = sum(is.na(audit$ensg[match(x$q, audit$gene)])),
                status = "pending", detail = "", n_returned = NA_integer_, n_fdr_lt_005 = NA_integer_,
                min_fdr = NA_real_, service_version = NA_character_, cached = FALSE)
    if (!x$eligible) st$status <- "skip_small_cluster"
    else if (!RUN_TYPE1 && s$outcome == "type1") st$status <- "skip_secondary_disabled"
    else if (sum(x$hp) == nrow(x$aa) || setequal(q, bg)) st$status <- "skip_identical_query_background"
    else if (length(q) < MIN_QUERY_GENES) st$status <- "skip_too_few_mapped_genes"
    else {
      message("Enrichment: ", id, " (", length(q), "/", length(bg), " mapped genes)")
      config <- list(q = q, bg = bg, sources = SOURCES, organism = "hsapiens",
                     correction = "fdr", domain = "custom_annotated", evcodes = TRUE,
                     threshold = FDR_THRESHOLD)
      cf <- file.path(cache_dir, paste0(id, ".rds"))
      old <- if (REUSE_CACHE && file.exists(cf)) readRDS(cf) else NULL
      if (!is.null(old) && identical(old$config, config)) {
        res <- old$result; st$cached <- TRUE
      } else {
        res <- tryCatch(gprofiler2::gost(query = q, organism = "hsapiens", sources = SOURCES,
                     custom_bg = bg, domain_scope = "custom_annotated", correction_method = "fdr",
                     ordered_query = FALSE, significant = FALSE, evcodes = TRUE,
                     user_threshold = FDR_THRESHOLD), error = function(e) e)
      }
      if (inherits(res, "error")) {
        st$status <- "error_service"; st$detail <- conditionMessage(res)
      } else if (is.null(res) || is.null(res$result) || !nrow(res$result)) {
        # A NULL return does not distinguish an empty biological result from some API failures.
        st$status <- "no_result_check_service_or_coverage"
      } else {
        r <- as.data.frame(res$result)
        check_cols(r, c("source", "term_id", "term_name", "p_value", "intersection", "intersection_size",
                        "effective_domain_size", "query_size", "term_size"))
        if (any(!is.finite(r$p_value) | r$p_value < 0 | r$p_value > 1)) stop("Invalid service p-values")
        if (!st$cached) saveRDS(list(config = config, result = res, time = Sys.time()), cf)
        st$status <- "ok"; st$n_returned <- nrow(r); st$n_fdr_lt_005 <- sum(r$p_value < FDR_THRESHOLD)
        st$min_fdr <- min(r$p_value)
        if (!is.null(res$meta$version)) st$service_version <- paste(unlist(res$meta$version), collapse = ";")
        metas[[id]] <- res$meta
        r <- cbind(s[rep(1L, nrow(r)), , drop = FALSE], direction = st$direction, r)
        # Nominal hypergeometric probability, reconstructed only when effective counts are coherent.
        valid_counts <- with(r, effective_domain_size >= term_size & effective_domain_size >= query_size &
                              intersection_size <= pmin(query_size, term_size) &
                              intersection_size >= pmax(0, query_size + term_size - effective_domain_size))
        r$p_nominal_reconstructed <- NA_real_
        j <- which(valid_counts)
        r$p_nominal_reconstructed[j] <- with(r[j, , drop = FALSE], phyper(intersection_size - 1, term_size,
                        effective_domain_size - term_size, query_size, lower.tail = FALSE))
        r$fold_enrichment <- with(r, ifelse(term_size * query_size > 0,
                                      intersection_size * effective_domain_size / (term_size * query_size), NA_real_))
        all_res[[id]] <- r
      }
    }
    statuses[[i]] <- st
    write_csv(bind(statuses), "21C_enrichment_run_status.csv")
  }
  status <- bind(statuses); results <- bind(all_res)
  write_csv(bind(queries), "21C_mapped_query_background.csv")
  saveRDS(metas, file.path(OUT_DIR, "21C_gost_metadata.rds"))
  versions <- unique(na.omit(status$service_version[status$status == "ok"]))
  if (length(versions) > 1L) warning("Mixed g:Profiler releases in cache; rerun with REUSE_CACHE=FALSE before final reporting")
  if (is.null(results)) stop("No successful enrichment results. Inspect 21C_enrichment_run_status.csv; no biological conclusion is possible.")
  results <- results[order(results$outcome, results$analysis_id, results$source, results$p_value), , drop = FALSE]
  write_csv(results, "21C_all_enrichment_results.csv")
  write_csv(results[results$p_value < FDR_THRESHOLD, , drop = FALSE], "21C_FDR_significant_terms.csv")

  # -------- 21D: trace each returned term to SNPs, retaining both mappings --------
  # The intersection field contains the supplied identifiers (here ENSG IDs).
  term_genes <- lapply(results$intersection, split_genes)
  ii <- rep(seq_len(nrow(results)), lengths(term_genes))
  tr <- results[ii, c("analysis_id", group_cols, "cluster", "mapping", "direction", "source", "term_id", "term_name", "p_value"), drop = FALSE]
  tr$ensg <- unlist(term_genes, use.names = FALSE)
  tr <- unique(tr)
  m <- long[long$eligible & !is.na(long$ensg), , drop = FALSE]
  m$cluster <- m$cluster_class
  m$analysis_id <- gsub("[|]", "_", key(m, spec_cols))
  mm <- m[, c("analysis_id", "ensg", "gene", "current_names", "SNP", "chr", "pos", "probability", "nearest", "eqtl"), drop = FALSE]
  trace <- merge(tr, mm, by = c("analysis_id", "ensg"), all.x = TRUE, sort = FALSE)
  write_csv(trace, "21D_pathway_gene_SNP_trace.csv")
  kcols <- c("analysis_id", "source", "term_id")
  # Count distinct contributing SNPs, not mapped genes or asserted causal loci.
  sums <- bind(lapply(split(trace, key(trace, kcols)), function(z) {
    ok <- !is.na(z$SNP)
    data.frame(z[1L, kcols, drop = FALSE], n_intersection_ids_traced = length(unique(z$ensg[ok])),
               n_supporting_snps = length(unique(z$SNP[ok])), supporting_snps = collapse(z$SNP[ok]),
               supporting_genes = collapse(z$gene[ok]),
               unresolved_intersection_ids = collapse(z$ensg[!ok]))
  }))
  ranked <- merge(results, sums, by = kcols, all.x = TRUE, sort = FALSE)
  ranked$trace_complete <- !is.na(ranked$n_intersection_ids_traced) & ranked$n_intersection_ids_traced == ranked$intersection_size
  ranked <- ranked[order(ranked$outcome, ranked$analysis_id, ranked$source, ranked$p_value,
                         -ranked$n_supporting_snps, ranked$term_id), , drop = FALSE]
  write_csv(ranked, "21D_pathways_with_SNP_support.csv")
  if (any(!ranked$trace_complete)) warning("Some pathway intersections did not trace completely. Inspect trace_complete and unresolved_intersection_ids; do not interpret as zero SNP support.")
  top <- bind(lapply(split(ranked, key(ranked, c("analysis_id", "source"))), function(z) head(z, 10L)))
  write_csv(top, "21D_top10_per_cluster_mapping_database.csv")
  # Per-source compact summary: number returned (NOT number of all tested terms).
  ss <- bind(lapply(split(ranked, key(ranked, c("analysis_id", "source"))), function(z) {
    data.frame(z[1L, c("analysis_id", group_cols, "cluster", "mapping", "direction", "source"), drop = FALSE],
               n_returned = nrow(z), n_fdr_lt_005 = sum(z$p_value < FDR_THRESHOLD), min_fdr = min(z$p_value),
               effective_query_n = collapse(as.character(z$query_size)), effective_background_n = collapse(as.character(z$effective_domain_size)),
               n_incomplete_traces = sum(!z$trace_complete))
  }))
  write_csv(ss, "21D_summary_by_database.csv")

  # -------- 21E: cross-stratum recurrence and subtype consistency --------
  # Positive testosterone clusters (overall EC). Do not treat shared loci/outcome as independent replication.
  elig <- unique(status[status$outcome == "mixed" & status$hormone == "testo" & status$direction == "positive" &
                      status$n_cluster_snps >= 4L, c(group_cols, "cluster")])
  pos_a <- merge(a[a$eligible, , drop = FALSE], elig, by.x = c(group_cols, "cluster_class"),
                 by.y = c(group_cols, "cluster"), sort = FALSE)
  recurrence <- function(d, idcol, extra = character()) {
    if (!nrow(d)) return(NULL)
    bind(lapply(split(d, key(d, c(extra, idcol))), function(z) {
      data.frame(z[1L, c(extra, idcol), drop = FALSE], n_strata = length(unique(z$stratum)),
                 strata = collapse(z$stratum), supporting_snps = collapse(z$SNP))
    }))
  }
  snp_rec <- recurrence(pos_a, "SNP")
  if (!is.null(snp_rec)) snp_rec <- snp_rec[order(-snp_rec$n_strata, snp_rec$SNP), , drop = FALSE]
  write_csv(snp_rec, "21E_positive_testosterone_SNP_recurrence.csv")
  pos_m <- merge(m, elig, by = c(group_cols, "cluster"), sort = FALSE)
  gene_rec <- recurrence(pos_m, "ensg", "mapping")
  if (!is.null(gene_rec)) {
    names_by_id <- unique(audit[!is.na(audit$ensg), c("ensg", "current_names")])
    name_map <- aggregate(current_names ~ ensg, names_by_id, collapse)
    gene_rec <- merge(gene_rec, name_map, by = "ensg", all.x = TRUE, sort = FALSE)
    gene_rec <- gene_rec[order(gene_rec$mapping, -gene_rec$n_strata, gene_rec$ensg), , drop = FALSE]
  }
  write_csv(gene_rec, "21E_positive_testosterone_gene_recurrence.csv")
  pr <- ranked[ranked$outcome == "mixed" & ranked$hormone == "testo" & ranked$direction == "positive", , drop = FALSE]
  trr <- bind(lapply(split(pr, key(pr, c("mapping", "source", "term_id"))), function(z) {
    ok <- status$status == "ok" & status$outcome == "mixed" & status$hormone == "testo" &
          status$direction == "positive" & status$mapping == z$mapping[1]
    data.frame(z[1L, c("mapping", "source", "term_id", "term_name"), drop = FALSE],
               n_strata_returned = length(unique(z$stratum)), strata_returned = collapse(z$stratum),
               n_strata_successful_calls = length(unique(status$stratum[ok])),
               n_strata_fdr_lt_005 = length(unique(z$stratum[z$p_value < FDR_THRESHOLD])),
               min_fdr = min(z$p_value), max_fdr = max(z$p_value),
               supporting_snps = collapse(unlist(lapply(z$supporting_snps, split_genes))))
  }))
  if (!is.null(trr)) trr <- trr[order(trr$mapping, -trr$n_strata_returned, trr$min_fdr), , drop = FALSE]
  write_csv(trr, "21E_positive_testosterone_pathway_recurrence.csv")
  # Compare every same-stratum/hormone pair of eligible clusters across outcomes; no forced matching.
  ca <- unique(status[status$n_cluster_snps >= 4L, c(group_cols, "cluster", "direction")])
  pairs <- merge(ca[ca$outcome == "mixed", , drop = FALSE], ca[ca$outcome == "type1", , drop = FALSE],
                 by = c("stratum", "hormone"), suffixes = c("_mixed", "_type1"))
  overlap <- bind(lapply(seq_len(nrow(pairs)), function(i) {
    z <- pairs[i, , drop = FALSE]
    aa <- a[a$stratum == z$stratum & a$hormone == z$hormone, , drop = FALSE]
    u <- aa$SNP[aa$outcome == "mixed"]; v <- aa$SNP[aa$outcome == "type1"]
    x <- aa$SNP[aa$outcome == "mixed" & aa$eligible & aa$cluster_class == z$cluster_mixed]
    y <- aa$SNP[aa$outcome == "type1" & aa$eligible & aa$cluster_class == z$cluster_type1]
    shared <- intersect(x, y); common <- intersect(u, v)
    xc <- intersect(x, common); yc <- intersect(y, common)
    data.frame(z, same_direction = z$direction_mixed == z$direction_type1,
               n_mixed = length(x), n_type1 = length(y), n_shared = length(shared),
               n_common_eligible_instruments = length(common),
               jaccard = length(shared) / length(union(x, y)),
               jaccard_common_universe = if (length(union(xc, yc))) length(shared)/length(union(xc, yc)) else NA_real_,
               shared_snps = collapse(shared))
  }))
  write_csv(overlap, "21E_overall_vs_type1_cluster_overlap.csv")
  message("Finished. Inspect ", file.path(OUT_DIR, "21C_enrichment_run_status.csv"), " first.")
  print(status[, c("analysis_id", "status", "n_query_ensg", "n_background_ensg", "n_returned", "n_fdr_lt_005", "min_fdr")], row.names = FALSE)
  if (any(grepl("^(error|no_result)", status$status))) warning("Some enrichment calls failed or returned unresolved NULL; rerun to retry, not evidence of no enrichment.")
  invisible(status)
}

run_functional_annotation()
