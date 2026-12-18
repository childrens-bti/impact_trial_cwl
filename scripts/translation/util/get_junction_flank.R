## Exon-aware flanking intervals around a splice junction.
##
## get_seq() takes ONE genomic interval per side, clamped to the exon holding the
## junction boundary (up_exon_start / down_exon_end from the rMATS event). Fine
## for a short window; for a window wide enough to contain a complete protease
## peptide it silently truncates. The median GENCODE v39 exon is 130 nt and only
## 25.1% reach 200 nt, so a +/-200 nt request is satisfiable within the adjacent
## exon alone for a minority of junctions.
##
## These helpers walk outward through the annotated exon chain, returning GENOMIC
## intervals -- strand handling stays with the caller, exactly as for get_seq().
## They return NULL when no annotated exon boundary matches the junction (a novel
## donor/acceptor), and the caller then falls back to the clamped interval.
##
## SURVEY, don't pick a favourite. Several transcripts may have an exon boundary
## at the same coordinate, and they can differ from the very first base: two
## transcripts can share an exon END while having different exon STARTS
## (alternative 5' splice sites). Choosing the MANE or longest transcript and
## discarding the rest silently commits to the canonical isoform -- the wrong
## default for a study looking for novel events. Every matching transcript is
## walked and the results are DEDUPLICATED ON THE INTERVALS, because identical
## intervals yield identical sequence and therefore identical peptides. Distinct
## local structures are usually few even when many transcripts match.
##
## Lookups are hashed, not scanned: with 1.5M exons a data.table scan per call
## costs ~15 ms, which is ~25 min over a 45k-junction set.

## One-time index. mane_ids is optional and orders the surveyed transcripts so
## that, where a cap applies, the best-supported chains are the ones kept.
build_exon_index <- function(gtf_file, mane_ids = character(0)) {
  ex <- rtracklayer::import(gtf_file, feature.type = "exon")
  d <- data.table::data.table(
    chrom  = as.character(GenomicRanges::seqnames(ex)),
    estart = GenomicRanges::start(ex),
    eend   = GenomicRanges::end(ex),
    tx     = ex$transcript_id)
  d[, mane := tx %in% mane_ids]

  ## exon chains per transcript, genomic ascending
  data.table::setorder(d, tx, estart)
  by_tx <- split(d[, .(estart, eend, chrom)], d$tx)

  ## rank transcripts: MANE first, then longest chain -- orders the survey
  rank <- d[, .(n = .N, mane = any(mane)), by = tx]
  data.table::setorder(rank, -mane, -n)
  rank[, r := .I]
  rk <- setNames(rank$r, rank$tx)

  ## hash: "chrom:coord" -> ALL transcripts with an exon ENDING / STARTING there,
  ## best-ranked first
  survey <- function(key, txv) {
    o <- order(rk[txv])
    s <- split(txv[o], key[o])
    e <- new.env(hash = TRUE, parent = emptyenv(), size = length(s) * 2L)
    list2env(s, envir = e)
  }
  list(by_tx    = by_tx,
       end_tx   = survey(paste0(d$chrom, ":", d$eend),   d$tx),
       start_tx = survey(paste0(d$chrom, ":", d$estart), d$tx),
       n_exons  = nrow(d))
}

.chains <- function(idx, env, chrom, coord, max_transcripts = Inf) {
  txs <- mget(paste0(chrom, ":", coord), envir = env, ifnotfound = list(NULL))[[1]]
  if (is.null(txs) || !length(txs)) return(NULL)
  if (is.finite(max_transcripts)) txs <- utils::head(txs, max_transcripts)
  out <- lapply(txs, function(tx) {
    ch <- idx$by_tx[[tx]]
    if (is.null(ch)) return(NULL)
    ch <- ch[ch$chrom == chrom, ]
    if (!nrow(ch)) NULL else ch
  })
  out[!vapply(out, is.null, logical(1))]
}

## Identical intervals give identical sequence, so dedup on the intervals.
.dedup <- function(lst) {
  if (!length(lst)) return(lst)
  keys <- vapply(lst, function(iv)
    paste0(iv$start, "-", iv$end, collapse = ","), character(1))
  lst[!duplicated(keys)]
}

## max_exons bounds how much UNOBSERVED splicing a window may assert. The
## junction itself is observed; every additional exon hop assumes a splice we
## have not seen in this sample. Reaching 200 nt takes about two hops at the
## median exon length, so a small cap costs little and makes the assumption
## explicit rather than incidental.

## `n_bases` of exonic sequence ENDING at genomic `coord`, walking LEFT.
## Returns a LIST of deduplicated interval tables, one per distinct structure.
flank_left <- function(idx, chrom, coord, n_bases,
                       max_exons = Inf, max_transcripts = Inf) {
  chs <- .chains(idx, idx$end_tx, chrom, coord, max_transcripts)
  if (is.null(chs)) return(NULL)
  out <- list()
  for (ch in chs) {
    i <- which(ch$eend == coord)[1]
    if (is.na(i)) next
    iv <- list(); need <- n_bases; first <- TRUE; hops <- 0L
    while (i >= 1 && need > 0 && hops < max_exons) {
      hi <- if (first) coord else ch$eend[i]
      lo <- max(ch$estart[i], hi - need + 1L)
      iv[[length(iv) + 1L]] <- list(start = lo, end = hi)
      need <- need - (hi - lo + 1L); i <- i - 1L; first <- FALSE
      hops <- hops + 1L
    }
    if (length(iv)) out[[length(out) + 1L]] <- data.table::rbindlist(iv)[order(start)]
  }
  if (!length(out)) return(NULL)
  .dedup(out)
}

## `n_bases` of exonic sequence STARTING at genomic `coord`, walking RIGHT.
flank_right <- function(idx, chrom, coord, n_bases,
                        max_exons = Inf, max_transcripts = Inf) {
  chs <- .chains(idx, idx$start_tx, chrom, coord, max_transcripts)
  if (is.null(chs)) return(NULL)
  out <- list()
  for (ch in chs) {
    i <- which(ch$estart == coord)[1]
    if (is.na(i)) next
    iv <- list(); need <- n_bases; first <- TRUE; hops <- 0L
    while (i <= nrow(ch) && need > 0 && hops < max_exons) {
      lo <- if (first) coord else ch$estart[i]
      hi <- min(ch$eend[i], lo + need - 1L)
      iv[[length(iv) + 1L]] <- list(start = lo, end = hi)
      need <- need - (hi - lo + 1L); i <- i + 1L; first <- FALSE
      hops <- hops + 1L
    }
    if (length(iv)) out[[length(out) + 1L]] <- data.table::rbindlist(iv)[order(start)]
  }
  if (!length(out)) return(NULL)
  .dedup(out)
}
