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
## Lookups are hashed, not scanned: with 1.5M exons a data.table scan per call
## costs ~15 ms, which is ~25 min over a 45k-junction set.

## One-time index. mane_ids is optional and only breaks ties between transcripts.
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

  ## rank transcripts: MANE first, then longest chain -- used to break ties
  rank <- d[, .(n = .N, mane = any(mane)), by = tx]
  data.table::setorder(rank, -mane, -n)
  rank[, r := .I]
  rk <- setNames(rank$r, rank$tx)

  ## hash: "chrom:coord" -> best transcript with an exon ENDING / STARTING there
  best <- function(key, txv) {
    o <- order(rk[txv])
    key <- key[o]; txv <- txv[o]
    keep <- !duplicated(key)
    e <- new.env(hash = TRUE, parent = emptyenv(), size = sum(keep) * 2L)
    mapply(assign, key[keep], txv[keep], MoreArgs = list(envir = e))
    e
  }
  list(by_tx    = by_tx,
       end_tx   = best(paste0(d$chrom, ":", d$eend),   d$tx),
       start_tx = best(paste0(d$chrom, ":", d$estart), d$tx),
       n_exons  = nrow(d))
}

.chain <- function(idx, env, chrom, coord) {
  tx <- mget(paste0(chrom, ":", coord), envir = env, ifnotfound = list(NULL))[[1]]
  if (is.null(tx)) return(NULL)
  ch <- idx$by_tx[[tx]]
  if (is.null(ch)) return(NULL)
  ch[ch$chrom == chrom, ]
}

## `n_bases` of exonic sequence ENDING at genomic `coord`, walking LEFT.
flank_left <- function(idx, chrom, coord, n_bases) {
  ch <- .chain(idx, idx$end_tx, chrom, coord)
  if (is.null(ch)) return(NULL)
  i <- which(ch$eend == coord)[1]
  if (is.na(i)) return(NULL)
  out <- list(); need <- n_bases; first <- TRUE
  while (i >= 1 && need > 0) {
    hi <- if (first) coord else ch$eend[i]
    lo <- max(ch$estart[i], hi - need + 1L)
    out[[length(out) + 1L]] <- list(start = lo, end = hi)
    need <- need - (hi - lo + 1L); i <- i - 1L; first <- FALSE
  }
  data.table::rbindlist(out)[order(start)]
}

## `n_bases` of exonic sequence STARTING at genomic `coord`, walking RIGHT.
flank_right <- function(idx, chrom, coord, n_bases) {
  ch <- .chain(idx, idx$start_tx, chrom, coord)
  if (is.null(ch)) return(NULL)
  i <- which(ch$estart == coord)[1]
  if (is.na(i)) return(NULL)
  out <- list(); need <- n_bases; first <- TRUE
  while (i <= nrow(ch) && need > 0) {
    lo <- if (first) coord else ch$estart[i]
    hi <- min(ch$eend[i], lo + need - 1L)
    out[[length(out) + 1L]] <- list(start = lo, end = hi)
    need <- need - (hi - lo + 1L); i <- i + 1L; first <- FALSE
  }
  data.table::rbindlist(out)[order(start)]
}
