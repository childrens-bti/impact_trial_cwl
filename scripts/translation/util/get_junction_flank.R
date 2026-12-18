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
## walked, best-ranked first, and the caller deduplicates the results.

## One-time index.
##
## `coords` restricts the index to the transcripts the events can actually
## reach: a character vector of "chrom:coord" keys, one per junction boundary.
## Only a transcript with an exon boundary AT one of those coordinates can ever
## be returned, so the rest are dropped before any per-transcript work happens.
## Whole chains of the surviving transcripts are kept, because the walk steps
## outward through neighbouring exons. Pass NULL to index everything.
##
## Lookups are keyed binary searches, not scans: a scan over 1.5M exons costs
## ~15 ms per call, which is ~25 min over a 45k-junction set. An earlier version
## built hashed environments instead, which made every lookup fast but spent the
## time up front -- split() over ~250k transcripts plus list2env() over ~600k
## keys. data.table's secondary indices give the same O(log n) lookup with no
## build step beyond sorting.
build_exon_index <- function(gtf_file, mane_ids = character(0), coords = NULL) {
  ex <- rtracklayer::import(gtf_file, feature.type = "exon")
  d <- data.table::data.table(
    chrom  = as.character(GenomicRanges::seqnames(ex)),
    estart = GenomicRanges::start(ex),
    eend   = GenomicRanges::end(ex),
    tx     = as.character(ex$transcript_id))

  if (!is.null(coords) && length(coords)) {
    coords <- unique(coords)
    hit <- unique(d$tx[paste0(d$chrom, ":", d$eend)   %in% coords |
                       paste0(d$chrom, ":", d$estart) %in% coords])
    d <- d[tx %in% hit]          # FULL chains of the matching transcripts
  }
  if (!nrow(d)) stop("exon index is empty: no annotated exon boundary matches any junction")

  ## rank transcripts: MANE first, then longest chain -- orders the survey so a
  ## cap downstream keeps the best-supported structures
  rank <- d[, .(n = .N, mane = tx[1] %in% mane_ids), by = tx]
  ## Order deterministically. With no mane_ids every transcript ties on `mane`,
  ## and ties broken by incidental row order would make which structures survive
  ## a downstream cap depend on how the GTF happened to parse. Break on tx id.
  data.table::setorder(rank, -mane, -n, tx)
  rk <- stats::setNames(seq_len(nrow(rank)), rank$tx)

  ## Primary key (tx, estart): chain retrieval, already in genomic order.
  ## Secondary indices: boundary lookup by coordinate.
  data.table::setkeyv(d, c("tx", "estart"))
  data.table::setindexv(d, c("chrom", "eend"))
  data.table::setindexv(d, c("chrom", "estart"))

  ## Lazy per-transcript chain cache. Transcripts recur heavily across
  ## junctions -- a boundary carries a median of 8, and neighbouring junctions
  ## share them -- so the same chain is otherwise re-joined many times. Filling
  ## it on demand keeps the win without paying the upfront split() over every
  ## transcript that the hashed-environment version did.
  list(d = d, rk = rk, n_exons = nrow(d), n_tx = nrow(rank),
       cache = new.env(hash = TRUE, parent = emptyenv()))
}

## Transcripts with an exon ending (or starting) at `coord`, best-ranked first.
##
## NOTE THE ARGUMENT NAMES. data.table evaluates `i` with the table's own columns
## in scope, so a parameter called `chrom` or `tx` is shadowed by the COLUMN of
## that name and the lookup silently matches everything. Arguments here are
## deliberately named `q_chr` / `q_tx` so they cannot collide.
.tx_at <- function(idx, q_chr, q_coord, side) {
  on <- if (side == "end") c("chrom", "eend") else c("chrom", "estart")
  hits <- idx$d[list(q_chr, q_coord), on = on, nomatch = NULL][["tx"]]
  if (!length(hits)) return(character(0))
  hits <- unique(hits)
  hits[order(idx$rk[hits])]
}

## Collapse transcripts that give the SAME intervals. This is the cheap dedup --
## pure arithmetic, no sequence extraction -- and it must happen here, before the
## caller cross-products the two sides. A boundary can carry 123 transcripts but
## only ~15 distinct structures; without this the caller would extract sequence
## for every pairing (123 x 123 in the worst case) only to throw almost all of it
## away. The caller then does a second, stricter dedup on the junction-proximal
## SEQUENCE, which these intervals cannot capture.
.dedup <- function(lst) {
  if (length(lst) < 2L) return(lst)
  keys <- vapply(lst, function(iv)
    paste0(iv$start, "-", iv$end, collapse = ","), character(1))
  lst[!duplicated(keys)]
}

.chain_of <- function(idx, q_tx, q_chr) {
  ck <- paste0(q_tx, "@", q_chr)
  hit <- idx$cache[[ck]]
  if (!is.null(hit)) return(if (identical(hit, NA)) NULL else hit)
  ch <- idx$d[list(q_tx), on = "tx", nomatch = NULL]   # keyed: ordered by estart
  ## PAR genes appear on chrX and chrY. Subset with which() on an extracted
  ## vector rather than a data.table expression, which would shadow q_chr.
  keep <- which(ch[["chrom"]] == q_chr)
  if (!length(keep)) { assign(ck, NA, envir = idx$cache); return(NULL) }
  ch <- ch[keep, ]
  assign(ck, ch, envir = idx$cache)
  ch
}

## max_exons bounds how much UNOBSERVED splicing a window may assert. The
## junction itself is observed; every additional exon hop assumes a splice we
## have not seen in this sample. Reaching 200 nt takes about two hops at the
## median exon length, so a small cap costs little and makes the assumption
## explicit rather than incidental.

## `n_bases` of exonic sequence ENDING at genomic `coord`, walking LEFT.
## Returns a LIST of DISTINCT interval tables, best-ranked first.
flank_left <- function(idx, chrom, coord, n_bases,
                       max_exons = Inf, max_transcripts = Inf) {
  txs <- .tx_at(idx, chrom, coord, "end")
  if (!length(txs)) return(NULL)
  if (is.finite(max_transcripts)) txs <- utils::head(txs, max_transcripts)
  out <- list()
  for (tx in txs) {
    ch <- .chain_of(idx, tx, chrom); if (is.null(ch)) next
    i <- which(ch$eend == coord)[1]; if (is.na(i)) next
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
  txs <- .tx_at(idx, chrom, coord, "start")
  if (!length(txs)) return(NULL)
  if (is.finite(max_transcripts)) txs <- utils::head(txs, max_transcripts)
  out <- list()
  for (tx in txs) {
    ch <- .chain_of(idx, tx, chrom); if (is.null(ch)) next
    i <- which(ch$estart == coord)[1]; if (is.na(i)) next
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
