## Translate a junction window in all three phases.
##
## junction_nt = NULL (default) reproduces the original behaviour: translate from
## the window's 5' edge and truncate at the first stop codon. That is correct for
## a NARROW window and for non-junction events (a target region has no junction
## to anchor on), so the second call site in 04-translate-splice-events.R keeps
## the default.
##
## For a WIDE window it fails. Random sequence hits a stop roughly every 21
## codons, so a +/-200 nt window -- whose upstream flank alone is ~67 codons --
## usually stops before reaching the junction, and the entry never spans the
## event it exists to represent. Measured on the tumor-enriched junction set,
## only 10.6% of +/-200 nt peptides spanned the junction, at the same rate in
## all three frames.
##
## Passing junction_nt (the number of window bases 5' of the junction, in the
## orientation being translated) instead keeps the ORF segment that CONTAINS the
## junction: translate the frame, split at stops, and return the piece spanning
## the junction position.
translate_all_phases <- function(dna_seq, coord_str, gene, junction_nt = NULL) {
  lapply(0:2, function(f) {
    # skip if sequence is too short to apply phase offset
    if (nchar(dna_seq) <= f) return(AAStringSet())
    s <- if (f > 0) subseq(dna_seq, start = f + 1) else dna_seq
    n <- length(s)
    if (n >= 3) {
      # translate() warns and drops a trailing partial codon; trim it explicitly
      if (n %% 3 != 0) s <- subseq(s, start = 1, end = n - (n %% 3))
      aa <- as.character(translate(s, if.fuzzy.codon = "X", no.init.codon = TRUE))
    } else {
      aa <- ""
    }

    jx_in_pep <- NA_integer_
    if (is.null(junction_nt)) {
      keep <- sub("\\*.*", "", aa)                       # original behaviour
    } else if (!nzchar(aa)) {
      keep <- ""
    } else {
      ## residues lying entirely 5' of the junction, in frame coordinates
      jx_res <- floor((junction_nt - f) / 3)
      parts  <- strsplit(aa, "*", fixed = TRUE)[[1]]
      if (!length(parts)) {
        keep <- ""
      } else {
        ## each stop consumes one residue position, hence the +1
        ends   <- cumsum(nchar(parts) + 1L)
        starts <- c(1L, utils::head(ends, -1L) + 1L)
        last   <- starts + nchar(parts) - 1L
        hit    <- which(starts <= jx_res + 1L & last >= jx_res)
        if (length(hit)) {
          keep <- parts[hit[1]]
          ## position WITHIN the returned peptide: number of residues 5' of the
          ## junction. The peptide spans the junction iff 0 < JX < length.
          jx_in_pep <- as.integer(jx_res - starts[hit[1]] + 1L)
        } else {
          keep <- ""
        }
      }
    }

    aa_seq <- AAStringSet(keep)
    nm <- glue::glue("{coord_str}_{gene}_phase{f}")
    ## JX goes in the FASTA DESCRIPTION (after the first space) so the sequence
    ## ID is unchanged: `seqkit grep` in 06-filter-fasta.sh matches on the ID,
    ## and every existing header parser keeps working.
    if (!is.na(jx_in_pep)) nm <- glue::glue("{nm} JX={jx_in_pep}")
    names(aa_seq) <- nm
    return(aa_seq)
  })
}
