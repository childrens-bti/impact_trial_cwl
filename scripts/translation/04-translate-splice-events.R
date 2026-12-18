# Tumor-specific splice product translation
#
# Ryan Corbett / Bicna Song
#
# July 2025

# This script performs in silico translation of tumor-specific splice products in an ORF-unaware manner to retain the maximum number of potentially translated peptides that meet a specified AA length threshold. 

### Load packages
library(tidyverse)
library(Biostrings)
library(rtracklayer)
library(GenomicFeatures)
library(glue)
library(optparse)

### Parse command-line options
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = NULL, help = "tumor-specific splice event file", metavar = "input"),
  make_option(c("--min_peptide_length"), type = "integer", default = 8, help = "Minimum peptide length [default %default]", metavar = "length"),
  make_option(c("--n_flank_bases"), type = "integer", default = 200, help = "Number of junction-flanking nucleotides to retain for translation. Must exceed the longest expected peptide: a junction-spanning peptide is only searchable if the whole peptide fits inside the window. LysC peptides run to a median 22 aa (66 nt), so 20 captured almost none. [default %default]", metavar = "n_flank_bases"),
  make_option(c("--sample_id"), type = "character", default = NULL, help = "Sample ID to append to output file", metavar = "sample_id"),
  make_option(c("--gencode_gtf"), type = "character", default = NULL, help = "GENCODE annotation GTF. When given, junction flanks are taken along the annotated exon chain instead of being clamped at the adjacent exon boundary. Without it the script falls back to clamping, which truncates any flank wider than the adjacent exon. [default %default]", metavar = "gencode_gtf"),
  make_option(c("--max_exons"), type = "integer", default = 3, help = "Maximum exons a flank may walk through per side. The junction is observed; every further hop assumes a splice not seen in this sample. Reaching 200 nt takes ~2 hops at the median exon length. [default %default]", metavar = "max_exons"),
  make_option(c("--max_windows"), type = "integer", default = 16, help = "Maximum distinct windows kept per junction after deduplication. Several transcripts may share a junction boundary and differ downstream; all are surveyed, identical windows collapsed, and the best-ranked kept up to this cap. 16 is the 95th percentile of the per-junction distribution on GENCODE v39, so ~5% of junctions truncate; n_windows_surveyed/n_windows_kept in the report record when. [default %default]", metavar = "max_windows")
)
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser, args = commandArgs(trailingOnly = TRUE))
event_file <- opt$input
min_peptide_length <- opt$min_peptide_length
n_flank_bases <- opt$n_flank_bases
sample <- opt$sample_id
gencode_gtf <- opt$gencode_gtf
max_exons <- opt$max_exons
max_windows <- opt$max_windows

## Longest peptide a search will identify. Sets how far from the junction a
## difference can still matter, and so the region windows are deduplicated on.
MAX_PEPTIDE_AA <- 50L
PROX_NT <- 3L * (MAX_PEPTIDE_AA - 1L)   # 147 nt

### Set directory paths
# Use current working directory (CWL stages files here)
# Outputs will be written directly to current directory

# Source utility functions from Docker image
source("/opt/somatic_event_translation/scripts/translation/util/get_seq.R")
source("/opt/somatic_event_translation/scripts/translation/util/translate_all_phases.R")
source("/opt/somatic_event_translation/scripts/translation/util/get_junction_flank.R")

### Input genome and output (file staged in current directory by CWL)
genome_fa <- "GRCh38.primary_assembly.genome.fa.gz"
output_fasta <- glue::glue("{sample}_tumor_specific_splice_event_peptides.fasta")

genome <- readDNAStringSet(genome_fa)
names(genome) <- sub(" .*$", "", names(genome))

### Load files
events <- read_tsv(event_file, col_types = cols()) %>%
  dplyr::filter(chr %in% names(genome))

# filter for splice event junctions
junctions <- events %>%
  dplyr::filter(type == "junction") %>%
  dplyr::mutate(
    # split junction coordinates
    chr = unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[1])),
    up_exon_start = as.numeric(unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[2]))),
    jc_up_coord = as.numeric(unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[3]))),
    jc_down_coord = as.numeric(unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[4]))),
    down_exon_end = as.numeric(unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[5])))
  ) %>%
  dplyr::mutate(up_exon_start = up_exon_start + 1,
                jc_down_coord = jc_down_coord + 1)

set.seed(123)

### Translate junctions to peptides 

### Exon index for exon-aware flanking.
## Built AFTER the junctions are parsed so it can be restricted to the
## coordinates actually in play. Only a transcript with an exon boundary at one
## of these can ever be walked, so indexing the whole annotation does work that
## is thrown away.
exon_idx <- NULL
if (!is.null(gencode_gtf)) {
  if (!file.exists(gencode_gtf)) stop("--gencode_gtf not found: ", gencode_gtf)
  message("building exon index from ", gencode_gtf)
  jc_coords <- unique(c(paste0(junctions$chr, ":", junctions$jc_up_coord),
                        paste0(junctions$chr, ":", junctions$jc_down_coord)))
  exon_idx <- build_exon_index(gencode_gtf, coords = jc_coords)
  message("  junction boundaries: ", length(jc_coords),
          " | transcripts retained: ", exon_idx$n_tx,
          " | exons indexed: ", exon_idx$n_exons)
} else {
  warning("--gencode_gtf not supplied: junction flanks will be CLAMPED at the ",
          "adjacent exon boundary. Any --n_flank_bases wider than that exon is ",
          "silently truncated (median GENCODE v39 exon is 130 nt).",
          call. = FALSE, immediate. = TRUE)
}

peptide_list <- list()

## n_windows_surveyed vs n_windows_kept makes the --max_windows cap AUDITABLE.
## A cap that silently discards structures is the same failure this module just
## removed at the exon boundary; recording both numbers means truncation is
## visible per junction instead of having to be inferred.
junction_report_log <- tibble(event = junctions$coordinates,
                     type = junctions$type,
                     strand = junctions$strand,
                     n_windows_surveyed = rep(0, nrow(junctions)),
                     n_windows_kept = rep(0, nrow(junctions)),
                     n_jc_peptides = rep(0, nrow(junctions)))

for (i in 1:nrow(junctions)) {
  event <- junctions[i, ]
  chr <- as.character(event$chr)
  strand <- as.character(event$strand)
  coord_str <- event$coordinates
  gene <- as.character(event$geneSymbol)
  
  # obtain junction intervals, walking the annotated exon chain outward from each
  # junction boundary. The original intervals were INCLUSIVE of the junction
  # coordinate -- [jc_up_coord - n_flank_bases, jc_up_coord] is n_flank_bases + 1
  # bases -- so request n_flank_bases + 1 here. Asking for exactly n_flank_bases
  # takes one base fewer per side, which shifts the reading frame and changes
  # every peptide.
  # Each side returns a LIST of distinct structures, because several transcripts
  # may share the boundary and differ downstream.
  L_set <- NULL; R_set <- NULL
  if (!is.null(exon_idx)) {
    L_set <- flank_left (exon_idx, event$chr, event$jc_up_coord,   n_flank_bases + 1L,
                         max_exons = max_exons)
    R_set <- flank_right(exon_idx, event$chr, event$jc_down_coord, n_flank_bases + 1L,
                         max_exons = max_exons)
  }
  # No annotated exon boundary matches (a novel donor/acceptor), or no GTF was
  # given: fall back to the original clamped interval.
  if (is.null(L_set)) L_set <- list(data.frame(
    start = max(event$up_exon_start, event$jc_up_coord - n_flank_bases),
    end   = as.numeric(event$jc_up_coord)))
  if (is.null(R_set)) R_set <- list(data.frame(
    start = as.numeric(event$jc_down_coord),
    end   = min(event$down_exon_end, event$jc_down_coord + n_flank_bases)))

  # Cross-product the two sides. A NOVEL junction is precisely one that no single
  # annotated transcript contains -- its donor comes from one transcript's exon
  # end and its acceptor from another's exon start -- so pairing sides by
  # transcript would fail exactly where this matters. Pair every left structure
  # with every right one and let the sequence-level dedup below collapse the
  # repeats.
  ## Both sides arrive best-ranked first, so order the pairings by how
  ## well-supported BOTH sides are -- max(li, ri), tie-broken on li + ri. A naive
  ## nested loop would exhaust every right-hand structure against the best left
  ## one before trying the second-best left at all, so when the cap bites it
  ## would keep a lopsided set.
  grid <- expand.grid(li = seq_along(L_set), ri = seq_along(R_set))
  grid <- grid[order(pmax(grid$li, grid$ri), grid$li + grid$ri), , drop = FALSE]
  pairs <- lapply(seq_len(nrow(grid)), function(k)
    list(L = L_set[[grid$li[k]]], R = R_set[[grid$ri[k]]]))

  # Extract every piece on the PLUS strand, concatenate in genomic order, and
  # reverse-complement ONCE at the end. get_seq() reverse-complements a single
  # interval, which was fine when each side WAS a single interval; now that a
  # side can span several exons, reverse-complementing each piece and then
  # concatenating would silently reorder the exons.
  grab <- function(iv) {
    if (!event$chr %in% names(genome)) return(DNAString(""))   # same guard as get_seq()
    do.call(xscat, lapply(seq_len(nrow(iv)), function(k)
      subseq(genome[[event$chr]], start = as.integer(iv$start[k]),
             end = as.integer(iv$end[k]))))
  }
  windows <- lapply(pairs, function(pr) {
    len_L <- sum(as.integer(pr$L$end) - as.integer(pr$L$start) + 1L)
    len_R <- sum(as.integer(pr$R$end) - as.integer(pr$R$start) + 1L)
    seq_plus <- xscat(grab(pr$L), grab(pr$R))
    js <- if (strand == "+") seq_plus else reverseComplement(seq_plus)
    ## Bases 5' of the junction IN THE TRANSLATED ORIENTATION. On the minus
    ## strand the window is reverse-complemented, so the right-hand genomic
    ## flank comes first and the junction offset is len_R, not len_L. Getting
    ## this backwards is silent and wrong.
    list(seq = js, junction_nt = if (strand == "+") len_L else len_R)
  })

  ## Dedup on the JUNCTION-PROXIMAL sequence. A peptide that spans the junction
  ## is at most MAX_PEPTIDE_AA long, so it reaches at most MAX_PEPTIDE_AA - 1
  ## residues from the junction. Two windows differing only BEYOND that distance
  ## cannot produce a different junction-spanning peptide -- they differ solely
  ## in peptides that fail the JX span test and would be discarded anyway.
  ## Deduping on the whole window therefore keeps structures that are identical
  ## for every purpose this FASTA serves: measured on GENCODE v39 it inflates
  ## the per-junction cross-product tail from 217 to 915.
  prox <- function(w) {
    sq <- as.character(w$seq); n <- nchar(sq)
    substr(sq, max(1L, w$junction_nt - PROX_NT + 1L), min(n, w$junction_nt + PROX_NT))
  }
  windows <- windows[!duplicated(vapply(windows, prox, character(1)))]

  n_surveyed <- length(windows)
  if (n_surveyed > max_windows) windows <- windows[seq_len(max_windows)]
  junction_report_log$n_windows_surveyed[i] <- n_surveyed
  junction_report_log$n_windows_kept[i]     <- length(windows)
  
  # define variable to tally number of incl and skip peptides translated and passing filter
  peptide_ct = 0
  
  # translate in three phases
  peptides <- unlist(lapply(seq_along(windows), function(j) {
    w  <- windows[[j]]
    ## Keep the original ID when the survey found a single structure, so
    ## existing headers are unchanged; disambiguate only when there are several.
    cs <- if (length(windows) == 1L) coord_str else glue::glue("{coord_str}_w{j}")
    translate_all_phases(w$seq, coord_str = cs, gene = gene,
                         junction_nt = w$junction_nt)
  }), recursive = FALSE)
  
  # filter for min peptide length
  filtered_peptides <- peptides %>%
    map(~ .x[width(.x) >= min_peptide_length]) %>%
    keep(~ length(.x) > 0)
  
  # add peptides to list
  peptide_list <- c(peptide_list, filtered_peptides)
  
  # get number of peptides for jc 
  peptide_ct = length(filtered_peptides)

  # add peptide n to report log
  junction_report_log$n_jc_peptides[i] <- peptide_ct
  
} 


# filter for splice event targets
targets <- events %>%
  dplyr::filter(type != "junction") %>%
  dplyr::mutate(
    # split junction coordinates
    chr = unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[1])),
    target_start = as.numeric(unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[2]))),
    target_end = as.numeric(unlist(lapply(str_split(coordinates, ":|-|_"), function(x) x[3])))
  ) %>%
  dplyr::mutate(target_start = target_start + 1,
                target_end = target_end + 1)


### Translate targets to peptides 
target_report_log <- tibble(event = targets$coordinates,
                              type = targets$type,
                              strand = targets$strand,
                              n_tgt_peptides = rep(0, nrow(targets)))

for (i in 1:nrow(targets)) {
  event <- targets[i, ]
  chr <- as.character(event$chr)
  strand <- as.character(event$strand)
  coord_str <- event$coordinates
  gene <- as.character(event$geneSymbol)
  
  # obtain junction intervals
  
  intervals <- list(
    target = c("start" = event$target_start,
               "end" = event$target_end)
  )
  
  # obtain nucleotide sequences 
  seq <- map(intervals, ~ get_seq(event$chr, .x["start"], .x["end"], event$strand))
  
  # get junction sequence
  if (strand == "+"){

    target_seq <- xscat(seq$target)

  } else if (strand == "-"){

    target_seq <- xscat(seq$target)

  }
  
  # define variable to tally number of incl and skip peptides translated and passing filter
  peptide_ct = 0
  
  # translate in three phases
  peptides <- translate_all_phases(target_seq,
                                   coord_str = coord_str,
                                   gene = gene)
  
  # filter for min peptide length
  filtered_peptides <- peptides %>%
    map(~ .x[width(.x) >= min_peptide_length]) %>%
    keep(~ length(.x) > 0)
  
  # add peptides to list
  peptide_list <- c(peptide_list, filtered_peptides)
  
  # get number of peptides for jc 
  peptide_ct = length(filtered_peptides)
  
  # add peptide n to report log
  target_report_log$n_tgt_peptides[i] <- peptide_ct
  
} 

# Merge junction- and target-derived peptides, and write to output
peptides <- do.call(c, peptide_list)
writeXStringSet(peptides, filepath = output_fasta, format = "fasta")

write_tsv(junction_report_log,
          glue::glue("{sample}-tumor-specific-splice-junction-translation-report.tsv"))
write_tsv(target_report_log,
          glue::glue("{sample}-tumor-specific-splice-target-translation-report.tsv"))

# Session info

sessionInfo()

