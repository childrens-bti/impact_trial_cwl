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
  make_option(c("--gencode_gtf"), type = "character", default = NULL, help = "GENCODE annotation GTF. When given, junction flanks are taken along the annotated exon chain instead of being clamped at the adjacent exon boundary. Without it the script falls back to clamping, which truncates any flank wider than the adjacent exon. [default %default]", metavar = "gencode_gtf")
)
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser, args = commandArgs(trailingOnly = TRUE))
event_file <- opt$input
min_peptide_length <- opt$min_peptide_length
n_flank_bases <- opt$n_flank_bases
sample <- opt$sample_id
gencode_gtf <- opt$gencode_gtf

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

### Exon index for exon-aware flanking.
## Built once: hashed lookup, because a per-call data.table scan over 1.5M exons
## costs ~15 ms, which is tens of minutes over a large event set.
exon_idx <- NULL
if (!is.null(gencode_gtf)) {
  if (!file.exists(gencode_gtf)) stop("--gencode_gtf not found: ", gencode_gtf)
  message("building exon index from ", gencode_gtf)
  exon_idx <- build_exon_index(gencode_gtf)
  message("  exons indexed: ", exon_idx$n_exons)
} else {
  warning("--gencode_gtf not supplied: junction flanks will be CLAMPED at the ",
          "adjacent exon boundary. Any --n_flank_bases wider than that exon is ",
          "silently truncated (median GENCODE v39 exon is 130 nt).",
          call. = FALSE, immediate. = TRUE)
}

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

peptide_list <- list()

junction_report_log <- tibble(event = junctions$coordinates,
                     type = junctions$type,
                     strand = junctions$strand,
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
  L <- NULL; R <- NULL
  if (!is.null(exon_idx)) {
    L <- flank_left (exon_idx, event$chr, event$jc_up_coord,   n_flank_bases + 1L)
    R <- flank_right(exon_idx, event$chr, event$jc_down_coord, n_flank_bases + 1L)
  }
  # No annotated exon boundary matches (a novel donor/acceptor), or no GTF was
  # given: fall back to the original clamped interval.
  if (is.null(L)) L <- data.frame(start = max(event$up_exon_start,
                                              event$jc_up_coord - n_flank_bases),
                                  end = as.numeric(event$jc_up_coord))
  if (is.null(R)) R <- data.frame(start = as.numeric(event$jc_down_coord),
                                  end = min(event$down_exon_end,
                                            event$jc_down_coord + n_flank_bases))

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
  len_L <- sum(as.integer(L$end) - as.integer(L$start) + 1L)
  len_R <- sum(as.integer(R$end) - as.integer(R$start) + 1L)

  junction_seq_plus <- xscat(grab(L), grab(R))
  junction_seq <- if (strand == "+") junction_seq_plus else
                  reverseComplement(junction_seq_plus)

  ## Bases 5' of the junction IN THE TRANSLATED ORIENTATION. On the minus strand
  ## the window is reverse-complemented, so the right-hand genomic flank comes
  ## first and the junction offset is len_R, not len_L. Getting this backwards
  ## is silent and wrong.
  junction_nt <- if (strand == "+") len_L else len_R
  
  # define variable to tally number of incl and skip peptides translated and passing filter
  peptide_ct = 0
  
  # translate in three phases
  peptides <- translate_all_phases(junction_seq,
                                   coord_str = coord_str,
                                   gene = gene,
                                   junction_nt = junction_nt)
  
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

