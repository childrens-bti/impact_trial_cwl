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
  make_option(c("--sample_id"), type = "character", default = NULL, help = "Sample ID to append to output file", metavar = "sample_id")
)
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser, args = commandArgs(trailingOnly = TRUE))
event_file <- opt$input
min_peptide_length <- opt$min_peptide_length
n_flank_bases <- opt$n_flank_bases
sample <- opt$sample_id

### Set directory paths
# Use current working directory (CWL stages files here)
# Outputs will be written directly to current directory

# Source utility functions from Docker image
source("/opt/somatic_event_translation/scripts/translation/util/get_seq.R")
source("/opt/somatic_event_translation/scripts/translation/util/translate_all_phases.R")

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
  
  # obtain junction intervals
  
  intervals <- list(
    up_jc = c("start" = ifelse(
      n_flank_bases > event$jc_up_coord - event$up_exon_start,
      event$up_exon_start,
      event$jc_up_coord - n_flank_bases),
      "end" = as.numeric(event$jc_up_coord)),
    down_jc = c("start" = as.numeric(event$jc_down_coord),
                "end" = ifelse(
                  n_flank_bases > event$down_exon_end - event$jc_down_coord,
                  event$down_exon_end,
                  event$jc_down_coord + n_flank_bases))
  )
  
  # obtain nucleotide sequences 
  seqs <- map(intervals, ~ get_seq(event$chr, .x["start"], .x["end"], event$strand))
  
  # get junction sequence
    if (strand == "+"){
      
      first_piece  <- seqs$up_jc
      second_piece <- seqs$down_jc
      
    } else if (strand == "-"){
      
      first_piece  <- seqs$down_jc
      second_piece <- seqs$up_jc
      
    }
    
    junction_seq <- xscat(first_piece, second_piece)
    
    ## Number of bases 5' of the junction IN THE ORIENTATION BEING TRANSLATED.
    ## get_seq has already reverse-complemented a minus-strand interval, so this
    ## is just the length of whichever piece is concatenated first. Deriving it
    ## from the same variable that builds junction_seq means the offset and the
    ## sequence cannot drift apart -- getting this backwards on the minus strand
    ## is the easiest mistake to make here, and it is silent.
    junction_nt <- length(first_piece)
  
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

