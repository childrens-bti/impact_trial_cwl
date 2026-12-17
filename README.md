# Somatic Event Translation CWL Workflow

**Latest Release:** v1.3.0 (Stable)

This repository contains a Common Workflow Language (CWL) implementation of the somatic event translation pipeline (formerly `impact_trial_cwl`), which translates SNVs/indels, gene fusions and splice events into a sample-specific peptide FASTA.

## Pipeline Overview

The workflow performs tumor-specific peptide discovery from multiple genomic alterations:
- **SNVs and Indels** from MAF files
- **Gene fusions** from STAR-Fusion and Arriba
- **Alternative splicing events** from rMATS (SE, RI, A3SS, A5SS)

### Pipeline Steps

1. **Filter Splice Events** - Identify tumor-specific splice events relative to pre-computed GTEx matrices
2. **Translate SNVs** - Convert SNVs/Indels to peptide sequences
3. **Translate STAR-Fusion** - Generate peptides from STAR-Fusion predictions
4. **Translate Arriba Fusions** - Generate peptides from Arriba predictions
5. **Translate Splice Events** - Convert splice events to peptides
6. **Merge FASTAs** - Combine all peptide sequences
7. **Filter Against UniProt** - Remove peptides with 100% UniProt matches

**Note:** This workflow uses pre-computed GTEx junction and target matrices to avoid the memory-intensive matrix generation step (previously Step 1, requiring 65-70GB RAM)
.                                                                                                                                                                          
## Directory Structure

```
.
├── somatic-event-translation.cwl                      # Main workflow (7 steps)
├── params/
│   └── somatic-event-translation-inputs.yml           # Example input parameters
├── tools/
│   ├── filter-splice-events.cwl          # Step 1 CWL tool
│   ├── snv-translate.cwl                 # Step 2 CWL tool
│   ├── star-fusion-translate.cwl         # Step 3 CWL tool
│   ├── arriba-fusion-translate.cwl       # Step 4 CWL tool
│   ├── translate-splice-events.cwl       # Step 5 CWL tool
│   ├── merge-fasta.cwl                   # Step 6 CWL tool
│   └── filter-fasta.cwl                  # Step 7 CWL tool
├── scripts/
│   ├── splice-junction-filtering/
│   │   └── filter-splice-events.R
│   └── translation/
│       ├── 01-snv-translate.py
│       ├── 02-star-fusion-translate.py
│       ├── 03-arriba-fusion-translate.py
│       ├── 04-translate-splice-events.R
│       ├── 05-merge-fasta.sh
│       └── 06-filter-fasta.sh
├── data/                                  # Input data files
└── outputs/                               # Workflow outputs
```

## Requirements

- CWL runner (e.g., cwltool, toil-cwl-runner, or cromwell)
- Docker (for containerized execution)
- Input data files (see `data/` directory)

## Usage

### 1. Download Required Data

First, download all required reference and input data:

```bash
bash download_data.sh
```

### 2. Prepare Input Parameters

Edit `params/somatic-event-translation-inputs.yml` to specify your input files and parameters:

```yaml
# Sample output basenames
output_basename_rna: "BS_S6Q7NKA3_taskid"  # Base name for RNA-derived outputs (fusions, splicing)
output_basename_combined: "BS_1CZPVCXR_BS_S6Q7NKA3_taskid"  # Base name for final outputs (set equal to output_basename_rna for RNA-only runs)

# Pre-computed GTEx matrices (required)
gtex_se_junction_matrix:
  class: File
  path: ../data/gtex-se-junction-mat-raw.qs2
gtex_se_target_matrix:
  class: File
  path: ../data/gtex-se-target-mat-raw.qs2
# ... (see params/somatic-event-translation-inputs.yml for full example)

# Optional DNA inputs: include this block only when SNV translation is needed
output_basename_dna: "BS_1CZPVCXR_taskid"
maf_file:
  class: File
  path: ../data/your_sample.maf
ensembl_proteome:
  class: File
  path: ../data/Homo_sapiens.GRCh38.pep.all.fa.gz
refseq_proteome:
  class: File
  path: ../data/GCF_000001405.40_GRCh38.p14_protein.faa.gz
cds_file:
  class: File
  path: ../data/Homo_sapiens.GRCh38.cds.all.fa.gz

# RNA and splice inputs remain required
# ... (update other paths as needed)

# For RNA-only runs (DNA inputs omitted), set:
# output_basename_combined: "BS_S6Q7NKA3_taskid"  # same as output_basename_rna
```

### 3. Run the Workflow

Using cwltool:

```bash
cwltool --outdir outputs/patient_1 somatic-event-translation.cwl params/somatic-event-translation-inputs.yml
```

With additional options for temporary file management:

```bash
cwltool --leave-tmpdir --tmpdir-prefix ./.cwl-tmp/ --tmp-outdir-prefix ./.cwl-out/ \
    --outdir outputs/patient_1 somatic-event-translation.cwl params/somatic-event-translation-inputs.yml
```

## Outputs

The workflow produces:

### Primary Outputs

**File naming convention:** Uses `output_basename_rna` and `output_basename_combined` parameters for all runs, plus `output_basename_dna` when the optional SNV path is enabled. For RNA-only runs (DNA inputs omitted), set `output_basename_combined` equal to `output_basename_rna`.

Example with `output_basename_dna="BS_1CZPVCXR_taskid"`, `output_basename_rna="BS_S6Q7NKA3_taskid"`, and `output_basename_combined="BS_1CZPVCXR_BS_S6Q7NKA3_taskid"` when SNV translation is enabled:

- **final_filtered_fasta** (`BS_1CZPVCXR_BS_S6Q7NKA3_taskid_tumor_specific_filtered.fasta`) 
  - Tumor-specific peptides with 100% UniProt matches removed
  - Output from Step 7 filtering
  
- **merged_unfiltered_fasta** (`BS_1CZPVCXR_BS_S6Q7NKA3_taskid_all_peptides_merged.fasta`)
  - Combined peptides from all sources (SNVs, STAR-Fusion, Arriba, splice events)
  - Output from Step 6 (before UniProt filtering)
  
- **match_report** (`BS_1CZPVCXR_BS_S6Q7NKA3_taskid_uniprot_match_report.tsv`)
  - Per-peptide result of the exact-match check against the UniProt canonical proteome
  - Tab-separated format: peptide_id, peptide, in_uniprot (yes/no)
  
- **full_matches** (`BS_1CZPVCXR_BS_S6Q7NKA3_taskid_uniprot_full_matches.txt`)
  - List of peptide IDs whose full sequence occurs exactly in a UniProt canonical protein
  - These peptides are excluded from the final filtered FASTA

### Intermediate Outputs

- **tumor_specific_splice_products** - Filtered tumor-specific splice events TSV
- **splice_junction_translation_report** - Translation report for splice junctions
- **splice_target_translation_report** - Translation report for splice targets

All outputs are written directly to the specified output directory (e.g., `outputs/patient_1/`).

## Input Requirements

### Required Files

1. **Pre-computed GTEx Matrices** (6 files)
   - SE junction matrix: `gtex-se-junction-mat-raw.qs2`
   - SE target matrix: `gtex-se-target-mat-raw.qs2`
   - RI junction matrix: `gtex-ri-junction-mat-raw.qs2`
   - RI target matrix: `gtex-ri-target-mat-raw.qs2`
   - A3SS junction matrix: `gtex-a3ss-junction-mat-raw.qs2`
   - A5SS junction matrix: `gtex-a5ss-junction-mat-raw.qs2`

2. **GTEx Reference Data**
   - Fusion normals (STAR and Arriba)
   - annoFuse filter file

3. **Tumor Data**
  - Somatic MAF file (optional; required only for SNV translation)
   - Fusion predictions (STAR-Fusion and Arriba)
   - rMATS junction count files (SE, RI, A3SS, A5SS)

4. **Reference Genomes/Proteomes**
   - GRCh38 primary assembly FASTA
   - GENCODE GTF annotation (e.g., gencode.v39.primary_assembly.annotation.gtf.gz)
  - Ensembl proteome FASTA (required only for SNV translation)
  - RefSeq proteome FASTA (required only for SNV translation)
  - CDS reference FASTA (required only for SNV translation)
   - UniProt canonical proteome FASTA

### Parameters

- `output_basename_dna` - Optional base name for DNA-derived output files (SNVs). Required only when `maf_file` is provided. Example: `BS_1CZPVCXR_taskid`
- `output_basename_rna` - Base name for RNA-derived output files (fusions, splice events). Used in intermediate output filenames. Example: `BS_S6Q7NKA3_taskid`
- `output_basename_combined` - Base name for final merged/filtered FASTA outputs. Used in final output filenames. Use `BS_1CZPVCXR_BS_S6Q7NKA3_taskid` for DNA+RNA runs, and set equal to `output_basename_rna` for RNA-only runs.
- `min_peptide_length` - Minimum amino acid length (default: 8)
- `n_flank_bases` - Flanking nucleotides for splice junctions (default: 20)

## Docker Image

The workflow uses a unified Docker image containing all required dependencies:
- **Image:** `pgc-images.sbgenomics.com/childrens-bti/somatic_event_translation_cwl:v1.3.0`
- **Base:** `rocker/tidyverse:4.4.0`
- **Includes:** R packages (tidyverse, qs2, Biostrings, rtracklayer, optparse), Python 3.10, rpg 2.0.3, NCBI BLAST+, bedtools, samtools, seqkit

## Development

### Adding New Tools

1. Create a new CWL CommandLineTool in `tools/`
2. Update the main workflow in `somatic-event-translation.cwl`
3. Add corresponding script files in `scripts/`

### Testing

Test individual tools:

```bash
cwltool tools/snv-translate.cwl test-inputs.yml
```

Validate workflow:

```bash
cwltool --validate somatic-event-translation.cwl
```

## License

See LICENSE file for details.
