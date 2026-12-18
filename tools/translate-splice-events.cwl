
cwlVersion: v1.2
class: CommandLineTool

label: Translate splice events to peptides
doc: |
  Performs in silico translation of tumor-specific splice products

requirements:
  DockerRequirement:
    # TEMPORARY: throwaway tag for Cavatica testing of the wider-junction-flank
    # work. v1.3.0 does not contain util/get_junction_flank.R, and its copy of
    # 04-translate-splice-events.R does not accept --gencode_gtf / --max_exons /
    # --max_windows. REVERT to a released tag before merging.
    dockerPull: "pgc-images.sbgenomics.com/childrens-bti/somatic_event_translation_cwl:dev-wider-flank"
  InitialWorkDirRequirement:
    listing:
      - $(inputs.genome_fasta)
      - $(inputs.gencode_gtf)

baseCommand: [Rscript, --vanilla, /opt/somatic_event_translation/scripts/translation/04-translate-splice-events.R]

arguments:
  - prefix: --input
    valueFrom: $(inputs.tumor_specific_splice_products.path)
  - prefix: --sample_id
    valueFrom: $(inputs.output_basename)
  - prefix: --min_peptide_length
    valueFrom: $(inputs.min_peptide_length)
  - prefix: --n_flank_bases
    valueFrom: $(inputs.n_flank_bases)
  - prefix: --gencode_gtf
    valueFrom: $(inputs.gencode_gtf.basename)
  - prefix: --max_exons
    valueFrom: $(inputs.max_exons)
  - prefix: --max_windows
    valueFrom: $(inputs.max_windows)

inputs:
  output_basename:
    type: string
    doc: "Base name for output files (passed as sample_id to script)"
  
  tumor_specific_splice_products:
    type: File
    doc: "Tumor-specific splice products TSV from filter step"
  
  genome_fasta:
    type: File
    doc: "Reference genome FASTA"
  
  gencode_gtf:
    type: File
    doc: |
      GENCODE annotation GTF. Junction flanks are taken along the annotated exon
      chain rather than clamped at the adjacent exon boundary, so a wide
      --n_flank_bases is actually obtained instead of silently truncated.
  
  min_peptide_length:
    type: int
    default: 8
    doc: "Minimum peptide length"
  
  max_exons:
    type: int
    default: 3
    doc: |
      Maximum exons a flank may walk through per side. The junction is observed;
      every further hop assumes a splice not seen in this sample. Reaching
      200 nt takes ~2 hops at the median GENCODE exon length of 130 nt.
  
  max_windows:
    type: int
    default: 16
    doc: |
      Maximum distinct windows kept per junction. Several transcripts may share
      a boundary and differ downstream; all are surveyed, windows identical
      within 147 nt of the junction are collapsed, and the best-supported are
      kept up to this cap. 16 is the 95th percentile on GENCODE v39.
      n_windows_surveyed / n_windows_kept in the report record truncation.
  
  n_flank_bases:
    type: int
    default: 200
    doc: "Number of junction-flanking nucleotides. Must exceed the longest expected peptide; 20 was shorter than almost every LysC peptide."

outputs:
  splice_peptides:
    type: File
    outputBinding:
      glob: "$(inputs.output_basename)_tumor_specific_splice_event_peptides.fasta"
  
  junction_translation_report:
    type: File
    outputBinding:
      glob: "$(inputs.output_basename)-tumor-specific-splice-junction-translation-report.tsv"
  
  target_translation_report:
    type: File
    outputBinding:
      glob: "$(inputs.output_basename)-tumor-specific-splice-target-translation-report.tsv"
