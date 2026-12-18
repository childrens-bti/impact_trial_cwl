
cwlVersion: v1.2
class: CommandLineTool

label: Translate splice events to peptides
doc: |
  Performs in silico translation of tumor-specific splice products

requirements:
  DockerRequirement:
    dockerPull: "pgc-images.sbgenomics.com/childrens-bti/somatic_event_translation_cwl:v1.3.0"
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
