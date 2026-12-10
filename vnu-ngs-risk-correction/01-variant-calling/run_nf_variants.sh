#!/usr/bin/env bash
# Run the proprietary Vieomics nf-variants pipeline (NOT committed here) on the
# reconstructed VNU amplicon panel, with fastVEP ACMG/AMP annotation + report.
# Output -> 01-variant-calling/results
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"                 # vnu-ngs-risk-correction
NF=/scratch/data/nf-variants                    # proprietary pipeline (reference only)
REF=/scratch/data/references/GRCh38_assembly38/Homo_sapiens_assembly38.fasta
BWA3_INDEX=/scratch/data/nf-variants/reference/bwa-mem3   # prebuilt BWA-MEM3 index (assembly38)

# fastVEP ACMG/AMP reference stack (shared, see docs/installation.md in nf-variants)
FASTVEP_GFF3=/scratch/data/fastvep_db/sources/Homo_sapiens.GRCh38.115.gff3
FASTVEP_SA=/scratch/data/fastvep_db/sa
CLINVAR=/scratch/data/fastvep_db/sources/clinvar.vcf.gz

SHEET="${1:-$HERE/samplesheet.csv}"
OUT="${2:-$HERE/results}"
PROFILE="${PROFILE:-docker}"
CALLER="${CALLER:-gatk}"
REPORT="${REPORT:-1}"       # 1 = fastVEP annotation + ACMG/AMP report

EXTRA=()
if [ "$REPORT" = "1" ]; then
  EXTRA+=(
    --fastvep_run true
    --fastvep_gff3 "$FASTVEP_GFF3"
    --fastvep_sa_dir "$FASTVEP_SA"
    --clinvar_vcf "$CLINVAR"
    --fastvep_acmg true
    --fastvep_pick true
    --fastvep_write_vcf true
  )
fi

mkdir -p "$OUT" "$ROOT/work"

nextflow run "$NF" -profile "$PROFILE" \
  -w "$ROOT/work" \
  --input "$SHEET" \
  --intervals "$HERE/panel.bed" \
  --panel_name "VNU_obesity_amplicon" \
  --panel_assay amplicon \
  --padding 100 \
  --fasta "$REF" \
  --fasta_fai "${REF}.fai" \
  --fasta_dict "${REF%.fasta}.dict" \
  --bwa3_index "$BWA3_INDEX" \
  --index_bwa3_reference false \
  --analysis_type germline \
  --caller "$CALLER" \
  --skip_markduplicates true \
  --run_bqsr false \
  --save_bam true \
  --min_variant_qual 30 \
  --min_variant_depth 10 \
  --homopolymer_filter true \
  --homopolymer_min_run 4 \
  --homopolymer_action drop_lowqual \
  "${EXTRA[@]}" \
  --outdir "$OUT" \
  -resume
