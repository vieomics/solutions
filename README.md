# vieomics/solutions

A collection of reproducible, small-data bioinformatics solutions. Each
solution is self-contained in its own folder, with its own README, environment,
scripts and write-up. The examples are designed to finish quickly on a laptop,
so they can be used as blog companions and teaching exercises.

| Solution | What it covers |
|---|---|
| [read-qc-fastqc](read-qc-fastqc/) | Generate a small FASTQ, inspect it with FastQC, and aggregate the report with MultiQC. |
| [read-trimming-fastp](read-trimming-fastp/) | Adapter and quality trimming with fastp on generated reads. |
| [multiqc-reporting](multiqc-reporting/) | Read a MultiQC report built from fastp output. |
| [coverage-mosdepth](coverage-mosdepth/) | Mean depth and breadth of coverage with mosdepth on a tiny BAM. |
| [duplication-markdup](duplication-markdup/) | Duplicate marking with samtools on a SAM with a known duplicate rate. |
| [assembly-qc-quast](assembly-qc-quast/) | Assembly QC with QUAST on a small reference and draft. |
| [annotation-prokka](annotation-prokka/) | Annotate a small contig with Prokka. |
| [kmer-counting](kmer-counting/) | Count k-mers in a short sequence with a Python script. |
| [samplesheet-validation](samplesheet-validation/) | Validate a samplesheet and catch duplicate, missing and blank fields. |
| [seqkit-16s-stats](seqkit-16s-stats/) | 16S length and N50 statistics with seqkit. |
| [stats-simulations](stats-simulations/) | FDR, power, compositional, confounding and batch-effect simulations. |
| [fundamental-metrics](fundamental-metrics/) | Ten tiny scripts for FASTQ format, Phred scores, GC, insert size, MAPQ, N50, VAF and read groups. |
| [python-for-biologists](python-for-biologists/) | Stream a FASTQ and compute per-read GC in Python. |
| [shell-basics](shell-basics/) | Summarise a small TSV with shell loops and awk. |
| [unix-pipes-streaming](unix-pipes-streaming/) | Stream a FASTQ through gzip and awk without intermediate files. |
| [nextflow-dsl2-example](nextflow-dsl2-example/) | A two-process Nextflow DSL2 pipeline. |
| [git-version-control](git-version-control/) | Build a throwaway Git history with a branch and a merge. |
| [variant-calling-bcftools](variant-calling-bcftools/) | Call a SNP with bcftools on a synthetic reference and reads. |
| [clinical-variant-examples](clinical-variant-examples/) | Tiny VCF/TSV exercises for rare-disease filtering, trio inheritance, CNV, PGx, annotation and database evidence. |
| [metagenomics-16s-mag](metagenomics-16s-mag/) | Toy 16S assignment, PICRUSt-like prediction, contig binning and MAG quality checks. |
| [metagenomics-functional](metagenomics-functional/) | Toy functional profiling: shotgun vs amplicon, HUMAnN pathways, AMR, VFDB, KEGG and pangenomes. |
| [single-cell-examples](single-cell-examples/) | Small count matrix for scRNA QC, normalisation, clustering, annotation, spatial maps and doublets. |
| [repeat-expansion-igv](repeat-expansion-igv/) | Inspect repeat expansions and MSI loci in IGV Web with streamed GIAB alignments. |
| [hbv-genome-short-read-analysis](hbv-genome-short-read-analysis/) | Reproducible whole-genome analysis of five Illumina HBV runs from PRJNA659786 plus ten curated GenBank references: nf-core/viralrecon, circular-genome mapping, MAFFT, IQ-TREE 2, recombination screening, overlapping-ORF variant annotation, figures and summary tables. |
| [ndm-truncation-reanalysis](ndm-truncation-reanalysis/) | Read-level reanalysis of the reported `blaNDM` truncations in Dung et al. (2025), *Annals of Clinical Microbiology and Antimicrobials* — [doi:10.1186/s12941-025-00818-3](https://doi.org/10.1186/s12941-025-00818-3). Includes `nf-core/bacass` assembly and a per-sample OmicsLab job workflow. |

## Layout

```text
solutions/
├── README.md
├── read-qc-fastqc/
│   ├── README.md
│   ├── bin/
│   ├── pixi.toml
│   └── pixi.lock
├── ...
├── hbv-genome-short-read-analysis/
└── ndm-truncation-reanalysis/
```

Every example uses [pixi](https://pixi.sh) for its environment. Generated
outputs (`results/`, `work/`, `.pixi/`) are git-ignored; the repository holds
code, inputs and reference tables, not large outputs.

## Adding a solution

1. Create a folder named after the question or dataset, for example
   `some-new-analysis/`.
2. Give it a `README.md` that states the question, the data, and the exact
   reproduction steps.
3. Keep the environment with the solution (`pixi.toml`, `pixi.lock`), not at
   the repository root.
4. Prefer generated or tiny public data. A reader should be able to finish the
   example on a laptop.
5. Put long-form write-ups and figures in `docs/`.
6. Keep generated outputs (`results/`, `work/`, `.pixi/`) out of git.

The root `.gitignore` covers the common generated paths for every solution;
each solution may add its own `.gitignore` for local exceptions.
