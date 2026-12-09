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
| [pa-st1971-amr-reanalysis](pa-st1971-amr-reanalysis/) | Single-sample AMR reanalysis of *Pseudomonas aeruginosa* ST1971 from Nguyen et al. (2026) — [doi:10.1016/j.jgar.2026.03.007](https://doi.org/10.1016/j.jgar.2026.03.007). Starts from `CP196749.1`, stages AMRFinderPlus/CARD databases from the public OmicsLab workspace, and runs MLST, AMRFinderPlus, CARD-RGI and VFDB with committed results, figures and summary tables. |
| [ndm-truncation-reanalysis](ndm-truncation-reanalysis/) | Read-level reanalysis of the reported `blaNDM` truncations in Dung et al. (2025), *Annals of Clinical Microbiology and Antimicrobials* — [doi:10.1186/s12941-025-00818-3](https://doi.org/10.1186/s12941-025-00818-3). Includes `nf-core/bacass` assembly and a per-sample OmicsLab job workflow. |
| [cfdna-breast-cancer-multimodal](cfdna-breast-cancer-multimodal/) | Reproduction and ML-design audit of Van et al. (2025), *BMC Biology* — [doi:10.1186/s12915-025-02371-z](https://doi.org/10.1186/s12915-025-02371-z). Rebuilds the 439-feature XGBoost model from the released cfDNA features, documents the non-random train/test split, and adds a leakage-free nested-CV pipeline. |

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
├── pa-st1971-amr-reanalysis/
└── ndm-truncation-reanalysis/
```

Every example uses [pixi](https://pixi.sh) for its environment. Generated
outputs (`work/`, `.pixi/`) and large artifacts (databases, raw reads, BAMs,
raw annotation dumps) are git-ignored. A few solutions also commit a small,
curated `results/` set used by their walkthrough; each `results/README.md`
explains what is included.

## Adding a solution

1. Create a folder named after the question or dataset, for example
   `some-new-analysis/`.
2. Give it a `README.md` that states the question, the data, and the exact
   reproduction steps.
3. Keep the environment with the solution (`pixi.toml`, `pixi.lock`), not at
   the repository root.
4. Prefer generated or tiny public data. A reader should be able to finish the
   example on a laptop.
5. Prefer a single `README.md` walkthrough that a beginner can follow from
   inputs to results; put long background notes and figures in `docs/` only
   when they do not fit the main guide.
6. Commit a small reference result set under `results/` when it is part of the
   walkthrough (the HBV and PA solutions do this). Keep large or generated
   artifacts out of git: databases, raw reads, BAMs, raw annotation files,
   `work/`, `.pixi/` and caches. Explain what is committed in
   `results/README.md` and summarise the key tables in `manifests/`.

The root `.gitignore` covers the common generated paths for every solution;
each solution may add its own `.gitignore` for local exceptions.
