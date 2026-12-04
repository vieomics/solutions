# Repeat expansion and MSI inspection in IGV Web

This example opens the same repeat locus in four sequencing technologies and lets you move to any other locus without downloading a BAM. The alignments are streamed from the GIAB HG002 public bucket with HTTP range requests; only the BAM index and the reads around the current view are fetched.

The page is a small IGV Web wrapper around [igv.js](https://github.com/igvteam/igv.js).

## Run it

```bash
pixi install
pixi run serve
```

Open <http://localhost:8000>. The default view is the FMR1 CGG repeat:

```text
chrX:147,911,950-147,912,160
```

Use the preset buttons, the IGV search box, or a URL parameter:

```text
http://localhost:8000/?locus=chr4:55,598,000-55,598,100
```

## Data

All four files are from the GIAB Ashkenazi trio, HG002, mapped to GRCh38. The page uses the public HTTPS URLs and their `.bai` indexes; no BAM is copied to disk.

| Track | File |
| --- | --- |
| Illumina 60x | `NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.60x.1.bam` |
| MGI/BGI 100x | `NIST_BGIseq_2x150bp_100x/GRCh38/HG002_GRCh38_BGIseq-2x150-100x_NIST_20211126.bam` |
| ONT ultralong | `UCSC_Ultralong_OxfordNanopore_Promethion/HG002_GRCh38_ONT-UL_UCSC_20200508.phased.bam` |
| PacBio HiFi | `PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam` |

Base path:

```text
https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/
```

The server exposes `Access-Control-Allow-Origin: *` and `Accept-Ranges: bytes`, which is what makes the browser streaming work.

## What to look at

### FMR1 CGG repeat

`screenshots/fmr1-cgg-four-platforms.png` shows 211 bp around the FMR1 CGG repeat. This is the useful negative example: Illumina and MGI show a coverage dip over the GC-rich repeat, while ONT and PacBio read across it. The same view at HTT (`chr4:3,074,850-3,074,960`) shows a normal CAG tract and its read support.

- Illumina and MGI reads are short relative to a pathogenic expansion; a read can cross a normal or moderately expanded allele, but not a very large one.
- ONT ultralong and PacBio HiFi reads cross the whole view and can carry the repeat length in one molecule.
- GIAB HG002 is a normal control. This page teaches the inspection pattern; genotype and repeat length must be measured with a validated caller or targeted assay.

### BAT-25 MSI locus

`screenshots/bat25-msi-four-platforms.png` shows the same pattern at a mononucleotide MSI marker:

```text
chr4:55,598,000-55,598,100
```

A normal control has a stable T-tract. In a tumour with microsatellite instability the tract is shortened and reads show a different length distribution; the point of the view is to see the evidence before trusting a caller.

## Reuse for another region

1. Add a preset button in `index.html`, or pass `?locus=...`.
2. Replace the `tracks` array with the BAM/BAI pairs for the sample you want to inspect.
3. Keep `format: "bam"` and `indexURL`; the page streams the rest on demand.

The same wrapper works for DMPK, FMR1, C9orf72, ATXN loci or any MSI marker. The limiting factor is the BAM index and network latency, not local disk.

## Files

```text
index.html                         IGV Web page and track definitions
pixi.toml                          python + static server
screenshots/htt-cag-four-platforms.png
screenshots/fmr1-cgg-four-platforms.png
screenshots/bat25-msi-four-platforms.png
```
