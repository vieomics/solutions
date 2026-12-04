# Functional metagenomics on tiny tables

Companion for the functional metagenomics and bacterial function posts. The
real tools (HUMAnN, ABRicate, VFDB, KofamKOALA, Roary) are not installed
here: every script reads a small precomputed table and repeats the arithmetic
the tool performs, so the logic can be read in a few lines of Python.

| Post | Script | Input |
|---|---|---|
| Shotgun metagenomics or amplicon sequencing | `bin/compare_assays.py` | `data/assay_detection.tsv` |
| Functional profiling with HUMAnN | `bin/humann_pathways.py` | `data/humann_gene_families.tsv` |
| Detecting antimicrobial resistance genes | `bin/amr_hits.py` | `data/amr_hits.tsv` |
| Annotating virulence factors with VFDB | `bin/vfdb_hits.py` | `data/vfdb_hits.tsv` |
| Using KEGG pathways to interpret bacterial functions | `bin/kegg_pathways.py` | `data/kegg_ko_hits.tsv`, `data/kegg_pathways.tsv` |
| Core and accessory genes in bacterial pangenomes | `bin/pangenome.py` | `data/pangenome_presence.tsv` |

```bash
pixi install
pixi run all
cat results/*.txt
```

Or run one example:

```bash
pixi run amr
python bin/amr_hits.py --min-identity 95 --min-coverage 90   # stricter cut-offs
```

## What each example shows

`compare_assays.py` — turns two columns of read counts into within-assay
percentages and lists the targets one assay cannot see. Amplicon rows for
fungal taxa and resistance genes are zero because the primers never targeted
them, not because the organisms were absent.

`humann_pathways.py` — aggregates gene families into pathways two ways:
coverage (steps detected / steps required) and abundance. It prints both the
sum of the gene families and the abundance of the least-covered step, which
is the number a minimum-pathway rule reports, plus the stratified split by
contributing species.

`amr_hits.py` — applies identity and coverage thresholds, keeps the best hit
per gene when the same gene is found on two contigs, and flags the intrinsic
gene that is expected in the species. The rejected table names the threshold
each dropped hit failed.

`vfdb_hits.py` — applies its own thresholds and reports hits per virulence
category, so a permissive search can be seen to change the category profile
rather than just the hit count.

`kegg_pathways.py` — maps KO hits onto pathway definitions and scores
completeness as found/required. It also reports how many predicted proteins
received a KO at all, because a complete pathway from a partial annotation
is not the same claim.

`pangenome.py` — reads a gene presence/absence matrix and splits it into
core, soft-core, shell and cloud genes at the thresholds used in the post.

## Notes on the data

- All tables are hand-made and under 30 rows. Values are illustrative.
- `data/kegg_pathways.tsv` is a four-to-six KO subset per pathway written for
  this example; it is not the KEGG reference mapping.
- `data/pangenome_presence.tsv` holds 20 genes across 20 genomes, which is
  what makes a 95% soft-core threshold mean 19 genomes rather than all of them.
- The thresholds in `bin/amr_hits.py` and `bin/vfdb_hits.py` are defaults of
  the example. Real pipelines take them from the database's curation notes,
  and the database version belongs in the result.
