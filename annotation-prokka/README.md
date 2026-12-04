# Annotating a small contig with Prokka

Companion for the blog post *From contigs to annotated genes*. The generator
writes a 9 kb contig with five bacterial-style ORFs, then Prokka predicts and
annotates them.

```bash
pixi install
pixi run all
ls results/prokka
grep -c ">" results/prokka/demo.gff
```

Expected: Prokka writes `demo.gff`, `demo.faa`, `demo.fna`, `demo.tsv` and a
log. The CDS count is in `demo.txt`; the gene products are mostly
"hypothetical protein" because the sequence is synthetic — which is the lesson:
gene prediction finds ORFs, annotation quality depends on the database.

The environment pins Python 3.9 because Prokka's dependency chain still expects
it; this is a good example of why per-solution environments matter.
