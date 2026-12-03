# Assembly QC with QUAST

Companion for the blog posts *Assembly QC with QUAST and BUSCO* and
*Quality control for bacterial genome assemblies*. It writes a 5 kb reference
and a two-contig draft with one SNP and a 5 bp deletion, then runs QUAST with
the reference.

```bash
pixi install
pixi run all
cat results/quast/report.txt
```

Expected: two contigs, N50 around 2.5 kb, genome fraction near 100%, and a
small mismatch/indel count from the planted errors. That is the useful reading
habit: the metrics are only meaningful against a known truth, and a "perfect"
assembly should be suspicious.

Without `-r`, QUAST still reports N50 and length statistics, but not
misassemblies or genome fraction — which is why the reference matters for a
draft assembly check.
