# A Git history you can inspect

Companion for the version-control posts. The script builds a throwaway
repository with two commits, a branch and a merge, then prints the graph and
the final config file. Nothing touches this repository; it runs in a temporary
directory.

```bash
pixi install
pixi run all
cat results/git-log.txt
```

Expected output: the commit graph (four commits, one merge) and the merged
config containing `qc`, `fastqc` and `multiqc` keys.

What to look at:

- the merge commit has two parents, which is why the branch history survives;
- `git log --oneline --graph` is the fastest way to see that shape;
- the final file is the result of three small, reviewable changes rather than
  one large commit.
