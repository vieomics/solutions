# Shell basics on a small table

Companion for the blog post *Shell skills for bioinformatics work*. It builds a
three-row TSV and summarises it with a `while read` loop plus one `awk`
expression.

```bash
pixi install
pixi run all
cat results/report.txt
```

Expected: three sample lines, `total 505`, `samples=3 mean=168.3`.

The two idioms worth keeping: `IFS=$'\t' read -r` for tab-separated files, and
passing shell variables into `awk` with `-v` instead of string concatenation.
`set -euo pipefail` is what turns a silent typo into a failed step.
