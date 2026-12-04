#!/usr/bin/env bash
# A minimal history a reader can inspect: two commits, a branch, a merge.
set -euo pipefail

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"

git init -q
git config user.email "example@omicslab.io"
git config user.name "Example"
git config commit.gpgsign false

printf 'qc:\n  threads: 2\n' > config.yml
git add config.yml
git commit -qm "add qc configuration"

printf 'fastqc:\n  threads: 4\n' >> config.yml
git commit -qam "raise FastQC threads"

git switch -qc experiment
printf 'multiqc:\n  enabled: true\n' >> config.yml
git commit -qam "enable MultiQC"

git switch -q master 2>/dev/null || git switch -q main
git merge -q --no-ff experiment -m "merge experiment"

echo "## log"
git log --oneline --graph
echo
echo "## final config"
cat config.yml
