SHELL := /bin/bash

.PHONY: fetch call cohort matrix audit ml wang9 wang

fetch:
	bash 01-variant-calling/bin/fetch_fastq_ena.sh SRP139885 8

call:
	bash 01-variant-calling/run_nf_variants.sh \
		01-variant-calling/samplesheet.csv 01-variant-calling/results

cohort:
	bash 02-cohort-matrix/bin/make_cohort_vcf.sh

matrix:
	python3 02-cohort-matrix/bin/vcf_to_matrix.py \
		02-cohort-matrix/results/cohort.snps.vcf.gz \
		metadata/phenotypes.csv \
		02-cohort-matrix/results/cohort.snps

audit:
	python3 03-ml-analysis/bin/audit_5fold.py

ml:
	python3 03-ml-analysis/bin/ml_nested_cv.py \
		02-cohort-matrix/results/cohort.snps.matrix.tsv \
		02-cohort-matrix/results/cohort.snps.samples.tsv \
		03-ml-analysis/results/ml_nested_cv.txt

wang9:
	bash 03-ml-analysis/bin/make_wang9_calls.sh

wang: wang9
	python3 03-ml-analysis/bin/reproduce_wang.py \
		03-ml-analysis/data/wang9/wang9.call.vcf.gz \
		03-ml-analysis/data/wang9/wang9.bed \
		metadata/SraRunTable.txt metadata/phenotypes.csv \
		03-ml-analysis/results/wang_reproduction.txt
