# ==============================================================================
# Snakefile — From FASTQ to GWAS: Automated Bioinformatics Pipeline
# Organism: Saccharomyces cerevisiae (1002 Yeast Genomes, 16 nuclear chroms)
# ==============================================================================

import pandas as pd

configfile: "config/config.yaml"

samples_df = pd.read_csv(config["samples_tsv"], sep="\t", dtype=str)
if config.get("sample_tier", "all") == "initial_test":
    samples_df = samples_df[samples_df["tier"] == "initial_test"]

SAMPLES = samples_df["sample_id"].tolist()
PHENO_COL = config["phenotype"]["target_column"]

# --- Day 1: Data Acquisition, QC & Alignment (Modules 1-6) ---
include: "modules/preprocessing/prepare_samples.smk"
include: "modules/preprocessing/download_fastq.smk"
include: "modules/preprocessing/prepare_reference.smk"
include: "modules/preprocessing/read_qc.smk"
include: "modules/alignment/alignment.smk"
include: "modules/alignment/bam_processing.smk"

# --- Day 2: Variant Calling, Filtering & Annotation (Modules 7-9) ---
include: "modules/variants/joint_variant_calling.smk"
include: "modules/variants/filter_variants.smk"
include: "modules/variants/annotate_variants.smk"

# --- Day 3: Population Genetics, Sample Matching & GWAS (Modules 10-15) ---
include: "modules/gwas/prepare_published_genotypes.smk"
include: "modules/gwas/population_qc.smk"
include: "modules/gwas/pca.smk"
include: "modules/gwas/match_samples.smk"
include: "modules/gwas/gwas.smk"
include: "modules/gwas/report_results.smk"

# --- Target Rules ---
rule all:
    input:
        # Branch A (FASTQ -> Annotated Variants)
        "results/annotation/variants.annotated.vcf.gz",
        "results/annotation/variant_annotations.tsv",
        # Branch B (Published Genotypes -> Population GWAS & Figures)
        "results/figures/01_variant_filtering.png",
        "results/figures/02_functional_consequences.png",
        "results/figures/03_pca_population.png",
        "results/figures/04_manhattan_plot.png",
        "results/figures/05_qq_plot.png",
        "results/figures/06_genotype_vs_phenotype.png",
        "results/gwas/top10_variants.tsv",
        "results/gwas/gwas_summary.tsv",
        "results/population/sample_matching_report.tsv"

rule day1:
    input:
        expand("results/alignment/{sample}.bam", sample=SAMPLES),
        expand("results/alignment/{sample}.bam.bai", sample=SAMPLES),
        expand("results/alignment/{sample}.flagstat.txt", sample=SAMPLES),
        expand("results/alignment/{sample}.coverage.tsv", sample=SAMPLES)

rule day2:
    input:
        "results/variants/variants.filtered.vcf.gz",
        "results/variants/filtering_statistics.tsv",
        "results/annotation/variants.annotated.vcf.gz",
        "results/annotation/variant_annotations.tsv",
        "results/annotation/annotation_summary.html"

rule day3:
    input:
        "results/figures/01_variant_filtering.png",
        "results/figures/02_functional_consequences.png",
        "results/figures/03_pca_population.png",
        "results/figures/04_manhattan_plot.png",
        "results/figures/05_qq_plot.png",
        "results/figures/06_genotype_vs_phenotype.png",
        "results/gwas/top10_variants.tsv",
        "results/gwas/gwas_summary.tsv",
        "results/population/sample_matching_report.tsv"

rule exploratory_gwas:
    input:
        f"results/gwas/exploratory_gwas.{PHENO_COL}.glm.linear"
