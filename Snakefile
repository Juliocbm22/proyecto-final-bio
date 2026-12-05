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

# --- Stage 1: Data Acquisition & Read QC ---
include: "modules/preprocessing/prepare_samples.smk"
include: "modules/preprocessing/download_fastq.smk"
include: "modules/preprocessing/prepare_reference.smk"
include: "modules/preprocessing/read_qc.smk"

# --- Stage 2: Alignment & BAM Processing ---
include: "modules/alignment/alignment.smk"
include: "modules/alignment/bam_processing.smk"

# --- Stage 3: Variant Calling, Filtering & Functional Annotation ---
include: "modules/variants/joint_variant_calling.smk"
include: "modules/variants/filter_variants.smk"
include: "modules/variants/annotate_variants.smk"

# --- Stage 4: Population Genetics, Sample Integration, GWAS & Reporting ---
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
        "results/annotation/annotation_summary.html",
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

rule variant_calling:
    input:
        "results/variants/variants.filtered.vcf.gz",
        "results/variants/filtering_statistics.tsv",
        "results/annotation/variants.annotated.vcf.gz",
        "results/annotation/variant_annotations.tsv",
        "results/annotation/annotation_summary.html"

rule population_gwas:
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
