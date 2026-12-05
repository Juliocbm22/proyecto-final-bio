# Module 15: report_results
rule report_results:
    input:
        glm=f"results/gwas/pop_gwas.{config['phenotype']['target_column']}.glm.linear",
        qc_stats="results/population/qc_stats.tsv",
        eigenvec="results/population/pca.eigenvec",
        eigenval="results/population/pca.eigenval",
        matched="results/population/matched_samples.tsv",
        bed="results/population/pop_qc.bed",
        gff3=config["reference"]["gff3"]
    output:
        fig1="results/figures/01_variant_filtering.png",
        fig2="results/figures/02_functional_consequences.png",
        fig3="results/figures/03_pca_population.png",
        fig4="results/figures/04_manhattan_plot.png",
        fig5="results/figures/05_qq_plot.png",
        fig6="results/figures/06_genotype_vs_phenotype.png",
        top10="results/gwas/top10_variants.tsv",
        summary="results/gwas/gwas_summary.tsv",
        lead_raw="results/gwas/lead_snp.raw"
    params:
        bfile="results/population/pop_qc",
        chr_set=config["published_genotypes"]["chr_set"],
        pheno_col=config["phenotype"]["target_column"],
        alpha=config["gwas"]["alpha"]
    log:
        "logs/report_results.log"
    shell:
        """
        LEAD_ID=$(python3 -c "import pandas as pd; df=pd.read_csv('{input.glm}', sep=r'\\s+'); df=df[df['TEST']=='ADD']; df['P']=pd.to_numeric(df['P'], errors='coerce'); print(df.sort_values('P').iloc[0]['ID'])")
        plink2 \
            --bfile {params.bfile} \
            --chr-set {params.chr_set} \
            --snp "$LEAD_ID" \
            --export A \
            --out results/gwas/lead_snp > {log} 2>&1

        python3 scripts/visualize_results.py \
            --gwas {input.glm} \
            --qc-stats {input.qc_stats} \
            --eigenvec {input.eigenvec} \
            --eigenval {input.eigenval} \
            --matched {input.matched} \
            --lead-raw {output.lead_raw} \
            --pheno-name {params.pheno_col} \
            --gff {input.gff3} \
            --alpha {params.alpha} \
            --out-dir results/figures \
            --out-top10 {output.top10} \
            --out-summary {output.summary} >> {log} 2>&1
        """
