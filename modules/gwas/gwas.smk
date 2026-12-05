# Module 14: gwas (Branch B: Population GWAS + Branch A: Exploratory GWAS)
rule gwas:
    input:
        bed="results/population/pop_qc.bed",
        bim="results/population/pop_qc.bim",
        fam="results/population/pop_qc.fam",
        pheno="results/population/phenotypes.plink.tsv",
        covar="results/population/covariates.plink.tsv",
        report="results/population/sample_matching_report.tsv"
    output:
        glm=f"results/gwas/pop_gwas.{config['phenotype']['target_column']}.glm.linear"
    params:
        in_prefix="results/population/pop_qc",
        out_prefix="results/gwas/pop_gwas",
        chr_set=config["published_genotypes"]["chr_set"],
        pheno_col=config["phenotype"]["target_column"]
    threads: config["gwas"]["threads"]
    log:
        "logs/gwas.log"
    shell:
        """
        mkdir -p results/gwas
        plink2 \
            --bfile {params.in_prefix} \
            --chr-set {params.chr_set} \
            --pheno {input.pheno} \
            --pheno-name {params.pheno_col} \
            --covar {input.covar} \
            --glm hide-covar allow-no-covars \
            --threads {threads} \
            --out {params.out_prefix} > {log} 2>&1
        """


# Exploratory GWAS branch using the 10-strain VCF from Branch A
rule gwas_exploratory:
    input:
        vcf="results/annotation/variants.annotated.vcf.gz",
        phenotypes=config["phenotype"]["matrix_file"],
        mapping="data/metadata/sample_id_mapping.tsv"
    output:
        glm=f"results/gwas/exploratory_gwas.{config['phenotype']['target_column']}.glm.linear"
    params:
        out_prefix="results/gwas/exploratory_gwas",
        chr_set=config["published_genotypes"]["chr_set"],
        pheno_col=config["phenotype"]["target_column"],
        n_pcs=config["gwas"]["exploratory_pcs"]
    log:
        "logs/gwas_exploratory.log"
    shell:
        """
        plink2 --vcf {input.vcf} --chr-set {params.chr_set} --allow-extra-chr --make-bed --out results/gwas/exp_tmp > {log} 2>&1
        plink2 --bfile results/gwas/exp_tmp --chr-set {params.chr_set} --allow-extra-chr --pca {params.n_pcs} --out results/gwas/exp_pca >> {log} 2>&1
        python3 scripts/match_samples.py \
            --geno-ids results/gwas/exp_tmp.fam \
            --phenotypes {input.phenotypes} \
            --phenotype-col {params.pheno_col} \
            --eigenvec results/gwas/exp_pca.eigenvec \
            --mapping {input.mapping} \
            --n-pcs {params.n_pcs} \
            --out-matched results/gwas/exp_matched.tsv \
            --out-excluded results/gwas/exp_excluded.tsv \
            --out-pheno results/gwas/exp_pheno.tsv \
            --out-covar results/gwas/exp_covar.tsv \
            --out-report results/gwas/exp_matching_report.tsv >> {log} 2>&1
        plink2 --bfile results/gwas/exp_tmp --chr-set {params.chr_set} --allow-extra-chr \
            --pheno results/gwas/exp_pheno.tsv --pheno-name {params.pheno_col} \
            --covar results/gwas/exp_covar.tsv --glm hide-covar --out {params.out_prefix} >> {log} 2>&1
        """
