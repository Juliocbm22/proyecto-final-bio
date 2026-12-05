# Module 13: match_samples
rule match_samples:
    input:
        fam="results/population/pop_qc.fam",
        phenotypes=config["phenotype"]["matrix_file"],
        eigenvec="results/population/pca.eigenvec",
        mapping="data/metadata/sample_id_mapping.tsv"
    output:
        matched="results/population/matched_samples.tsv",
        excluded="results/population/excluded_samples.tsv",
        pheno="results/population/phenotypes.plink.tsv",
        covar="results/population/covariates.plink.tsv",
        report="results/population/sample_matching_report.tsv"
    params:
        pheno_col=config["phenotype"]["target_column"],
        n_pcs=config["pca"]["covariate_pcs"]
    log:
        "logs/match_samples.log"
    shell:
        """
        python3 scripts/match_samples.py \
            --geno-ids {input.fam} \
            --phenotypes {input.phenotypes} \
            --phenotype-col {params.pheno_col} \
            --eigenvec {input.eigenvec} \
            --mapping {input.mapping} \
            --n-pcs {params.n_pcs} \
            --out-matched {output.matched} \
            --out-excluded {output.excluded} \
            --out-pheno {output.pheno} \
            --out-covar {output.covar} \
            --out-report {output.report} > {log} 2>&1
        """
