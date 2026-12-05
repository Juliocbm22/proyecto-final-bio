# Module 1: prepare_samples
rule prepare_samples:
    input:
        phenotypes=config["phenotype"]["matrix_file"],
        fam=f"{config['published_genotypes']['prefix']}.fam"
    output:
        mapping="data/metadata/sample_id_mapping.tsv",
        samples="data/metadata/samples.tsv"
    params:
        pheno_col=config["phenotype"]["target_column"],
        cache="data/metadata/sra_erp014555.json"
    log:
        "logs/prepare_samples.log"
    shell:
        """
        python3 scripts/prepare_samples.py \
            --phenotypes {input.phenotypes} \
            --fam {input.fam} \
            --phenotype-col {params.pheno_col} \
            --metadata-cache {params.cache} \
            --out-mapping {output.mapping} \
            --out-samples {output.samples} > {log} 2>&1
        """
