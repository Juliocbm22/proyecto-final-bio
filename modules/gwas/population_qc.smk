# Module 11: population_qc
rule population_qc:
    input:
        raw_bim=f"{config['published_genotypes']['prefix']}.bim",
        bed="results/population/published_nuclear.bed",
        bim="results/population/published_nuclear.bim",
        fam="results/population/published_nuclear.fam"
    output:
        bed="results/population/pop_qc.bed",
        bim="results/population/pop_qc.bim",
        fam="results/population/pop_qc.fam",
        stats="results/population/qc_stats.tsv"
    params:
        in_prefix="results/population/published_nuclear",
        out_prefix="results/population/pop_qc",
        chr_set=config["published_genotypes"]["chr_set"],
        maf=config["population_qc"]["maf"],
        mac=config["population_qc"]["mac"],
        mind=config["population_qc"]["mind"],
        geno=config["population_qc"]["geno"]
    log:
        "logs/population_qc.log"
    shell:
        """
        RAW_ALL=$(wc -l < {input.raw_bim})
        NUC_16=$(wc -l < {input.bim})

        plink2 \
            --bfile {params.in_prefix} \
            --chr-set {params.chr_set} \
            --mind {params.mind} \
            --geno {params.geno} \
            --maf {params.maf} \
            --mac {params.mac} \
            --max-alleles 2 \
            --make-bed \
            --out {params.out_prefix} > {log} 2>&1

        POST_QC=$(wc -l < {output.bim})
        printf "stage\\tvariant_count\\n1_raw_published\\t%s\\n2_nuclear_16_chr\\t%s\\n3_post_pop_qc\\t%s\\n" \
            "$RAW_ALL" "$NUC_16" "$POST_QC" > {output.stats}
        """
