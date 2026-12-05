# Module 10: prepare_published_genotypes
rule prepare_published_genotypes:
    input:
        tar=config["published_genotypes"]["tar_file"]
    output:
        bed="results/population/published_nuclear.bed",
        bim="results/population/published_nuclear.bim",
        fam="results/population/published_nuclear.fam"
    params:
        raw_prefix=config["published_genotypes"]["prefix"],
        chr_set=config["published_genotypes"]["chr_set"],
        out_prefix="results/population/published_nuclear"
    log:
        "logs/prepare_published_genotypes.log"
    shell:
        """
        if [ ! -f "{params.raw_prefix}.bed" ]; then
            tar -xzf {input.tar} -C data/published_variants 2> {log}
        fi
        plink2 \
            --bfile {params.raw_prefix} \
            --chr-set {params.chr_set} \
            --chr 1-16 \
            --make-bed \
            --out {params.out_prefix} >> {log} 2>&1
        """
