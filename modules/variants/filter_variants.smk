# Module 8: filter_variants
rule filter_variants:
    input:
        vcf="results/variants/variants.raw.vcf.gz",
        fasta=config["reference"]["fasta"]
    output:
        vcf="results/variants/variants.filtered.vcf.gz",
        tbi="results/variants/variants.filtered.vcf.gz.tbi",
        stats="results/variants/filtering_statistics.tsv"
    params:
        min_qual=config["variant_filtering"]["min_qual"],
        min_dp=config["variant_filtering"]["min_dp"],
        min_gq=config["variant_filtering"]["min_gq"],
        max_missing=config["variant_filtering"]["max_missing"]
    threads: 2
    log:
        "logs/filter_variants.log"
    shell:
        """
        RAW_N=$(bcftools view -H {input.vcf} | wc -l)

        bcftools norm -m -any -f {input.fasta} -Ou {input.vcf} 2> {log} | \
            bcftools +setGT -Ou -- -t q -n . -e "FMT/DP>={params.min_dp} && FMT/GQ>={params.min_gq}" 2>> {log} | \
            bcftools view -Ou -i "QUAL>={params.min_qual}" 2>> {log} | \
            bcftools view -Ou -v snps -m2 -M2 2>> {log} | \
            bcftools view -Oz -i "F_MISSING<={params.max_missing}" -o {output.vcf} 2>> {log}

        bcftools index -t {output.vcf} 2>> {log}
        FILT_N=$(bcftools view -H {output.vcf} | wc -l)

        printf "stage\\tvariant_count\\nraw_variants\\t%s\\nfiltered_biallelic_snps\\t%s\\n" "$RAW_N" "$FILT_N" > {output.stats}
        """
