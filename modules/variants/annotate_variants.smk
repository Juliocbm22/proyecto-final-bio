# Module 9: annotate_variants
rule annotate_variants:
    input:
        vcf="results/variants/variants.filtered.vcf.gz"
    output:
        vcf="results/annotation/variants.annotated.vcf.gz",
        tbi="results/annotation/variants.annotated.vcf.gz.tbi",
        tsv="results/annotation/variant_annotations.tsv",
        html="results/annotation/annotation_summary.html"
    params:
        genome=config["snpeff"]["genome"],
        java_mem=config["snpeff"]["java_mem"]
    log:
        "logs/annotate_variants.log"
    shell:
        """
        snpEff {params.java_mem} ann \
            -stats {output.html} \
            {params.genome} \
            {input.vcf} 2> {log} | \
            bgzip -c > {output.vcf}
        bcftools index -t {output.vcf} 2>> {log}

        printf "Variant_ID\\tChromosome\\tPosition\\tREF\\tALT\\tGene\\tConsequence\\tImpact\\n" > {output.tsv}
        bcftools query -f '%CHROM:%POS:%REF:%ALT\\t%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/ANN\\n' {output.vcf} | \
            awk -F'\\t' '{{split($6, a, "|"); printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n", $1, $2, $3, $4, $5, a[4], a[2], a[3]}}' >> {output.tsv}
        """
