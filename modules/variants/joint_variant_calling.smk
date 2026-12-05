# Module 7: joint_variant_calling (16 nuclear chromosomes)
rule joint_variant_calling:
    input:
        bams=expand("results/alignment/{sample}.bam", sample=SAMPLES),
        bais=expand("results/alignment/{sample}.bam.bai", sample=SAMPLES),
        fasta=config["reference"]["fasta"],
        fai=f"{config['reference']['fasta']}.fai"
    output:
        vcf="results/variants/variants.raw.vcf.gz",
        tbi="results/variants/variants.raw.vcf.gz.tbi"
    params:
        regions=",".join(config["reference"]["nuclear_chrom_ids"]),
        min_mq=config["variant_calling"]["min_mq"],
        min_bq=config["variant_calling"]["min_bq"],
        ploidy=config["variant_calling"]["ploidy"]
    threads: 4
    log:
        "logs/joint_variant_calling.log"
    shell:
        """
        bcftools mpileup \
            --threads {threads} \
            -Ou \
            -f {input.fasta} \
            -r {params.regions} \
            -q {params.min_mq} -Q {params.min_bq} \
            -a FORMAT/DP,FORMAT/AD \
            {input.bams} 2> {log} | \
        bcftools call \
            --threads {threads} \
            -mv \
            --ploidy {params.ploidy} \
            -a FORMAT/GQ \
            -Oz -o {output.vcf} 2>> {log}
        bcftools index -t {output.vcf} 2>> {log}
        """
