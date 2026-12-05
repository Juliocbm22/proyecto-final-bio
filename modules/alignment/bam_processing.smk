# Module 6: bam_processing
rule bam_processing:
    input:
        sam="results/alignment/{sample}.sam"
    output:
        bam="results/alignment/{sample}.bam",
        bai="results/alignment/{sample}.bam.bai",
        flagstat="results/alignment/{sample}.flagstat.txt",
        coverage="results/alignment/{sample}.coverage.tsv"
    threads: 2
    log:
        "logs/bam_processing_{sample}.log"
    shell:
        """
        samtools fixmate -m -@ {threads} {input.sam} - 2> {log} | \
            samtools sort -@ {threads} - 2>> {log} | \
            samtools markdup -@ {threads} - {output.bam} 2>> {log}
        samtools index {output.bam} 2>> {log}
        samtools flagstat {output.bam} > {output.flagstat} 2>> {log}
        samtools coverage {output.bam} > {output.coverage} 2>> {log}
        """
