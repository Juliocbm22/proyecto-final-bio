# Module 5: alignment
rule alignment:
    input:
        r1="results/qc/{sample}_1.clean.fastq.gz",
        r2="results/qc/{sample}_2.clean.fastq.gz",
        fasta=config["reference"]["fasta"],
        bwt=f"{config['reference']['fasta']}.bwt",
        manifest="data/metadata/samples.tsv"
    output:
        sam=temp("results/alignment/{sample}.sam")
    params:
        sample=lambda wc: wc.sample,
        platform=config["bwa"]["platform"]
    threads: config["bwa"]["threads"]
    log:
        "logs/bwa_{sample}.log"
    shell:
        """
        RUN_ID=$(awk -F'\\t' -v s="{params.sample}" '$1==s {{print $2}}' {input.manifest})
        bwa mem \
            -t {threads} \
            -R "@RG\\tID:${{RUN_ID}}\\tSM:{params.sample}\\tPL:{params.platform}" \
            {input.fasta} \
            {input.r1} {input.r2} > {output.sam} 2> {log}
        """
