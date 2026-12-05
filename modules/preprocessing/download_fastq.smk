# Module 2: download_fastq
rule download_fastq:
    input:
        manifest="data/metadata/samples.tsv"
    output:
        r1="data/raw/{sample}_1.fastq.gz",
        r2="data/raw/{sample}_2.fastq.gz"
    params:
        sample=lambda wc: wc.sample
    log:
        "logs/download_fastq_{sample}.log"
    shell:
        """
        URL1=$(awk -F'\\t' -v s="{params.sample}" '$1==s {{print $5}}' {input.manifest})
        URL2=$(awk -F'\\t' -v s="{params.sample}" '$1==s {{print $6}}' {input.manifest})
        curl -fSL "$URL1" -o {output.r1} 2>> {log}
        curl -fSL "$URL2" -o {output.r2} 2>> {log}
        """
