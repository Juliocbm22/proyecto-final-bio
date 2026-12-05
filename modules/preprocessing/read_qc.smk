# Module 4: read_qc
rule read_qc:
    input:
        r1="data/raw/{sample}_1.fastq.gz",
        r2="data/raw/{sample}_2.fastq.gz"
    output:
        r1="results/qc/{sample}_1.clean.fastq.gz",
        r2="results/qc/{sample}_2.clean.fastq.gz",
        html="results/qc/{sample}_fastp.html",
        json="results/qc/{sample}_fastp.json"
    params:
        q=config["fastp"]["qualified_quality_phred"],
        l=config["fastp"]["length_required"]
    threads: config["fastp"]["threads"]
    log:
        "logs/fastp_{sample}.log"
    shell:
        """
        fastp \
            -i {input.r1} -I {input.r2} \
            -o {output.r1} -O {output.r2} \
            -q {params.q} -l {params.l} \
            --detect_adapter_for_pe \
            --thread {threads} \
            --html {output.html} \
            --json {output.json} 2> {log}
        """
