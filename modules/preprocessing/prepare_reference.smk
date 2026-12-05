# Module 3: prepare_reference
rule prepare_reference:
    output:
        fasta=config["reference"]["fasta"],
        gff3=config["reference"]["gff3"],
        fai=f"{config['reference']['fasta']}.fai",
        bwt=f"{config['reference']['fasta']}.bwt",
        chrom_check="data/reference/nuclear_chromosomes_verified.txt"
    params:
        fasta_url=config["reference"]["fasta_url"],
        gff3_url=config["reference"]["gff3_url"],
        n_chroms=config["reference"]["nuclear_chromosomes"]
    log:
        "logs/prepare_reference.log"
    shell:
        """
        mkdir -p data/reference
        curl -fSL "{params.fasta_url}" | gunzip -c > {output.fasta} 2> {log}
        curl -fSL "{params.gff3_url}" | gunzip -c > {output.gff3} 2>> {log}
        samtools faidx {output.fasta} 2>> {log}
        bwa index {output.fasta} 2>> {log}
        grep '^NC_0011' {output.fai} | cut -f1,2 > {output.chrom_check}
        COUNT=$(wc -l < {output.chrom_check})
        if [ "$COUNT" -ne "{params.n_chroms}" ]; then
            echo "Expected {params.n_chroms} nuclear chromosomes, found $COUNT" >&2
            exit 1
        fi
        """
