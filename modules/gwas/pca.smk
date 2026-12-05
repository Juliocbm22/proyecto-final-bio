# Module 12: pca
rule pca:
    input:
        bed="results/population/pop_qc.bed",
        bim="results/population/pop_qc.bim",
        fam="results/population/pop_qc.fam"
    output:
        prune_in="results/population/ld_pruned.prune.in",
        eigenvec="results/population/pca.eigenvec",
        eigenval="results/population/pca.eigenval"
    params:
        in_prefix="results/population/pop_qc",
        prune_prefix="results/population/ld_pruned",
        pca_prefix="results/population/pca",
        chr_set=config["published_genotypes"]["chr_set"],
        w=config["pca"]["ld_window"],
        step=config["pca"]["ld_step"],
        r2=config["pca"]["ld_r2"],
        n_pcs=config["pca"]["n_pcs"]
    log:
        "logs/pca.log"
    shell:
        """
        plink2 \
            --bfile {params.in_prefix} \
            --chr-set {params.chr_set} \
            --indep-pairwise {params.w} {params.step} {params.r2} \
            --out {params.prune_prefix} > {log} 2>&1

        plink2 \
            --bfile {params.in_prefix} \
            --chr-set {params.chr_set} \
            --extract {output.prune_in} \
            --pca {params.n_pcs} \
            --out {params.pca_prefix} >> {log} 2>&1
        """
