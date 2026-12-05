#!/usr/bin/env python3
"""
Module 15: report_results (Visualization & Summary)
Generates the 6 mandatory visualizations and top-10 candidate variants table:
  1. 01_variant_filtering.png        - Variants before/after filtering & QC
  2. 02_functional_consequences.png  - Functional consequences / genomic context distribution
  3. 03_pca_population.png           - PCA (PC1 vs PC2, PC1 vs PC3, scree plot)
  4. 04_manhattan_plot.png           - Manhattan plot across 16 nuclear chromosomes
  5. 05_qq_plot.png                  - QQ plot with genomic inflation lambda_GC
  6. 06_genotype_vs_phenotype.png    - Genotype vs phenotype boxplot for lead variant
"""

import argparse
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats


ROMAN_CHROMS = {
    1: "I", 2: "II", 3: "III", 4: "IV", 5: "V", 6: "VI", 7: "VII", 8: "VIII",
    9: "IX", 10: "X", 11: "XI", 12: "XII", 13: "XIII", 14: "XIV", 15: "XV", 16: "XVI",
}

REFSEQ_TO_INT = {
    "NC_001133.9": 1, "NC_001134.8": 2, "NC_001135.5": 3, "NC_001136.10": 4,
    "NC_001137.3": 5, "NC_001138.5": 6, "NC_001139.9": 7, "NC_001140.6": 8,
    "NC_001141.2": 9, "NC_001142.9": 10, "NC_001143.9": 11, "NC_001144.5": 12,
    "NC_001145.3": 13, "NC_001146.8": 14, "NC_001147.6": 15, "NC_001148.4": 16,
}


def load_gwas_results(glm_path: Path) -> pd.DataFrame:
    """Load PLINK2 .glm.linear output and filter to ADD test."""
    df = pd.read_csv(glm_path, sep=r"\s+")
    if "#CHROM" in df.columns:
        df = df.rename(columns={"#CHROM": "CHROM"})
    if "TEST" in df.columns:
        df = df[df["TEST"] == "ADD"].copy()
    df["CHROM"] = pd.to_numeric(df["CHROM"], errors="coerce")
    df = df[df["CHROM"].between(1, 16)].copy()
    df["CHROM"] = df["CHROM"].astype(int)
    df["POS"] = pd.to_numeric(df["POS"], errors="coerce")
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df["BETA"] = pd.to_numeric(df["BETA"], errors="coerce")
    df["SE"] = pd.to_numeric(df["SE"], errors="coerce")
    df = df.dropna(subset=["CHROM", "POS", "P"]).copy()
    df["P"] = df["P"].clip(lower=1e-300)
    df["LOG10P"] = -np.log10(df["P"])
    ref_col = "REF" if "REF" in df.columns else "OMITTED"
    alt_col = "ALT" if "ALT" in df.columns else "A1"
    df["VARIANT_ID"] = (
        df["CHROM"].map(ROMAN_CHROMS)
        + ":"
        + df["POS"].astype(int).astype(str)
        + ":"
        + df[ref_col].astype(str)
        + ":"
        + df[alt_col].astype(str)
    )
    return df


def plot_variant_filtering(qc_stats_path: Path, out_path: Path) -> None:
    """Plot 1: Variant counts before and after filtering/QC."""
    df = pd.read_csv(qc_stats_path, sep="\t")
    fig, ax = plt.subplots(figsize=(8, 5))
    colors = ["#4C72B0", "#55A868", "#C44E52", "#8172B3", "#CCB974"][: len(df)]
    bars = ax.bar(df["stage"], df["variant_count"], color=colors, edgecolor="black", linewidth=0.8)
    for bar in bars:
        h = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + max(df["variant_count"]) * 0.015,
            f"{int(h):,}",
            ha="center",
            va="bottom",
            fontsize=9,
            fontweight="bold",
        )
    ax.set_ylabel("Number of SNPs", fontsize=11)
    ax.set_title("Variant Retention Across Quality Control Stages", fontsize=13, fontweight="bold")
    ax.set_ylim(0, max(df["variant_count"]) * 1.14)
    plt.xticks(rotation=20, ha="right")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close(fig)


def annotate_with_gff(variants_df: pd.DataFrame, gff_path: Path) -> pd.Series:
    """Map variants to gene / intergenic regions using S288C GFF3."""
    genes = {}
    opener = gzip.open if str(gff_path).endswith(".gz") else open
    with opener(gff_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom_int = REFSEQ_TO_INT.get(parts[0])
            if chrom_int is None:
                continue
            start, end = int(parts[3]), int(parts[4])
            attrs = dict(
                item.split("=", 1) for item in parts[8].split(";") if "=" in item
            )
            gname = attrs.get("gene", attrs.get("Name", attrs.get("ID", "unknown")))
            genes.setdefault(chrom_int, []).append((start, end, gname))

    for c in genes:
        genes[c].sort()

    annotations = []
    for _, row in variants_df.iterrows():
        c = int(row["CHROM"])
        pos = int(row["POS"])
        hit = "Intergenic"
        for start, end, gname in genes.get(c, []):
            if start <= pos <= end:
                hit = f"Genic ({gname})"
                break
            if start - 500 <= pos < start:
                hit = f"Upstream ({gname})"
                break
            if end < pos <= end + 500:
                hit = f"Downstream ({gname})"
                break
        annotations.append(hit)
    return pd.Series(annotations, index=variants_df.index)


def plot_functional_consequences(
    gwas_df: pd.DataFrame,
    snpeff_tsv: Path | None,
    gff_path: Path | None,
    out_path: Path,
) -> pd.DataFrame:
    """Plot 2: Distribution of functional consequences (SnpEff or GFF3 context)."""
    if snpeff_tsv and snpeff_tsv.exists() and snpeff_tsv.stat().st_size > 0:
        ann = pd.read_csv(snpeff_tsv, sep="\t")
        counts = ann["Consequence"].value_counts().head(8)
        title = "Functional Consequence Distribution (SnpEff)"
        top_ann = None
    elif gff_path and gff_path.exists():
        # Classify all tested GWAS variants against S288C GFF3
        ctx = annotate_with_gff(gwas_df, gff_path)
        gwas_df["ANNOTATION"] = ctx
        cat = ctx.apply(lambda s: s.split(" (")[0])
        counts = cat.value_counts()
        title = "Genomic Context of Tested GWAS Variants (S288C R64 GFF3)"
        top_ann = gwas_df
    else:
        counts = pd.Series({"Biallelic_SNP": len(gwas_df)})
        title = "Tested Variant Classification"
        top_ann = None

    fig, ax = plt.subplots(figsize=(8, 5))
    palette = ["#4C72B0", "#55A868", "#DD8452", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C"]
    bars = ax.barh(counts.index[::-1], counts.values[::-1], color=palette[: len(counts)], edgecolor="black", linewidth=0.7)
    for bar in bars:
        w = bar.get_width()
        ax.text(
            w + max(counts.values) * 0.015,
            bar.get_y() + bar.get_height() / 2.0,
            f"{int(w):,}",
            va="center",
            fontsize=9,
            fontweight="bold",
        )
    ax.set_xlabel("Number of Variants", fontsize=11)
    ax.set_title(title, fontsize=13, fontweight="bold")
    ax.set_xlim(0, max(counts.values) * 1.18)
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close(fig)
    return top_ann if top_ann is not None else gwas_df


def plot_pca(eigenvec_path: Path, eigenval_path: Path, matched_path: Path, out_path: Path) -> None:
    """Plot 3: PCA population structure (PC1 vs PC2, PC1 vs PC3, variance explained)."""
    evec = pd.read_csv(eigenvec_path, sep=r"\s+")
    evals = pd.read_csv(eigenval_path, header=None, names=["eigenvalue"])
    matched = pd.read_csv(matched_path, sep="\t")

    evec["IID"] = evec["IID"].astype(str)
    matched["IID"] = matched["IID"].astype(str)
    merged = pd.merge(evec, matched[["IID", "phenotype_value"]], on="IID", how="left")
    var_exp = (evals["eigenvalue"] / evals["eigenvalue"].sum()) * 100.0

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))

    sc1 = axes[0].scatter(
        merged["PC1"],
        merged["PC2"],
        c=merged["phenotype_value"],
        cmap="viridis",
        s=18,
        alpha=0.8,
        edgecolors="none",
    )
    axes[0].set_xlabel(f"PC1 ({var_exp.iloc[0]:.1f}% var)")
    axes[0].set_ylabel(f"PC2 ({var_exp.iloc[1]:.1f}% var)")
    axes[0].set_title("PCA: PC1 vs PC2", fontweight="bold")
    axes[0].grid(alpha=0.3, linestyle="--")

    axes[1].scatter(
        merged["PC1"],
        merged["PC3"],
        c=merged["phenotype_value"],
        cmap="viridis",
        s=18,
        alpha=0.8,
        edgecolors="none",
    )
    axes[1].set_xlabel(f"PC1 ({var_exp.iloc[0]:.1f}% var)")
    axes[1].set_ylabel(f"PC3 ({var_exp.iloc[2]:.1f}% var)")
    axes[1].set_title("PCA: PC1 vs PC3", fontweight="bold")
    axes[1].grid(alpha=0.3, linestyle="--")
    fig.colorbar(sc1, ax=axes[1], label="Phenotype")

    pcs = [f"PC{i+1}" for i in range(len(var_exp))]
    axes[2].bar(pcs, var_exp.values, color="#4C72B0", edgecolor="black", linewidth=0.7)
    axes[2].set_ylabel("Variance Explained (%)")
    axes[2].set_title("Scree Plot (Top PCs)", fontweight="bold")
    axes[2].tick_params(axis="x", rotation=45)
    axes[2].grid(axis="y", alpha=0.3, linestyle="--")

    plt.suptitle("Population Genetic Structure (1002 Yeast Genomes)", fontsize=14, fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_manhattan(gwas_df: pd.DataFrame, bonf_thresh: float, pheno_name: str, out_path: Path) -> None:
    """Plot 4: Manhattan plot across all 16 nuclear chromosomes."""
    df = gwas_df.sort_values(["CHROM", "POS"]).copy()
    offset = 0
    chrom_centers = {}
    cum_pos = []
    for chrom, grp in df.groupby("CHROM", sort=True):
        pos = grp["POS"].values + offset
        cum_pos.append(pd.Series(pos, index=grp.index))
        chrom_centers[chrom] = (pos.min() + pos.max()) / 2.0
        offset = pos.max() + 50000
    df["CUM_POS"] = pd.concat(cum_pos)

    fig, ax = plt.subplots(figsize=(13, 5))
    colors = ["#2b5c8f", "#7aa6d6"]
    for chrom, grp in df.groupby("CHROM", sort=True):
        ax.scatter(
            grp["CUM_POS"],
            grp["LOG10P"],
            color=colors[chrom % 2],
            s=8,
            alpha=0.8,
            edgecolors="none",
        )

    bonf_log10 = -np.log10(bonf_thresh)
    ax.axhline(bonf_log10, color="#d62728", linestyle="--", linewidth=1.3, label=f"Bonferroni (p={bonf_thresh:.2e})")

    # Highlight significant SNPs
    sig = df[df["P"] <= bonf_thresh]
    if len(sig) > 0:
        ax.scatter(sig["CUM_POS"], sig["LOG10P"], color="#d62728", s=22, zorder=5)

    ax.set_xticks(list(chrom_centers.values()))
    ax.set_xticklabels([ROMAN_CHROMS[c] for c in chrom_centers.keys()], fontsize=9)
    ax.set_xlabel("S. cerevisiae Nuclear Chromosome", fontsize=11)
    ax.set_ylabel(r"$-\log_{10}(p)$", fontsize=11)
    ax.set_title(f"Genome-Wide Association Study — {pheno_name} (16 Nuclear Chromosomes)", fontsize=13, fontweight="bold")
    ax.legend(loc="upper right", frameon=True)
    ax.grid(axis="y", linestyle="--", alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_qq(gwas_df: pd.DataFrame, out_path: Path) -> float:
    """Plot 5: QQ plot and return genomic inflation factor lambda_GC."""
    pvals = np.sort(gwas_df["P"].values)
    n = len(pvals)
    expected = -np.log10(np.linspace(1 / (n + 1), n / (n + 1), n))
    observed = -np.log10(pvals)

    chi2_obs = stats.chi2.isf(pvals, df=1)
    lambda_gc = float(np.median(chi2_obs) / stats.chi2.ppf(0.5, df=1))

    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(expected, observed, s=10, color="#2b5c8f", alpha=0.75, edgecolors="none")
    max_val = max(expected.max(), observed.max()) * 1.05
    ax.plot([0, max_val], [0, max_val], color="#d62728", linestyle="--", linewidth=1.2, label="Expected (y = x)")
    ax.set_xlabel(r"Expected $-\log_{10}(p)$", fontsize=11)
    ax.set_ylabel(r"Observed $-\log_{10}(p)$", fontsize=11)
    ax.set_title(f"QQ Plot ($\\lambda_{{GC}} = {lambda_gc:.3f}$)", fontsize=13, fontweight="bold")
    ax.legend(loc="upper left")
    ax.grid(alpha=0.3, linestyle="--")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close(fig)
    return lambda_gc


def plot_genotype_vs_phenotype(
    raw_dosage_path: Path,
    matched_path: Path,
    lead_snp_id: str,
    lead_variant_label: str,
    lead_pval: float,
    pheno_name: str,
    out_path: Path,
) -> None:
    """Plot 6: Phenotype distribution stratified by genotype at the lead SNP."""
    geno = pd.read_csv(raw_dosage_path, sep=r"\s+")
    matched = pd.read_csv(matched_path, sep="\t")
    geno["IID"] = geno["IID"].astype(str)
    matched["IID"] = matched["IID"].astype(str)

    snp_cols = [c for c in geno.columns if c.startswith(f"{lead_snp_id}_") or c == lead_snp_id]
    if not snp_cols:
        raise ValueError(f"Lead SNP {lead_snp_id} not found in {raw_dosage_path}")
    snp_col = snp_cols[0]

    merged = pd.merge(matched[["IID", "phenotype_value"]], geno[["IID", snp_col]], on="IID", how="inner")
    merged = merged.dropna(subset=[snp_col, "phenotype_value"]).copy()
    merged["dosage"] = merged[snp_col].round().astype(int)

    groups = []
    labels = []
    for d, lbl in [(0, "0/0 (Ref/Ref)"), (1, "0/1 (Het)"), (2, "1/1 (Alt/Alt)")]:
        vals = merged.loc[merged["dosage"] == d, "phenotype_value"].values
        if len(vals) > 0:
            groups.append(vals)
            labels.append(f"{lbl}\n(n={len(vals)})")

    fig, ax = plt.subplots(figsize=(7, 5))
    bp = ax.boxplot(groups, labels=labels, patch_artist=True, widths=0.5)
    box_colors = ["#4C72B0", "#DD8452", "#55A868"]
    for patch, color in zip(bp["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)

    # Overlay jittered points
    for i, vals in enumerate(groups, start=1):
        jitter = np.random.default_rng(42).normal(i, 0.06, size=len(vals))
        ax.scatter(jitter, vals, color="black", s=10, alpha=0.45, zorder=3)

    ax.set_ylabel(f"Phenotype ({pheno_name})", fontsize=11)
    ax.set_xlabel("Genotype Dosage", fontsize=11)
    ax.set_title(
        f"Phenotype by Lead Variant Genotype\n{lead_variant_label} (p = {lead_pval:.2e})",
        fontsize=12,
        fontweight="bold",
    )
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate GWAS visualizations and summary tables.")
    parser.add_argument("--gwas", required=True)
    parser.add_argument("--qc-stats", required=True)
    parser.add_argument("--eigenvec", required=True)
    parser.add_argument("--eigenval", required=True)
    parser.add_argument("--matched", required=True)
    parser.add_argument("--lead-raw", required=True, help="PLINK .raw dosage file for lead SNP")
    parser.add_argument("--pheno-name", required=True)
    parser.add_argument("--snpeff-tsv", default="")
    parser.add_argument("--gff", default="")
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--out-top10", required=True)
    parser.add_argument("--out-summary", required=True)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    gwas_df = load_gwas_results(Path(args.gwas))
    m_tests = len(gwas_df)
    bonf_thresh = args.alpha / m_tests

    # 1. Variant filtering plot
    plot_variant_filtering(Path(args.qc_stats), out_dir / "01_variant_filtering.png")

    # 2. Functional consequences / genomic context plot
    snpeff_path = Path(args.snpeff_tsv) if args.snpeff_tsv else None
    gff_path = Path(args.gff) if args.gff else None
    gwas_df = plot_functional_consequences(
        gwas_df, snpeff_path, gff_path, out_dir / "02_functional_consequences.png"
    )

    # 3. PCA plot
    plot_pca(Path(args.eigenvec), Path(args.eigenval), Path(args.matched), out_dir / "03_pca_population.png")

    # 4. Manhattan plot
    plot_manhattan(gwas_df, bonf_thresh, args.pheno_name, out_dir / "04_manhattan_plot.png")

    # 5. QQ plot
    lambda_gc = plot_qq(gwas_df, out_dir / "05_qq_plot.png")

    # Top 10 variants
    top10 = gwas_df.sort_values("P").head(10).copy()
    top10["BONFERRONI_SIG"] = top10["P"] <= bonf_thresh
    cols = ["VARIANT_ID", "ID", "CHROM", "POS", "A1", "OBS_CT", "BETA", "SE", "P", "LOG10P", "BONFERRONI_SIG"]
    if "ANNOTATION" in top10.columns:
        cols.append("ANNOTATION")
    available_cols = [c for c in cols if c in top10.columns]
    Path(args.out_top10).parent.mkdir(parents=True, exist_ok=True)
    top10[available_cols].to_csv(args.out_top10, sep="\t", index=False)

    # 6. Genotype vs Phenotype plot for lead variant
    lead = top10.iloc[0]
    plot_genotype_vs_phenotype(
        Path(args.lead_raw),
        Path(args.matched),
        str(lead["ID"]),
        str(lead["VARIANT_ID"]),
        float(lead["P"]),
        args.pheno_name,
        out_dir / "06_genotype_vs_phenotype.png",
    )

    # Summary stats table
    sig_count = int((gwas_df["P"] <= bonf_thresh).sum())
    summary = pd.DataFrame(
        [
            {"metric": "phenotype", "value": args.pheno_name},
            {"metric": "snps_tested_M", "value": m_tests},
            {"metric": "bonferroni_threshold", "value": f"{bonf_thresh:.4e}"},
            {"metric": "bonferroni_neg_log10", "value": f"{-np.log10(bonf_thresh):.3f}"},
            {"metric": "bonferroni_significant_snps", "value": sig_count},
            {"metric": "genomic_inflation_lambda_gc", "value": f"{lambda_gc:.4f}"},
            {"metric": "lead_variant_id", "value": lead["VARIANT_ID"]},
            {"metric": "lead_variant_rsid", "value": lead["ID"]},
            {"metric": "lead_variant_p", "value": f"{lead['P']:.4e}"},
            {"metric": "lead_variant_beta", "value": f"{lead['BETA']:.4f}"},
        ]
    )
    Path(args.out_summary).parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out_summary, sep="\t", index=False)
    print(f"[visualize_results] Generated 6 figures in {out_dir}. M={m_tests}, sig={sig_count}, lambda_GC={lambda_gc:.3f}")


if __name__ == "__main__":
    main()
