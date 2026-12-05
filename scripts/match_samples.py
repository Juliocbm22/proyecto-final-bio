#!/usr/bin/env python3
"""
Module 13: match_samples
Integrates genotypes (PLINK .fam/.psam), phenotypes (1002 Yeast Genomes matrix),
and PCA covariates (.eigenvec) strictly by sample identifier using
pd.merge(..., validate="one_to_one").

Computes S_GWAS = S_genotypes ∩ S_phenotypes ∩ S_covariates.
Halts pipeline execution if duplicate IDs, ambiguous mappings, or inconsistencies
are detected.
"""

import argparse
import sys
from pathlib import Path
import pandas as pd


def load_genotype_ids(geno_file: Path) -> pd.DataFrame:
    """Load FID and IID from PLINK .fam or .psam."""
    if geno_file.suffix == ".psam":
        df = pd.read_csv(geno_file, sep=r"\s+")
        fid_col = "#FID" if "#FID" in df.columns else "FID"
        iid_col = "IID"
        out = pd.DataFrame({"FID": df[fid_col].astype(str), "IID": df[iid_col].astype(str)})
    else:
        df = pd.read_csv(
            geno_file,
            sep=r"\s+",
            header=None,
            names=["FID", "IID", "PID", "MID", "SEX", "PHENO"],
        )
        out = pd.DataFrame({"FID": df["FID"].astype(str), "IID": df["IID"].astype(str)})

    if out["IID"].duplicated().any():
        dups = out[out["IID"].duplicated()]["IID"].tolist()
        raise ValueError(f"Duplicate genotype IIDs detected: {dups[:10]}")
    return out


def load_covariates(eigenvec_file: Path, n_pcs: int) -> pd.DataFrame:
    """Load PCA eigenvectors from PLINK2 .eigenvec."""
    df = pd.read_csv(eigenvec_file, sep=r"\s+")
    if "#FID" in df.columns:
        df = df.rename(columns={"#FID": "FID"})
    if "FID" not in df.columns:
        # Handle headerless eigenvec if needed
        raise ValueError(f"Expected FID/IID header in {eigenvec_file}")

    df["FID"] = df["FID"].astype(str)
    df["IID"] = df["IID"].astype(str)
    if df["IID"].duplicated().any():
        dups = df[df["IID"].duplicated()]["IID"].tolist()
        raise ValueError(f"Duplicate covariate IIDs detected: {dups[:10]}")

    pc_cols = [f"PC{i}" for i in range(1, n_pcs + 1)]
    missing_pcs = [c for c in pc_cols if c not in df.columns]
    if missing_pcs:
        raise ValueError(f"Missing PC columns in {eigenvec_file}: {missing_pcs}")

    return df[["FID", "IID"] + pc_cols]


def load_phenotypes(pheno_file: Path, target_col: str) -> pd.DataFrame:
    """Load and validate quantitative phenotype column."""
    raw = pd.read_csv(pheno_file, sep="\t", index_col=0)
    if target_col not in raw.columns:
        raise ValueError(f"Phenotype column '{target_col}' not found in {pheno_file}")

    pheno = pd.DataFrame(
        {
            "phenotype_id": raw.index.astype(str),
            "phenotype_value": pd.to_numeric(raw[target_col], errors="coerce"),
        }
    )
    if pheno["phenotype_id"].duplicated().any():
        dups = pheno[pheno["phenotype_id"].duplicated()]["phenotype_id"].tolist()
        raise ValueError(f"Duplicate phenotype IDs detected: {dups[:10]}")
    return pheno


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate and match genotype, phenotype, and PCA covariate IDs.")
    parser.add_argument("--geno-ids", required=True, help="Path to PLINK .fam or .psam after QC")
    parser.add_argument("--phenotypes", required=True, help="Path to phenoMatrix_35ConditionsNormalizedByYPD.tab.gz")
    parser.add_argument("--phenotype-col", required=True, help="Target phenotype column name")
    parser.add_argument("--eigenvec", required=True, help="Path to PLINK2 .eigenvec")
    parser.add_argument("--mapping", required=False, default=None, help="Path to sample_id_mapping.tsv")
    parser.add_argument("--n-pcs", type=int, default=3, help="Number of PCs to include as covariates")
    parser.add_argument("--out-matched", required=True)
    parser.add_argument("--out-excluded", required=True)
    parser.add_argument("--out-pheno", required=True)
    parser.add_argument("--out-covar", required=True)
    parser.add_argument("--out-report", required=True)
    args = parser.parse_args()

    try:
        geno_df = load_genotype_ids(Path(args.geno_ids))
        covar_df = load_covariates(Path(args.eigenvec), args.n_pcs)
        pheno_df = load_phenotypes(Path(args.phenotypes), args.phenotype_col)

        # Build ID mapping table: default identity for standardized 1002 Yeast Genomes IDs,
        # overridden/verified by sample_id_mapping.tsv where provided.
        geno_df["phenotype_id"] = geno_df["IID"]
        if args.mapping and Path(args.mapping).exists():
            map_df = pd.read_csv(args.mapping, sep="\t", dtype=str)
            if map_df["canonical_id"].duplicated().any():
                raise ValueError("Duplicate canonical_id in sample_id_mapping.tsv")
            if map_df["phenotype_id"].duplicated().any():
                raise ValueError("Duplicate phenotype_id in sample_id_mapping.tsv")
            id_dict = dict(zip(map_df["published_vcf_id"], map_df["phenotype_id"]))
            geno_df["phenotype_id"] = geno_df["IID"].map(lambda x: id_dict.get(x, x))

        if geno_df["phenotype_id"].duplicated().any():
            raise ValueError("Ambiguous many-to-one mapping to phenotype_id detected.")

        # Strict one-to-one merges
        merged_gp = pd.merge(
            geno_df,
            pheno_df,
            on="phenotype_id",
            how="left",
            validate="one_to_one",
        )
        merged_all = pd.merge(
            merged_gp,
            covar_df,
            on=["FID", "IID"],
            how="left",
            validate="one_to_one",
        )

        pc_cols = [f"PC{i}" for i in range(1, args.n_pcs + 1)]
        valid_mask = merged_all["phenotype_value"].notna() & merged_all[pc_cols].notna().all(axis=1)

        matched_df = merged_all[valid_mask].copy()
        excluded_df = merged_all[~valid_mask].copy()

        def exclusion_reason(row: pd.Series) -> str:
            reasons = []
            if pd.isna(row["phenotype_value"]):
                reasons.append("missing_phenotype")
            if row[pc_cols].isna().any():
                reasons.append("missing_covariates")
            return ";".join(reasons)

        if len(excluded_df) > 0:
            excluded_df["reason"] = excluded_df.apply(exclusion_reason, axis=1)
        else:
            excluded_df["reason"] = pd.Series(dtype=str)

        if len(matched_df) < 3:
            raise RuntimeError(
                f"Too few matched samples ({len(matched_df)}) for GWAS after intersection."
            )

        # Ensure output directories exist
        for p in [args.out_matched, args.out_excluded, args.out_pheno, args.out_covar, args.out_report]:
            Path(p).parent.mkdir(parents=True, exist_ok=True)

        matched_df[["FID", "IID", "phenotype_id", "phenotype_value"] + pc_cols].to_csv(
            args.out_matched, sep="\t", index=False
        )
        excluded_df[["FID", "IID", "phenotype_id", "reason"]].to_csv(
            args.out_excluded, sep="\t", index=False
        )

        # PLINK2 phenotype file
        plink_pheno = matched_df[["FID", "IID", "phenotype_value"]].rename(
            columns={"phenotype_value": args.phenotype_col}
        )
        plink_pheno.to_csv(args.out_pheno, sep="\t", index=False)

        # PLINK2 covariate file
        plink_covar = matched_df[["FID", "IID"] + pc_cols]
        plink_covar.to_csv(args.out_covar, sep="\t", index=False)

        # Validation report
        report = pd.DataFrame(
            [
                {"metric": "genotyped_samples_post_qc", "value": len(geno_df)},
                {"metric": "phenotype_records_total", "value": len(pheno_df)},
                {"metric": "phenotype_records_non_na", "value": int(pheno_df["phenotype_value"].notna().sum())},
                {"metric": "covariate_samples", "value": len(covar_df)},
                {"metric": "matched_gwas_samples", "value": len(matched_df)},
                {"metric": "excluded_samples", "value": len(excluded_df)},
                {"metric": "validation_status", "value": "PASSED"},
            ]
        )
        report.to_csv(args.out_report, sep="\t", index=False)
        print(
            f"[match_samples] Validation PASSED: {len(matched_df)} matched samples "
            f"({len(excluded_df)} excluded) for phenotype '{args.phenotype_col}'."
        )

    except Exception as exc:
        print(f"[match_samples] VALIDATION FAILED: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
