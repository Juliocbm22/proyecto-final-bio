#!/usr/bin/env python3
"""
Module 1: prepare_samples
Selects 10 Saccharomyces cerevisiae strains from ENA project ERP014555
(Peter et al., 2018 - 1002 Yeast Genomes), verifies cross-repository
correspondence between ENA sequencing runs, phenotypic matrix, and published
genotypes, and generates:
  - config/sample_id_mapping.tsv
  - config/samples.tsv
"""

import argparse
import json
import re
import urllib.request
from pathlib import Path
import pandas as pd


ENA_FTP_BASE = "ftp://ftp.sra.ebi.ac.uk/vol1/fastq"
SRA_ESEARCH = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    "?db=sra&term=ERP014555&retmax=50&retmode=json"
)
SRA_ESUMMARY = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    "?db=sra&id={ids}&retmode=json"
)


def ena_fastq_urls(run_acc: str) -> tuple[str, str]:
    """Build deterministic ENA FTP URLs for paired-end FASTQ files."""
    prefix = run_acc[:6]
    # For 10-char accessions (ERR + 7 digits), ENA uses 00<last_digit> subfolder
    if len(run_acc) == 10:
        sub = f"00{run_acc[-1]}"
        base = f"{ENA_FTP_BASE}/{prefix}/{sub}/{run_acc}"
    else:
        base = f"{ENA_FTP_BASE}/{prefix}/{run_acc}"
    return f"{base}/{run_acc}_1.fastq.gz", f"{base}/{run_acc}_2.fastq.gz"


def fetch_sra_metadata(cache_path: Path) -> dict:
    """Fetch or load cached NCBI SRA metadata for ERP014555."""
    if cache_path.exists() and cache_path.stat().st_size > 100:
        with open(cache_path, "r", encoding="utf-8") as fh:
            return json.load(fh)

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(SRA_ESEARCH, timeout=30) as resp:
        search_data = json.loads(resp.read().decode("utf-8"))
    id_list = search_data["esearchresult"]["idlist"]
    url = SRA_ESUMMARY.format(ids=",".join(id_list))
    with urllib.request.urlopen(url, timeout=30) as resp:
        summary_data = json.loads(resp.read().decode("utf-8"))
    with open(cache_path, "w", encoding="utf-8") as fh:
        json.dump(summary_data, fh, indent=2)
    return summary_data


def parse_sra_records(summary_data: dict) -> pd.DataFrame:
    """Extract run accession, strain code, library layout, and biosample."""
    records = []
    result = summary_data.get("result", {})
    for uid in result.get("uids", []):
        entry = result[uid]
        expxml = entry.get("expxml", "")
        runs_xml = entry.get("runs", "")

        run_match = re.search(r'<Run acc="([^"]+)"', runs_xml)
        lib_match = re.search(r"<LIBRARY_NAME>([^<]+)</LIBRARY_NAME>", expxml)
        biosample_match = re.search(r"<Biosample>([^<]+)</Biosample>", expxml)
        is_paired = "<PAIRED" in expxml

        if not (run_match and lib_match and is_paired):
            continue

        run_acc = run_match.group(1)
        lib_name = lib_match.group(1)
        biosample = biosample_match.group(1) if biosample_match else "NA"

        # Library names follow patterns like BCM_CDAOSW_r1 -> strain code CDA
        strain_match = re.match(r"^[A-Z]+_([A-Z0-9]{3})OSW", lib_name)
        if not strain_match:
            continue
        strain_id = strain_match.group(1)

        records.append(
            {
                "canonical_id": strain_id,
                "run_accession": run_acc,
                "biosample": biosample,
                "library_name": lib_name,
            }
        )
    df = pd.DataFrame(records).drop_duplicates(subset=["canonical_id"], keep="first")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare 1002 Yeast Genomes sample manifest.")
    parser.add_argument("--phenotypes", required=True, help="Path to phenoMatrix_35ConditionsNormalizedByYPD.tab.gz")
    parser.add_argument("--fam", required=True, help="Path to 1011GWAS_matrix.fam")
    parser.add_argument("--phenotype-col", default="YPDCUSO410MM", help="Target quantitative phenotype column")
    parser.add_argument("--metadata-cache", default="data/metadata/sra_erp014555.json")
    parser.add_argument("--out-mapping", default="config/sample_id_mapping.tsv")
    parser.add_argument("--out-samples", default="config/samples.tsv")
    parser.add_argument("--n-strains", type=int, default=10)
    args = parser.parse_args()

    pheno_df = pd.read_csv(args.phenotypes, sep="\t", index_col=0)
    if args.phenotype_col not in pheno_df.columns:
        raise ValueError(f"Phenotype '{args.phenotype_col}' not found in {args.phenotypes}")
    valid_pheno_ids = set(pheno_df[args.phenotype_col].dropna().index.astype(str))

    fam_df = pd.read_csv(args.fam, sep=r"\s+", header=None, names=["FID", "IID", "PID", "MID", "SEX", "PHENO"])
    valid_geno_ids = set(fam_df["IID"].astype(str))

    summary_data = fetch_sra_metadata(Path(args.metadata_cache))
    sra_df = parse_sra_records(summary_data)

    # Keep only strains present in both phenotypes and published genotypes
    matched = sra_df[
        sra_df["canonical_id"].isin(valid_pheno_ids)
        & sra_df["canonical_id"].isin(valid_geno_ids)
    ].copy()

    if len(matched) < args.n_strains:
        raise RuntimeError(
            f"Only {len(matched)} matched paired-end strains found, expected {args.n_strains}."
        )

    selected = matched.head(args.n_strains).reset_index(drop=True)
    selected["phenotype_id"] = selected["canonical_id"]
    selected["published_vcf_id"] = selected["canonical_id"]
    selected["tier"] = ["initial_test" if i < 2 else "target" for i in range(len(selected))]

    mapping_cols = [
        "canonical_id",
        "phenotype_id",
        "run_accession",
        "published_vcf_id",
        "biosample",
        "library_name",
        "tier",
    ]
    out_mapping = Path(args.out_mapping)
    out_mapping.parent.mkdir(parents=True, exist_ok=True)
    selected[mapping_cols].to_csv(out_mapping, sep="\t", index=False)

    sample_rows = []
    for _, row in selected.iterrows():
        sid = row["canonical_id"]
        run = row["run_accession"]
        u1, u2 = ena_fastq_urls(run)
        sample_rows.append(
            {
                "sample_id": sid,
                "run_accession": run,
                "fastq_1": f"data/raw/{sid}_1.fastq.gz",
                "fastq_2": f"data/raw/{sid}_2.fastq.gz",
                "fastq_1_url": u1,
                "fastq_2_url": u2,
                "tier": row["tier"],
            }
        )
    out_samples = Path(args.out_samples)
    out_samples.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(sample_rows).to_csv(out_samples, sep="\t", index=False)

    print(f"[prepare_samples] Selected {len(selected)} verified paired-end strains for {args.phenotype_col}:")
    print(", ".join(selected["canonical_id"].tolist()))


if __name__ == "__main__":
    main()
