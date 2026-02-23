#!/usr/bin/env python3
"""Harmonize ClinVar and GWAS Catalog variants into a single table with assembly info."""

import argparse
import os
from typing import Optional

import pandas as pd


def normalize_rsid(value: Optional[str]) -> Optional[str]:
    """Normalize rsID values, treating NaN/placeholder entries as missing.

    This avoids creating artificial IDs like "rsnan" when the original
    value is a pandas NaN or an empty placeholder.
    """

    if value is None:
        return None

    # Handle pandas-style NaN explicitly
    if isinstance(value, float) and pd.isna(value):
        return None

    text = str(value).strip()
    if not text:
        return None

    # Common placeholders that shouldn't become rsIDs
    if text.lower() in {"nan", "na", "none", "."}:
        return None

    return text if text.startswith("rs") else f"rs{text}"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Harmonize ClinVar and GWAS Catalog variant tables."
    )
    parser.add_argument("--clinvar", required=True, help="ClinVar CSV path.")
    parser.add_argument("--gwas", required=True, help="GWAS Catalog CSV path.")
    parser.add_argument("--out", required=True, help="Output CSV path.")
    args = parser.parse_args()

    clinvar = pd.read_csv(args.clinvar, dtype={"chromosome": str, "position": float})
    gwas = pd.read_csv(args.gwas, dtype={"chromosome": str, "position": float})

    clinvar_out = pd.DataFrame(
        {
            "rsid": clinvar.get("rsid").map(normalize_rsid),
            "source": "clinvar",
            "trait": clinvar.get("trait"),
            "study_accession": None,
            "pvalue": None,
            "chromosome": clinvar.get("chromosome"),
            "position": clinvar.get("position"),
            "assembly": "GRCh38",  # ClinVar default
            "risk_allele": None,
            "risk_allele_frequency": None,
            # ClinVar-specific annotations
            "clinvar_id": clinvar.get("clinvar_id"),
            "clinvar_title": clinvar.get("title"),
            "clinvar_clinsig": clinvar.get("clinical_significance"),
            "clinvar_genes": clinvar.get("genes"),
            # GWAS-specific fields not applicable for ClinVar
            "gwas_mapped_genes": None,
            "gwas_reported_genes": None,
            # Backwards-compatible notes column
            "notes": clinvar.get("clinical_significance"),
        }
    )

    gwas_out = pd.DataFrame(
        {
            "rsid": gwas.get("variant_id").map(normalize_rsid),
            "source": "gwas_catalog",
            "trait": gwas.get("trait"),
            "study_accession": gwas.get("study_accession"),
            "pvalue": gwas.get("pvalue"),
            "chromosome": gwas.get("chromosome"),
            "position": gwas.get("position"),
            # GWAS Catalog API currently returns GRCh38 coordinates for these traits.
            # We hard-code GRCh38 here to ensure consistent downstream filtering
            # in build_targets.py, which restricts to GRCh38.
            "assembly": "GRCh38",
            "risk_allele": gwas.get("risk_allele"),
            "risk_allele_frequency": gwas.get("risk_allele_frequency"),
            # GWAS-specific annotations
            "clinvar_id": None,
            "clinvar_title": None,
            "clinvar_clinsig": None,
            "clinvar_genes": None,
            "gwas_mapped_genes": gwas.get("mapped_genes"),
            "gwas_reported_genes": gwas.get("reported_genes"),
            # Backwards-compatible notes column
            "notes": gwas.get("reported_trait"),
        }
    )

    # Combine and remove exact duplicates. We intentionally keep
    # records without rsIDs so they can still contribute coordinates
    # and ClinVar/GWAS annotations downstream.
    combined = pd.concat([clinvar_out, gwas_out], ignore_index=True)
    combined = combined.drop_duplicates()

    # Ensure chromosome is string and position is integer if possible
    combined["chromosome"] = combined["chromosome"].astype(str)
    combined["position"] = combined["position"].astype(pd.Int64Dtype())

    # Write output
    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    combined.to_csv(args.out, index=False)

    print(f"Harmonized table written to {args.out} with {len(combined)} variants.")


if __name__ == "__main__":
    main()