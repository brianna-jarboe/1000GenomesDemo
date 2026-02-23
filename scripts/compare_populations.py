#!/usr/bin/env python3
"""Compare allele frequencies across populations from a prepared table."""

import argparse
import os

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare per-population allele frequencies.")
    parser.add_argument("--af-table", required=True, help="TSV with per-pop AF columns.")
    parser.add_argument(
        "--variants",
        required=False,
        help=(
            "Optional harmonized variants CSV (variants_combined.csv). "
            "If provided, variant annotations such as rsid, ClinVar IDs, "
            "and gene information will be merged into the output."
        ),
    )
    parser.add_argument("--out", required=True, help="Output CSV path.")
    args = parser.parse_args()

    # Load AF table and detect population columns
    af_df = pd.read_csv(args.af_table, sep="\t")
    pop_cols = [c for c in af_df.columns if c.startswith("AF_")]
    if not pop_cols:
        raise SystemExit("No AF_ columns found. Expect columns like AF_AFR, AF_EUR, etc.")

    # Optionally merge in variant annotations from the harmonized table
    if args.variants:
        var_df = pd.read_csv(args.variants)

        # We treat the AF table as the primary record and attach annotations
        # in two stages to avoid ambiguous coordinate-only joins:
        #   1) Prefer matching by VCF ID <-> rsid when possible.
        #   2) Fall back to chromosome/position only for records without a
        #      usable ID, accepting that these may be less specific.

        af_df = af_df.copy()

        # Stage 1: ID-based join (most specific)
        if "id" in af_df.columns:
            # Only treat true rsIDs as usable identifiers for direct
            # matching. Positional IDs (e.g. "1:942402:C:G") and
            # placeholders (".") should fall back to coordinate-based
            # matching in Stage 2.
            id_str = af_df["id"].astype(str)
            is_real_rsid = id_str.str.startswith("rs")
            has_id_mask = af_df["id"].notna() & (af_df["id"] != ".") & is_real_rsid
        else:
            has_id_mask = pd.Series(False, index=af_df.index)
        id_df = af_df[has_id_mask].copy()
        no_id_df = af_df[~has_id_mask].copy()

        merged_parts = []

        if not id_df.empty and "rsid" in var_df.columns:
            # Align column names for a clean key-based merge
            left_id = id_df.rename(columns={"id": "rsid"})

            merged_id = left_id.merge(
                var_df,
                on="rsid",
                how="left",
                suffixes=("", "_var"),
            )
            merged_parts.append(merged_id)
        else:
            merged_parts.append(id_df)

        # Stage 2: coordinate-based join for records without IDs
        if not no_id_df.empty:
            coord_left = no_id_df.copy()

            # Harmonized variants use chromosome values like "1", "2", ...
            # whereas the AF table uses "chr1", "chr2", ...
            # Create a normalized chromosome key without the "chr" prefix
            coord_left["chromosome"] = coord_left["chrom"].astype(str).str.replace(r"^chr", "", regex=True)
            coord_left["position"] = coord_left["pos"].astype("Int64")

            if "chromosome" in var_df.columns:
                var_df["chromosome"] = var_df["chromosome"].astype(str)
            if "position" in var_df.columns:
                var_df["position"] = var_df["position"].astype("Int64")

            if {"chromosome", "position"}.issubset(var_df.columns):
                merged_coord = coord_left.merge(
                    var_df,
                    on=["chromosome", "position"],
                    how="left",
                    suffixes=("", "_var"),
                )
                merged_parts.append(merged_coord)
            else:
                merged_parts.append(coord_left)

        merged_df = pd.concat(merged_parts, ignore_index=True)
    else:
        merged_df = af_df

    # Re-detect AF columns in case merging introduced similarly named fields
    pop_cols = [c for c in merged_df.columns if c.startswith("AF_")]

    # Harmonize identifier columns into explicit RSID and VCFID fields
    # for downstream analysis/plotting.
    #
    # - VCFID: always the raw VCF ID (can be positional or ".").
    # - RSID: a dbSNP-style rsID when known, otherwise NA.

    if "id" in merged_df.columns:
        merged_df["VCFID"] = merged_df["id"]

    # Prefer rsID coming from the harmonized variants table (true
    # annotation). If it's not present, fall back to a VCF ID that
    # already looks like an rsID.
    if "rsid" in merged_df.columns:
        merged_df["RSID"] = merged_df["rsid"]
    elif "id" in merged_df.columns:
        merged_df["RSID"] = merged_df["id"].where(
            merged_df["id"].astype(str).str.startswith("rs"),
            None,
        )

    merged_df["af_max"] = merged_df[pop_cols].max(axis=1)
    merged_df["af_min"] = merged_df[pop_cols].min(axis=1)
    merged_df["af_diff"] = merged_df["af_max"] - merged_df["af_min"]

    # Sanity check: when a harmonized variants table is supplied, every
    # AF row should correspond to at least one ClinVar or GWAS record
    # in that table (because the targets file is built from it). If we
    # still have rows without a source, it indicates a mismatch between
    # the AF table and variants_combined.csv.
    if args.variants and "source" in merged_df.columns:
        missing_source = merged_df["source"].isna().sum()
        if missing_source > 0:
            raise SystemExit(
                f"{missing_source} AF rows could not be matched to ClinVar/GWAS variants. "
                "Check that your AF table was built using target regions from the same "
                "variants_combined.csv used here."
            )

    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    merged_df.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
