#!/usr/bin/env python3
"""Build a bcftools regions file from the combined variant table.

This script is assembly-aware and, by default, restricts to GRCh38
coordinates, which matches the 1000G 30X VCFs used downstream.
"""

import argparse
import os

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Build a regions file for bcftools from variant coordinates.")
    parser.add_argument(
        "--variants",
        default="data/processed/variants_combined.csv",
        help="Combined variant CSV with chromosome and position columns.",
    )
    parser.add_argument("--out", default="data/processed/target_regions.txt", help="Output regions file.")
    parser.add_argument("--chrom-col", default="chromosome", help="Chromosome column name.")
    parser.add_argument("--pos-col", default="position", help="Position column name.")
    parser.add_argument("--assembly-col", default="assembly", help="Assembly column name (e.g., 'assembly').")
    parser.add_argument("--assembly", default="GRCh38", help="Assembly to keep (e.g., 'GRCh38').")
    parser.add_argument("--chr-prefix", default="", help="Prefix to add to chromosome (e.g., 'chr').")
    args = parser.parse_args()

    df = pd.read_csv(args.variants)
    missing = [col for col in (args.chrom_col, args.pos_col, args.assembly_col) if col not in df.columns]
    if missing:
        raise SystemExit(f"Variants file missing required columns: {', '.join(missing)}")

    # Restrict to the desired assembly
    df = df[df[args.assembly_col] == args.assembly]
    if df.empty:
        raise SystemExit(f"No variants found for assembly {args.assembly}.")

    coords = df[[args.chrom_col, args.pos_col]].dropna()
    coords[args.pos_col] = pd.to_numeric(coords[args.pos_col], errors="coerce")
    coords = coords.dropna()

    chrom = coords[args.chrom_col].astype(str).str.strip()
    if args.chr_prefix:
        chrom = chrom.apply(
            lambda value: value if value.startswith(args.chr_prefix) else f"{args.chr_prefix}{value}"
        )

    coords = pd.DataFrame({"chrom": chrom, "pos": coords[args.pos_col].astype(int)})
    coords = coords.drop_duplicates().sort_values(["chrom", "pos"])

    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as handle:
        for _, row in coords.iterrows():
            # Use tab separation which is safer for bcftools
            handle.write(f"{row['chrom']}\t{row['pos']}\n")


if __name__ == "__main__":
    main()
