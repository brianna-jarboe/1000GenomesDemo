#!/usr/bin/env python3
"""
Stream and slice 1000 Genomes 30X VCFs by chromosome using bcftools.
Only target regions are downloaded (no full VCF downloads).
"""

import argparse
import os
import shutil
import subprocess
import re
from typing import Dict, List, Optional
import yaml


def load_config(config_path: str) -> Dict:
    with open(config_path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_targets(targets_path: str) -> List[str]:
    """Extract chromosomes from targets file (BED/VCF/region format)."""
    chroms = set()

    with open(targets_path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            if ":" in line:
                chrom = line.split(":", 1)[0]
            else:
                chrom = re.split(r"\s+", line, maxsplit=1)[0]

            chrom = chrom.strip()
            if chrom.lower().startswith("chr"):
                chrom = chrom[3:]

            chroms.add(chrom)

    return sorted(chroms)


def iter_chroms(chroms_arg: Optional[str], targets_path: Optional[str]) -> List[str]:
    """Determine chromosomes to process."""
    if chroms_arg:
        return [c.strip() for c in chroms_arg.split(",") if c.strip()]

    if targets_path and os.path.exists(targets_path):
        return parse_targets(targets_path)

    return [str(c) for c in range(1, 23)] + ["X"]


def build_url(base_url: str, template: str, chrom: str) -> str:
    filename = template.format(CHR=chrom)
    return f"{base_url.rstrip('/')}/{filename}"


def slice_remote_vcf(vcf_url: str, targets_file: str, out_path: str) -> None:
    """Stream relevant regions of a remote VCF using bcftools."""

    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        print(f"✔ Skipping existing slice: {os.path.basename(out_path)}")
        return

    print(f"→ Slicing: {vcf_url}")

    cmd = [
        "bcftools", "view",
        "--targets-file", targets_file,
        "--output-type", "z",
        "--output", out_path,
        vcf_url
    ]

    try:
        subprocess.run(cmd, check=True)

        # Create local index for sliced VCF
        subprocess.run(["bcftools", "index", "-t", out_path], check=True)

        print(f"✔ Finished: {os.path.basename(out_path)}")

    except subprocess.CalledProcessError as e:
        print(f"✖ Error slicing {vcf_url}: {e}")
        if os.path.exists(out_path):
            os.remove(out_path)
        raise


def main() -> None:
    parser = argparse.ArgumentParser(description="Slice 1000G 30X VCFs via bcftools streaming.")
    parser.add_argument("--config", default="config/config.yaml", help="Config YAML path.")
    parser.add_argument("--out-dir", default="data/external/1000g_30x", help="Output directory.")
    parser.add_argument("--chroms", default=None, help="Comma-separated chromosomes (e.g., 1,2,3,X).")
    parser.add_argument("--targets", required=True, help="Targets file (BED/VCF/region list).")
    args = parser.parse_args()

    if not shutil.which("bcftools"):
        raise SystemExit("Error: bcftools not found in PATH.")

    if not os.path.exists(args.targets):
        raise SystemExit(f"Error: Targets file not found: {args.targets}")

    os.makedirs(args.out_dir, exist_ok=True)

    config = load_config(args.config)
    source = config.get("1000g_30x", {})

    base_url = source.get("base_url")
    template = source.get("vcf_template")
    template_x = source.get("vcf_template_x", template)
    template_y = source.get("vcf_template_y", None)

    if not base_url or not template:
        raise SystemExit("Error: Missing 1000g_30x configuration values.")

    chroms = iter_chroms(args.chroms, args.targets)

    print(f"Chromosomes to process: {', '.join(chroms)}")

    for chrom in chroms:
        chrom_upper = chrom.upper()

        if chrom_upper == "X" and template_x:
            vcf_url = build_url(base_url, template_x, "X")
        elif chrom_upper == "Y":
            if not template_y:
                print("Skipping chromosome Y (no template defined).")
                continue
            vcf_url = build_url(base_url, template_y, "Y")
        else:
            vcf_url = build_url(base_url, template, chrom)

        vcf_name = os.path.basename(vcf_url)
        out_vcf = os.path.join(args.out_dir, vcf_name)

        slice_remote_vcf(vcf_url, args.targets, out_vcf)

    print("All requested chromosomes processed.")


if __name__ == "__main__":
    main()