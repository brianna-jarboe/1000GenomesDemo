#!/usr/bin/env python3
"""Build a per-population AF table from a 1000G VCF using bcftools."""

import argparse
import os
import shutil
import subprocess
import tempfile
from typing import Dict, List, Optional

import pandas as pd
import yaml


def load_config(config_path: str) -> Dict:
    with open(config_path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def detect_column(columns: List[str], candidates: List[str]) -> Optional[str]:
    lowered = {col.lower(): col for col in columns}
    for candidate in candidates:
        if candidate in lowered:
            return lowered[candidate]
    return None


def load_panel(panel_path: str, sample_col: Optional[str], super_pop_col: Optional[str]) -> pd.DataFrame:
    # Read the panel file, robustly handling separators
    try:
        panel = pd.read_csv(panel_path, sep=None, engine="python")
    except Exception:
        # Fallback to tab separation if auto-detection fails
        panel = pd.read_csv(panel_path, sep="\t")
        
    columns = panel.columns.tolist()
    
    def detect_column(cols: List[str], candidates: List[str]) -> Optional[str]:
        # Case-insensitive matching
        col_map = {c.lower(): c for c in cols}
        for cand in candidates:
            cand_lower = cand.lower()
            if cand_lower in col_map:
                return col_map[cand_lower]
        return None

    if sample_col is None:
        sample_col = detect_column(columns, ["sample", "sample_id", "sampleid", "individual", "individual_id"])
    if super_pop_col is None:
        super_pop_col = detect_column(columns, ["super_pop", "superpop", "super_population", "superpopulation"])
    
    if sample_col is None or super_pop_col is None:
        print(f"Available columns: {columns}")
        raise ValueError("Could not infer sample or super-population columns from panel file.")
    
    return panel.rename(columns={sample_col: "sample", super_pop_col: "super_pop"})[["sample", "super_pop"]]


def write_sample_lists(panel: pd.DataFrame, pops: List[str], work_dir: str) -> Dict[str, str]:
    sample_lists = {}
    for pop in pops:
        samples = panel.loc[panel["super_pop"] == pop, "sample"].dropna().unique().tolist()
        if not samples:
            raise ValueError(f"No samples found for super-population {pop}.")
        path = os.path.join(work_dir, f"samples_{pop}.txt")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write("\n".join(samples))
            handle.write("\n")
        sample_lists[pop] = path
    return sample_lists


def run_bcftools_pipeline(
    bcftools: str,
    vcf_path: str,
    targets_path: str,
    sample_list: str,
    out_tsv: str,
    threads: int,
) -> None:
    threads_arg = str(max(1, threads))
    
    # Use -T (targets-file) for a tab-separated chrom/pos regions file
    view_cmd = [
        bcftools,
        "view",
        "--threads",
        threads_arg,
        "--targets-file",
        targets_path,
        "--samples-file",
        sample_list,
        "--output-type",
        "u",
        vcf_path,
    ]
    
    # +fill-tags to calculate AF for the subset
    fill_cmd = [
        bcftools, 
        "+fill-tags", 
        "--output-type", 
        "u", 
        "--", 
        "-t", "AF"
    ]
    
    # Query to extract fields
    query_cmd = [
        bcftools, 
        "query", 
        "-f", 
        "%ID\t%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\n"
    ]

    with open(out_tsv, "w", encoding="utf-8") as out_handle:
        # Popen pipeline: view | fill-tags | query > out_tsv
        p1 = subprocess.Popen(view_cmd, stdout=subprocess.PIPE)
        p2 = subprocess.Popen(fill_cmd, stdin=p1.stdout, stdout=subprocess.PIPE)
        p3 = subprocess.Popen(query_cmd, stdin=p2.stdout, stdout=out_handle)
        
        # Close unused pipes
        if p1.stdout: p1.stdout.close()
        if p2.stdout: p2.stdout.close()
        
        p3.communicate()
        
        # Wait for all processes to finish and check exit codes
        rc1 = p1.wait()
        rc2 = p2.wait()
        rc3 = p3.wait()
        
        if rc1 != 0 or rc2 != 0 or rc3 != 0:
             raise RuntimeError(f"bcftools pipeline failed for {sample_list}")


def merge_tables(pop_tables: Dict[str, str]) -> pd.DataFrame:
    merged = None
    for pop, path in pop_tables.items():
        df = pd.read_csv(
            path,
            sep="\t",
            header=None,
            names=["id", "chrom", "pos", "ref", "alt", f"AF_{pop}"],
            dtype={"chrom": str, "pos": "Int64"},
        )
        if merged is None:
            merged = df
            continue
        merged = merged.merge(df, on=["chrom", "pos", "ref", "alt"], how="outer", suffixes=("", "_new"))
        merged["id"] = merged["id"].where(merged["id"].notna() & (merged["id"] != "."), merged["id_new"])
        merged = merged.drop(columns=["id_new"])
    if merged is None:
        raise RuntimeError("No population tables were generated.")
    return merged


def main() -> None:
    parser = argparse.ArgumentParser(description="Build per-population AF table from 1000G VCFs.")
    parser.add_argument("--vcf", required=True, help="Path to bgzipped, tabix-indexed VCF.")
    parser.add_argument("--panel", default="data/external/1000g_sample_panel.tsv", help="Sample panel TSV path.")
    parser.add_argument("--config", default="config/config.yaml", help="Config YAML path.")
    parser.add_argument("--out", required=True, help="Output TSV path.")
    parser.add_argument("--targets", required=True, help="bcftools regions file (chr:pos per line).")
    parser.add_argument("--pops", default="AFR,AMR,EAS,EUR,SAS", help="Comma-separated super-pops.")
    parser.add_argument("--sample-col", default=None, help="Override sample column name in panel.")
    parser.add_argument("--super-pop-col", default=None, help="Override super-pop column name in panel.")
    parser.add_argument("--bcftools", default="bcftools", help="bcftools executable path.")
    parser.add_argument("--threads", type=int, default=1, help="Threads for bcftools view/fill-tags.")
    args = parser.parse_args()

    if args.panel == "data/external/1000g_sample_panel.tsv" and not os.path.exists(args.panel):
        config = load_config(args.config)
        args.panel = config["1000g"]["sample_panel_url"]

    bcftools_path = shutil.which(args.bcftools)
    if bcftools_path is None:
        raise SystemExit("bcftools not found. Install it or set --bcftools to the binary path.")

    if not os.path.exists(args.targets):
        raise SystemExit("Targets file not found. Build it with scripts/build_targets.py.")

    panel = load_panel(args.panel, args.sample_col, args.super_pop_col)
    pops = [p.strip() for p in args.pops.split(",") if p.strip()]

    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    with tempfile.TemporaryDirectory() as work_dir:
        sample_lists = write_sample_lists(panel, pops, work_dir)
        pop_tables = {}
        for pop, sample_list in sample_lists.items():
            out_tsv = os.path.join(work_dir, f"af_{pop}.tsv")
            run_bcftools_pipeline(bcftools_path, args.vcf, args.targets, sample_list, out_tsv, args.threads)
            pop_tables[pop] = out_tsv

        merged = merge_tables(pop_tables)
        compression = "gzip" if args.out.endswith(".gz") else None
        merged.to_csv(args.out, sep="\t", index=False, compression=compression)


if __name__ == "__main__":
    main()
