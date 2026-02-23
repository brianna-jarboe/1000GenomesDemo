#!/usr/bin/env python3
"""Concatenate per-chromosome AF tables into a single TSV."""

import argparse
import glob
import os
from typing import List

import pandas as pd


def expand_inputs(patterns: List[str]) -> List[str]:
    paths = []
    for item in patterns:
        paths.extend(glob.glob(item))
    return sorted(set(paths))


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge per-chromosome AF tables.")
    parser.add_argument("--inputs", nargs="+", required=True, help="Input TSVs or globs.")
    parser.add_argument("--out", required=True, help="Output TSV path.")
    args = parser.parse_args()

    inputs = expand_inputs(args.inputs)
    if not inputs:
        raise SystemExit("No input files found.")

    frames = []
    for path in inputs:
        frames.append(pd.read_csv(path, sep="\t", compression="infer"))

    merged = pd.concat(frames, ignore_index=True)
    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    compression = "gzip" if args.out.endswith(".gz") else None
    merged.to_csv(args.out, sep="\t", index=False, compression=compression)

    for path in inputs:
        try:
            os.remove(path)
        except OSError:
            pass


if __name__ == "__main__":
    main()
