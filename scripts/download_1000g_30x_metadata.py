#!/usr/bin/env python3
"""Download 1000G sample panel metadata for population labels."""

import argparse
import os

import requests
import yaml


def load_config(config_path: str) -> dict:
    with open(config_path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def main() -> None:
    parser = argparse.ArgumentParser(description="Download 1000G sample panel metadata.")
    parser.add_argument("--config", default="config/config.yaml", help="Path to config YAML.")
    parser.add_argument("--out", default="data/external/1000g_sample_panel.tsv", help="Output TSV path.")
    args = parser.parse_args()

    config = load_config(args.config)
    url = config["1000g"]["sample_panel_url"]

    response = requests.get(url, timeout=60)
    response.raise_for_status()

    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    with open(args.out, "wb") as handle:
        handle.write(response.content)


if __name__ == "__main__":
    main()
