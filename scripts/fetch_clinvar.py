#!/usr/bin/env python3
"""Fetch ClinVar germline variants for a given trait using history mode.

By default, if you pass just a trait name (e.g. "lung cancer") the script
will query ClinVar with the E-utilities term:

    "<trait>"[Condition] AND germline[Origin]

You can also pass a full custom term via --term if you need more control.
"""

import argparse
import csv
import os
import time
from typing import Dict, List, Optional, Tuple

import requests
import yaml


def retry_request(func, max_retries=3, base_delay=1):
    """Retry a request function with exponential backoff."""
    for attempt in range(max_retries):
        try:
            return func()
        except (
            requests.exceptions.ChunkedEncodingError,
            requests.exceptions.ConnectionError,
            requests.exceptions.Timeout,
        ) as e:
            if attempt == max_retries - 1:
                raise
            delay = base_delay * (2 ** attempt)
            print(
                f"Network error: {e}. Retrying in {delay}s "
                f"(attempt {attempt + 1}/{max_retries})"
            )
            time.sleep(delay)


def load_config(config_path: str) -> Dict:
    with open(config_path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def esearch_history(
    base_url: str,
    db: str,
    term: str,
    api_key: Optional[str],
) -> Tuple[str, str, int]:
    """Run esearch with history enabled."""
    params = {
        "db": db,
        "term": term,
        "usehistory": "y",
        "retmode": "json",
    }
    if api_key:
        params["api_key"] = api_key

    response = requests.get(f"{base_url}/esearch.fcgi", params=params, timeout=120)
    response.raise_for_status()
    data = response.json()["esearchresult"]

    return data["webenv"], data["querykey"], int(data["count"])


def esummary_history(
    base_url: str,
    db: str,
    webenv: str,
    query_key: str,
    retstart: int,
    retmax: int,
    api_key: Optional[str],
) -> Dict:
    """Fetch summary records using history server."""
    def _fetch():
        params = {
            "db": db,
            "query_key": query_key,
            "WebEnv": webenv,
            "retstart": retstart,
            "retmax": retmax,
            "retmode": "json",
        }
        if api_key:
            params["api_key"] = api_key

        response = requests.get(
            f"{base_url}/esummary.fcgi", params=params, timeout=120
        )
        response.raise_for_status()
        return response.json()["result"]

    return retry_request(_fetch)


def extract_rsid(record: Dict) -> Optional[str]:
    variation_set = record.get("variation_set", [])
    for item in variation_set:
        rsid = item.get("rsid")
        if rsid:
            return f"rs{rsid}" if isinstance(rsid, int) else str(rsid)

        for xref in item.get("variation_xrefs", []):
            if xref.get("db_source") == "dbSNP":
                rsid = xref.get("db_id")
                if rsid:
                    return f"rs{rsid}" if isinstance(rsid, int) else str(rsid)
    return None


def extract_location(record: Dict, target_assembly="GRCh38") -> Tuple[Optional[str], Optional[int]]:
    variation_set = record.get("variation_set", [])
    for item in variation_set:
        for loc in item.get("variation_loc", []):
            if loc.get("assembly_name") == target_assembly:
                chrom = loc.get("chr")
                start = loc.get("start")
                if chrom is not None and start is not None:
                    return chrom, start
    return None, None


def extract_genes(record: Dict) -> str:
    genes = record.get("genes", [])
    symbols = [g.get("symbol") for g in genes if g.get("symbol")]
    return ";".join(sorted(set(symbols)))


def extract_clinsig(record: Dict) -> Optional[str]:
    """Return the ClinVar clinical significance classification.

    For germline records the primary label lives under
    ``germline_classification.description`` (e.g. "Pathogenic",
    "Uncertain significance"). We fall back to older/alternative
    locations only if that is missing.
    """

    # Preferred: germline classification block
    germline = record.get("germline_classification")
    if isinstance(germline, dict):
        desc = germline.get("description")
        if isinstance(desc, str) and desc.strip():
            return desc.strip()

    # Historical/secondary: clinical_significance.description
    cs = record.get("clinical_significance")
    if isinstance(cs, dict):
        desc = cs.get("description")
        if isinstance(desc, str) and desc.strip():
            return desc.strip()

    # As a last resort, accept a plain string value
    if isinstance(cs, str) and cs.strip():
        return cs.strip()

    return None


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fetch ClinVar germline variants for a trait."
    )
    parser.add_argument(
        "--term",
        default="lung cancer",
        help=(
            "Trait name or full ClinVar search term. "
            "If the value does not contain '[' or ']', it is treated as a "
            "trait name and expanded to '""<trait>""[Condition] AND germline[Origin]'."
        ),
    )
    parser.add_argument(
        "--config", default="config/config.yaml", help="Path to config YAML."
    )
    parser.add_argument(
        "--out",
        default="data/raw/clinvar_lung_cancer_germline.csv",
        help="Output CSV path.",
    )
    parser.add_argument("--batch-size", type=int, default=500)
    parser.add_argument("--sleep", type=float, default=0.2)
    args = parser.parse_args()

    # Allow simple trait names while still using the precise ClinVar query
    if "[" in args.term or "]" in args.term:
        search_term = args.term
    else:
        search_term = f'"{args.term}"[Condition] AND germline[Origin]'

    config = load_config(args.config)
    base_url = config["clinvar"]["base_url"]
    db = config["clinvar"]["db"]
    api_key = os.getenv(config["clinvar"]["api_key_env"], None)

    if not api_key:
        print("Warning: No NCBI API key detected (rate limit ~3 req/sec).")

    print(f"Searching ClinVar for: {search_term}")
    webenv, query_key, total_count = esearch_history(
        base_url, db, search_term, api_key
    )

    print(f"Total records found: {total_count}")
    rows = []

    try:
        for retstart in range(0, total_count, args.batch_size):
            print(
                f"Fetching records {retstart + 1}-"
                f"{min(retstart + args.batch_size, total_count)}..."
            )

            result = esummary_history(
                base_url,
                db,
                webenv,
                query_key,
                retstart,
                args.batch_size,
                api_key,
            )

            for uid, record in result.items():
                if uid == "uids":
                    continue

                chrom, pos = extract_location(record)

                rows.append(
                    {
                        "clinvar_id": uid,
                        "title": record.get("title"),
                        "rsid": extract_rsid(record),
                        "clinical_significance": extract_clinsig(record),
                        "genes": extract_genes(record),
                        "chromosome": chrom,
                        "position": pos,
                        "source": "clinvar",
                        "trait": args.term,
                    }
                )

            print(f"Collected {len(rows)} variants so far...")
            time.sleep(args.sleep)

    except KeyboardInterrupt:
        print("\nInterrupted — saving collected variants.")
    except Exception as e:
        print(f"\nError encountered: {e} — saving collected variants.")

    output_dir = os.path.dirname(args.out)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    fieldnames = [
        "clinvar_id",
        "title",
        "rsid",
        "clinical_significance",
        "genes",
        "chromosome",
        "position",
        "source",
        "trait",
    ]

    print(f"Writing {len(rows)} variants to {args.out}...")
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        if rows:
            writer.writerows(rows)

    print("Done.")


if __name__ == "__main__":
    main()