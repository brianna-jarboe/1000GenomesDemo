#!/usr/bin/env python3
"""Research-grade GWAS Catalog variant fetcher with resume, logging, pagination, and assembly tracking."""

import argparse
import csv
import logging
import os
import sys
import time
from datetime import datetime
from typing import Dict, List, Optional, Set, Tuple

import requests
import yaml
from tqdm import tqdm


RETRY_STATUS_CODES = {429, 500, 502, 503, 504}


# -------------------------
# Logging Setup
# -------------------------

def setup_logging(log_path: str):
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.FileHandler(log_path),
            logging.StreamHandler(sys.stdout),
        ],
    )


# -------------------------
# Retry Logic
# -------------------------

def retry_request(func, max_retries=5, base_delay=1.0):
    for attempt in range(max_retries):
        try:
            return func()
        except requests.exceptions.HTTPError as e:
            status = e.response.status_code
            if status in RETRY_STATUS_CODES and attempt < max_retries - 1:
                delay = base_delay * (2 ** attempt)
                logging.warning(f"HTTP {status}. Retrying in {delay:.1f}s...")
                time.sleep(delay)
                continue
            raise
        except (
            requests.exceptions.ConnectionError,
            requests.exceptions.Timeout,
            requests.exceptions.ChunkedEncodingError,
        ) as e:
            if attempt < max_retries - 1:
                delay = base_delay * (2 ** attempt)
                logging.warning(f"Network error: {e}. Retrying in {delay:.1f}s...")
                time.sleep(delay)
                continue
            raise


def fetch_json(url: str, params: Optional[Dict], timeout: int = 120) -> Dict:
    def _fetch():
        r = requests.get(url, params=params, timeout=timeout)
        r.raise_for_status()
        return r.json()
    return retry_request(_fetch)


# -------------------------
# Pagination
# -------------------------

def iter_pages(url: str, params: Optional[Dict], sleep: float = 0.1):
    next_url = url
    next_params = params

    while next_url:
        payload = fetch_json(next_url, next_params)
        embedded = payload.get("_embedded", {})

        if "studies" in embedded:
            page_items = embedded["studies"]
        elif "associations" in embedded:
            page_items = embedded["associations"]
        elif "singleNucleotidePolymorphisms" in embedded:
            page_items = embedded["singleNucleotidePolymorphisms"]
        else:
            page_items = []

        yield page_items

        next_url = payload.get("_links", {}).get("next", {}).get("href")
        next_params = None
        time.sleep(sleep)


# -------------------------
# Study Fetching
# -------------------------

def fetch_all_studies(base_url: str, trait: str, page_size: int):
    endpoints = [
        (f"{base_url}/studies/search/findByEfoTrait", {"trait": trait}),
        (f"{base_url}/studies/search/findByDiseaseTrait", {"diseaseTrait": trait}),
    ]

    studies = {}

    for url, params in endpoints:
        params["size"] = page_size
        logging.info(f"Querying {url}")

        try:
            for page in iter_pages(url, params):
                for study in page:
                    acc = study.get("accessionId")
                    if acc:
                        studies[acc] = study
        except requests.exceptions.HTTPError as e:
            if e.response.status_code == 404:
                logging.warning(f"Endpoint not found (404): {url} - skipping")
                continue
            raise

    logging.info(f"Total unique studies: {len(studies)}")
    return list(studies.values())


# -------------------------
# SNP Fetching
# -------------------------

def get_association_snps(assoc: Dict, sleep: float = 0.1) -> List[Dict]:
    snps_link = assoc.get("_links", {}).get("snps", {}).get("href")
    if not snps_link:
        return []

    all_snps = []

    try:
        for page in iter_pages(snps_link, {"size": 100}, sleep):
            all_snps.extend(page)
        return all_snps
    except Exception as e:
        logging.warning(f"Failed to fetch SNPs for association: {e}")
        return []


def extract_variant_info(assoc: Dict, snp: Dict) -> Dict:
    # ---- RSID ----
    rsid = snp.get("rsId")
    if rsid and not str(rsid).startswith("rs"):
        rsid = f"rs{rsid}"

    # ---- Location ----
    chrom = None
    pos = None
    assembly = None

    locations = snp.get("locations", [])
    if locations:
        loc = locations[0]
        chrom = loc.get("chromosomeName")
        pos = loc.get("chromosomePosition")
        assembly = loc.get("assemblyName")

    # ---- Risk Allele ----
    risk_allele = None
    loci = assoc.get("loci", [])

    if rsid:
        for locus in loci:
            for allele in locus.get("strongestRiskAlleles", []):
                name = allele.get("riskAlleleName")
                if name and rsid in name:
                    risk_allele = name
                    break
            if risk_allele:
                break

    if not risk_allele and loci:
        risk_alleles = loci[0].get("strongestRiskAlleles", [])
        if risk_alleles:
            risk_allele = risk_alleles[0].get("riskAlleleName")

    return {
        "variant_id": rsid,
        "chromosome": chrom,
        "position": pos,
        "assembly": assembly,
        "risk_allele": risk_allele,
    }


def extract_author_reported_genes(assoc: Dict) -> Optional[str]:
    """Extract author-reported gene symbols from the association JSON.

    The GWAS Catalog REST API nests author-reported genes under
    ``loci[].authorReportedGenes[].geneName`` as shown in the examples
    you provided. We collect all unique geneName values across loci
    and return them as a semicolon-separated string.
    """

    genes: Set[str] = set()

    for locus in assoc.get("loci", []) or []:
        for g in locus.get("authorReportedGenes", []) or []:
            name = g.get("geneName")
            if isinstance(name, str) and name.strip():
                genes.add(name.strip())

    if not genes:
        return None
    return ";".join(sorted(genes))


# -------------------------
# Resume Support
# -------------------------

def load_processed_studies(checkpoint_file: str):
    if not os.path.exists(checkpoint_file):
        return set()
    with open(checkpoint_file) as f:
        return set(line.strip() for line in f)


def save_processed_study(checkpoint_file: str, accession: str):
    with open(checkpoint_file, "a") as f:
        f.write(accession + "\n")


# -------------------------
# Main
# -------------------------

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trait", default="lung cancer")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out", default="data/raw/gwas_lung_cancer.csv")
    parser.add_argument("--log", default="gwas_fetch.log")
    parser.add_argument("--checkpoint", default="gwas_checkpoint.txt")
    parser.add_argument("--sleep", type=float, default=0.2)
    args = parser.parse_args()

    # Ensure directories for log and checkpoint files exist, if specified
    log_dir = os.path.dirname(args.log)
    if log_dir:
        os.makedirs(log_dir, exist_ok=True)
    checkpoint_dir = os.path.dirname(args.checkpoint)
    if checkpoint_dir:
        os.makedirs(checkpoint_dir, exist_ok=True)

    setup_logging(args.log)

    config = yaml.safe_load(open(args.config))
    base_url = config["gwas_catalog"]["base_url"].rstrip("/")
    page_size = config["gwas_catalog"]["page_size"]

    logging.info(f"Starting GWAS fetch for trait: {args.trait}")

    studies = fetch_all_studies(base_url, args.trait, page_size)

    processed = load_processed_studies(args.checkpoint)
    logging.info(f"Resuming — {len(processed)} studies already processed.")

    out_dir = os.path.dirname(args.out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    fieldnames = [
        "study_accession",
        "reported_trait",
        "variant_id",
        "pvalue",
        "risk_allele",
        "risk_allele_frequency",
        "chromosome",
        "position",
        "assembly",
        "mapped_genes",
        "reported_genes",
        "source",
        "trait",
    ]

    file_exists = os.path.exists(args.out)
    seen_variants: Set[Tuple[str, str]] = set()

    with open(args.out, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        if not file_exists:
            writer.writeheader()

        start_time = datetime.now()
        total_variants = 0

        for study in tqdm(studies, desc="Studies"):
            acc = study.get("accessionId")
            if not acc or acc in processed:
                continue

            assoc_link = study.get("_links", {}).get("associations", {}).get("href")
            if not assoc_link:
                continue

            try:
                for page in tqdm(
                    iter_pages(assoc_link, {"size": page_size}, args.sleep),
                    desc=f"  {acc}",
                    leave=False,
                ):
                    for assoc in page:
                        time.sleep(args.sleep)
                        snps = get_association_snps(assoc, args.sleep)

                        for snp in snps:
                            info = extract_variant_info(assoc, snp)
                            variant_id = info["variant_id"]

                            if not variant_id:
                                continue

                            key = (acc, variant_id)
                            if key in seen_variants:
                                continue
                            seen_variants.add(key)

                            # Gene information: prefer authorReportedGenes from loci,
                            # which currently exposes geneName values as in the
                            # association JSON examples, and fall back to any
                            # top-level mappedGenes/reportedGenes strings if present.
                            reported_genes = extract_author_reported_genes(assoc)

                            mapped = assoc.get("mappedGenes") or assoc.get("mappedGene")

                            def _normalize_genes(val):
                                if not val:
                                    return None
                                parts = [p.strip() for p in str(val).replace(";", ",").split(",")]
                                uniq = sorted({p for p in parts if p})
                                return ";".join(uniq) if uniq else None

                            mapped_genes = _normalize_genes(mapped)

                            writer.writerow(
                                {
                                    "study_accession": acc,
                                    "reported_trait": study.get("reportedTrait"),
                                    "variant_id": variant_id,
                                    "pvalue": assoc.get("pvalue"),
                                    "risk_allele": info["risk_allele"],
                                    "risk_allele_frequency": assoc.get("riskFrequency"),
                                    "chromosome": info["chromosome"],
                                    "position": info["position"],
                                    "assembly": info["assembly"],
                                    "mapped_genes": mapped_genes,
                                    "reported_genes": reported_genes,
                                    "source": "gwas_catalog",
                                    "trait": args.trait,
                                }
                            )
                            total_variants += 1

                    handle.flush()

                save_processed_study(args.checkpoint, acc)

            except Exception as e:
                logging.error(f"Error processing study {acc}: {e}")
                continue

        elapsed = (datetime.now() - start_time).total_seconds()
        rate = total_variants / elapsed if elapsed > 0 else 0

        logging.info("Finished.")
        logging.info(f"Total variants written: {total_variants}")
        logging.info(f"Elapsed time: {elapsed:.1f}s")
        logging.info(f"Rate: {rate:.2f} variants/sec")


if __name__ == "__main__":
    main()