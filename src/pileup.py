"""
pileup.py
---------
Use pysam to add ONT + Illumina read support (depth, alleles, allele freq)
Parallelized with multiprocessing + progress bar
Optimized: each worker keeps BAMs open across all assigned tasks
"""

import pysam
import pandas as pd
import logging
import multiprocessing as mp
from collections import Counter
from tqdm import tqdm
import math


def add_read_support(issues_df, config):
    """Add ONT + Illumina read support for each flagged position"""
    backend = config["resources"].get("backend", "cpu")
    threads = config["resources"].get("threads", 4)

    logging.info(f"Pileup backend={backend}, threads={threads}")

    issues = [row.to_dict() for _, row in issues_df.iterrows()]

    # Split issues into chunks (so each worker can reuse BAMs)
    chunk_size = math.ceil(len(issues) / threads)
    chunks = [issues[i:i + chunk_size] for i in range(0, len(issues), chunk_size)]

    if backend == "cpu":
        with mp.Pool(processes=threads) as pool:
            results = list(
                tqdm(
                    pool.imap_unordered(_process_chunk, [(chunk, config) for chunk in chunks]),
                    total=len(chunks),
                    desc="Pileup (chunks)"
                )
            )
    elif backend == "cuda":
        logging.warning("CUDA backend not yet implemented → falling back to CPU")
        with mp.Pool(processes=threads) as pool:
            results = list(
                tqdm(
                    pool.imap_unordered(_process_chunk, [(chunk, config) for chunk in chunks]),
                    total=len(chunks),
                    desc="Pileup (chunks)"
                )
            )
    else:
        raise ValueError(f"Unsupported backend: {backend}")

    # Flatten chunk results
    flat_results = [r for chunk_res in results for r in chunk_res]
    return pd.DataFrame(flat_results)


def _process_chunk(args):
    """Worker: process a chunk of issues, keeping BAMs open"""
    chunk, config = args
    ont_bam = config["files"]["ont_bam"]
    ilm_bam = config["files"]["illumina_bam"]

    results = []
    with pysam.AlignmentFile(ont_bam, "rb") as ont, pysam.AlignmentFile(ilm_bam, "rb") as ilm:
        for row in chunk:
            pos = int(row["position"])

            # ONT
            ont_depth, ont_counts = _pileup_counts(ont, pos)
            row["ont_depth"] = ont_depth
            row["ont_counts"] = dict(ont_counts)
            row["ont_af"] = _calc_af(ont_counts)

            # Illumina
            ilm_depth, ilm_counts = _pileup_counts(ilm, pos)
            row["ilm_depth"] = ilm_depth
            row["ilm_counts"] = dict(ilm_counts)
            row["ilm_af"] = _calc_af(ilm_counts)

            results.append(row)

    return results


def _pileup_counts(bam, pos):
    """
    Return depth and allele counts at 1-based genome position.
    BAM uses 0-based indexing → subtract 1.
    """
    counts = Counter()
    depth = 0
    for pileupcolumn in bam.pileup(start=pos - 1, end=pos, truncate=True):
        if pileupcolumn.pos == pos - 1:
            depth = pileupcolumn.n
            for pileupread in pileupcolumn.pileups:
                if pileupread.is_del or pileupread.is_refskip:
                    continue
                base = pileupread.alignment.query_sequence[pileupread.query_position]
                counts[base] += 1
    return depth, counts


def _calc_af(counts):
    """Calculate allele frequency of the majority base"""
    if not counts:
        return 0.0
    total = sum(counts.values())
    top = max(counts.values())
    return top / total if total > 0 else 0.0
