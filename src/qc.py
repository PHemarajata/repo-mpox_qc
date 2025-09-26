"""
qc.py
-----
Classify Nextclade issues as Real / Artifact / Manual Review
based on read support (ONT + Illumina) and thresholds from config
"""

import pandas as pd
import logging


def classify_issues(df, config):
    """Add QC classification column to issues DataFrame"""
    thresholds = config.get("thresholds", {})
    min_ont_depth = thresholds.get("min_ont_depth", 10)
    min_ilm_depth = thresholds.get("min_illumina_depth", 30)
    min_af = thresholds.get("min_allele_freq", 0.8)

    results = []
    for _, row in df.iterrows():
        entry = row.to_dict()

        ont_depth = entry.get("ont_depth", 0)
        ilm_depth = entry.get("ilm_depth", 0)
        ont_af = entry.get("ont_af", 0.0)
        ilm_af = entry.get("ilm_af", 0.0)

        # Default classification
        classification = "manual_review"
        reason = "unclassified"

        # Case 1: Low coverage
        if ont_depth < min_ont_depth or ilm_depth < min_ilm_depth:
            classification = "uncertain"
            reason = f"low coverage (ONT={ont_depth}, ILM={ilm_depth})"

        else:
            # Case 2: Concordant high-AF calls → Real
            if ont_af >= min_af and ilm_af >= min_af:
                classification = "real"
                reason = f"concordant, AF≥{min_af}"

            # Case 3: Discordant → Manual Review
            elif abs(ont_af - ilm_af) > 0.2:  # discordance threshold
                classification = "manual_review"
                reason = f"discordant AF (ONT={ont_af:.2f}, ILM={ilm_af:.2f})"

            # Case 4: Unclear → Uncertain
            else:
                classification = "uncertain"
                reason = f"ambiguous AF (ONT={ont_af:.2f}, ILM={ilm_af:.2f})"

        entry["qc_classification"] = classification
        entry["qc_reason"] = reason
        results.append(entry)

    out = pd.DataFrame(results)
    logging.info(f"Classified {len(out)} issues")
    return out
