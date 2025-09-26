"""
parser.py
---------
Parse Nextclade JSON into a tidy DataFrame of QC issues
"""

import json
import pandas as pd
import logging
from pathlib import Path


def parse_nextclade(config):
    """Parse Nextclade JSON file into DataFrame of issues"""
    nc_path = Path(config["files"]["nextclade_json"])
    if not nc_path.exists():
        raise FileNotFoundError(f"Nextclade JSON not found: {nc_path}")

    logging.info(f"Parsing Nextclade JSON: {nc_path}")
    with open(nc_path, "r") as f:
        data = json.load(f)

    issues = []
    for result in data.get("results", []):
        seq_name = result.get("seqName", "unknown")

        # === Frameshifts ===
        for fs in result.get("frameShifts", []):
            pos = _extract_pos(fs)
            issues.append({
                "sequence": seq_name,
                "issue_type": "frameshift",
                "gene": fs.get("cdsName", "unknown"),
                "position": pos,
                "details": json.dumps(fs)
            })

        # === Stop codons ===
        qc_stop = result.get("qc", {}).get("stopCodons", {})
        for sc in qc_stop.get("stopCodons", []):
            nuc_pos = sc.get("codon", 0) * 3
            issues.append({
                "sequence": seq_name,
                "issue_type": "stop_codon",
                "gene": sc.get("cdsName", "unknown"),
                "position": nuc_pos,
                "details": json.dumps(sc)
            })

        for aa_sub in result.get("aaSubstitutions", []):
            if aa_sub.get("qryAa") == "*":
                nuc_pos = aa_sub.get("pos", 0) * 3
                issues.append({
                    "sequence": seq_name,
                    "issue_type": "stop_codon",
                    "gene": aa_sub.get("cdsName", "unknown"),
                    "position": nuc_pos,
                    "details": json.dumps(aa_sub)
                })

        # === Private mutations (nucleotide) ===
        private_muts = result.get("privateNucMutations", {})
        for mut_field, issue_type in {
            "privateSubstitutions": "private_substitution",
            "reversionSubstitutions": "reversion_substitution",
            "labeledSubstitutions": "labeled_substitution",
            "privateDeletions": "private_deletion",
        }.items():
            for mut in private_muts.get(mut_field, []):
                issues.append({
                    "sequence": seq_name,
                    "issue_type": issue_type,
                    "gene": "intergenic",  # mapping later
                    "position": mut.get("pos", 0),
                    "ref": mut.get("refNuc", "N"),
                    "alt": mut.get("qryNuc", "N"),
                    "details": json.dumps(mut)
                })

    df = pd.DataFrame(issues)
    logging.info(f"Extracted {len(df)} QC issues from Nextclade")
    return df


def _extract_pos(fs):
    """Extract nucleotide position from a frameshift object"""
    if "nucAbs" in fs and fs["nucAbs"]:
        return fs["nucAbs"][0]["begin"]
    elif "codon" in fs:
        return fs["codon"]["begin"] * 3
    return None
