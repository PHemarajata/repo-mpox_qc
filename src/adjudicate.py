# mpox_qc/adjudicate.py
import logging, json
from pathlib import Path
import pysam

def load_vcf_records(vcf_path):
    recs = {}
    if not Path(vcf_path).exists():
        return recs
    vcf = pysam.VariantFile(vcf_path)
    for rec in vcf:
        key = (rec.contig, rec.pos)  # 1-based
        # Basic genotype / type
        is_indel = any(len(a) != len(rec.ref) for a in rec.alts or [])
        recs[key] = {
            "ref": rec.ref,
            "alts": list(rec.alts or []),
            "is_indel": is_indel,
            "filters": list(rec.filter.keys()),
            "info": dict(rec.info),
        }
    return recs

def build_windows_from_nextclade(nc_json_path, window_len=100):
    """
    Return a set of 1-based positions that are inside Nextclade 'private mutation cluster' windows.
    (You can expand this to exact intervals; here we keep a set for easy lookup.)
    """
    flagged = set()
    if not Path(nc_json_path).exists():
        return flagged
    data = json.load(open(nc_json_path))
    for res in data.get("results", []):
        # Nextclade doc: cluster is counted over 100-nt windows; here we approximate by marking
        # positions from private mutations in sequences that exhibit cluster QC hits.
        qc = res.get("qc", {})
        qc_cluster = qc.get("snpClusters", {}) or qc.get("mutationClusters", {})
        if qc_cluster and qc_cluster.get("status", "") in ("mediocre", "bad"):
            for pm in res.get("privateNucMutations", {}).get("privateSubstitutions", []):
                pos = int(pm.get("pos", 0))
                for i in range(pos - window_len//2, pos + window_len//2 + 1):
                    if i > 0:
                        flagged.add(i)
    return flagged

def decide_edits(lofreq_vcf, pmdv_vcf, nextclade_json, ref_name, out_edits_tsv):
    """
    Emit edits.tsv with columns:
      contig, pos, ref, alt, type, decision, reason
    """
    lo = load_vcf_records(lofreq_vcf)
    on = load_vcf_records(pmdv_vcf)
    cluster_pos = build_windows_from_nextclade(nextclade_json)

    out_lines = ["contig\tpos\tref\talt\ttype\tdecision\treason"]
    for key, lrec in lo.items():
        contig, pos = key
        # Skip filtered records
        if lrec["filters"] and "PASS" not in lrec["filters"]:
            continue
        is_indel = lrec["is_indel"]
        for alt in lrec["alts"]:
            typ = "indel" if is_indel else "snv"

            # PMDV concordance?
            orec = on.get(key)
            pmdv_agree = False
            if orec:
                pmdv_agree = (alt in (orec["alts"] or [])) and (("PASS" in orec["filters"]) or (len(orec["filters"]) == 0))

            # In a Nextclade private cluster window?
            in_cluster = (pos in cluster_pos)

            if typ == "snv":
                # Accept LoFreq SNVs by default (Illumina-first).
                # If PMDV disagrees but site is homopolymer/LC (extend later), still accept (Illumina wins).
                decision, reason = "apply", "LoFreq_PASS"
                if in_cluster:
                    # Prefer to defer to polishing if part of a messy window.
                    decision, reason = "defer", "private_cluster_window"
            else:
                # Indels: defer until short-read polishing confirms.
                decision, reason = "defer", "indel_requires_polishing"

            out_lines.append(f"{contig}\t{pos}\t{lrec['ref']}\t{alt}\t{typ}\t{decision}\t{reason}")

    Path(out_edits_tsv).write_text("\n".join(out_lines))
    logging.info("Wrote adjudicated edits → %s", out_edits_tsv)
    return out_edits_tsv
