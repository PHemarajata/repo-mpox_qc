# mpox_qc/fixes.py
import logging
from pathlib import Path
from Bio import SeqIO

def apply_edits_from_tsv(consensus_fa: str, edits_tsv: str, out_fa: str, header_prefix: str = "FIXED_"):
    rec = SeqIO.read(consensus_fa, "fasta")
    seq = list(str(rec.seq))
    applied, skipped = 0, 0

    lines = Path(edits_tsv).read_text().splitlines()
    for line in lines[1:]:
        contig, pos, ref, alt, vartype, decision, reason = line.split("\t")
        if decision != "apply":
            skipped += 1
            continue
        if vartype != "snv":
            skipped += 1
            continue
        p0 = int(pos) - 1
        if not (0 <= p0 < len(seq)):
            skipped += 1
            continue
        # Optional sanity: if ref provided and differs from current, warn but still set ALT
        cur = seq[p0].upper()
        if ref and ref.upper() in "ACGT" and cur != ref.upper():
            logging.warning(f"Ref mismatch at {pos}: consensus={cur}, expected={ref}")
        if alt.upper() not in "ACGT":
            skipped += 1
            continue
        seq[p0] = alt.upper()
        applied += 1

    rec.seq = rec.seq.__class__("".join(seq))
    rec.id = f"{header_prefix}{rec.id}"
    rec.description = f"{header_prefix}{rec.description}" if rec.description else rec.id
    SeqIO.write(rec, out_fa, "fasta")
    logging.info("Applied %d SNVs, skipped %d edits → %s", applied, skipped, out_fa)
    return applied, skipped
