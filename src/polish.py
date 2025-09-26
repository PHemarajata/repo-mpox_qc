# mpox_qc/polish.py
import subprocess, logging
from pathlib import Path

def run_polypolish(ref_fa: str, illumina_bam: str, out_fa: str, threads: int = 8):
    """
    Run Polypolish (requires all-per-read alignments; see README).
    polypolish polish ref.fa aln.sam > out.fa  (example CLI may vary by version)
    """
    # Example invocation; adjust to your install:
    # 1) Create all-per-read SAM (bwa mem -a ...)
    # 2) polypolish polish ref.fa aln.sam > out.fa
    # Here we assume you already prepared the SAM/BAM accordingly.
    cmd = ["polypolish", "polish", ref_fa, illumina_bam]
    logging.info("Running: %s > %s", " ".join(cmd), out_fa)
    with open(out_fa, "w") as fout:
        subprocess.run(cmd, check=True, stdout=fout)
    return out_fa
