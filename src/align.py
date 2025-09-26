# mpox_qc/align.py
import logging
import subprocess
from pathlib import Path
import shutil

def _run(cmd, **kwargs):
    logging.info("Running: %s", " ".join(map(str, cmd)))
    return subprocess.run(cmd, check=True, **kwargs)

def _which(name): 
    return shutil.which(name) is not None

def _fai_len_dict(ref_fa: str):
    fai = ref_fa + ".fai"
    if not Path(fai).exists():
        raise RuntimeError(f"Missing FASTA index: {fai}")
    d = {}
    with open(fai) as fh:
        for line in fh:
            if not line.strip():
                continue
            toks = line.rstrip("\n\r").split("\t")
            d[toks[0]] = int(toks[1])
    return d

def _bam_len_dict(bam: str):
    p = subprocess.run(["samtools", "idxstats", bam],
                       check=True, capture_output=True, text=True)
    d = {}
    for line in p.stdout.splitlines():
        if not line or line.startswith("*\t"):
            continue
        name, length, *_ = line.split("\t")
        d[name] = int(length)
    return d

def contigs_compatible(bam: str, ref_fa: str):
    """Return (ok, msg). ok=True if contig names AND lengths match."""
    fa = _fai_len_dict(ref_fa)
    ba = _bam_len_dict(bam)
    missing_in_bam = [n for n in fa if n not in ba]
    missing_in_fa  = [n for n in ba if n not in fa]
    length_mismatch = [n for n in (fa.keys() & ba.keys()) if fa[n] != ba[n]]
    if missing_in_bam or missing_in_fa or length_mismatch:
        parts = []
        if missing_in_bam:
            parts.append(f"FASTA-only: {missing_in_bam[:3]}{'...' if len(missing_in_bam)>3 else ''}")
        if missing_in_fa:
            parts.append(f"BAM-only: {missing_in_fa[:3]}{'...' if len(missing_in_fa)>3 else ''}")
        if length_mismatch:
            n = length_mismatch[0]
            parts.append(f"Length mismatch for '{n}': FASTA={fa[n]} vs BAM={ba[n]}")
        return False, " ; ".join(parts)
    return True, "OK"

def ensure_bwa_index(ref_fa: str):
    """Create BWA index if missing."""
    if not _which("bwa"):
        raise RuntimeError("bwa not found in PATH.")
    # BWA index creates multiple files; check one of them
    if not Path(ref_fa + ".bwt").exists():
        _run(["bwa", "index", ref_fa])

def ensure_fasta_fai(ref_fa: str):
    """samtools faidx if missing."""
    if not Path(ref_fa + ".fai").exists():
        if not _which("samtools"):
            raise RuntimeError("samtools not found; required to index FASTA.")
        _run(["samtools", "faidx", ref_fa])

# mpox_qc/align.py  (drop-in replacements for the two functions)

def _next_free_name(base: Path, suffix: str = ".bam") -> Path:
    """
    Return a path in base.parent with filename:
      base.name + suffix      (if free), else
      base.name + '.2' + suffix, '.3' + suffix, ...
    base MUST be a stem-only path (no suffix). We don't call Path.with_suffix()
    to avoid edge cases with multiple dots; we build the name manually.
    """
    parent = base.parent
    stem = base.name  # already suffixless by construction
    cand = parent / f"{stem}{suffix}"
    if not cand.exists():
        return cand
    i = 2
    while True:
        cand = parent / f"{stem}.{i}{suffix}"
        if not cand.exists():
            return cand
        i += 1
def remap_illumina(
    ref_fa: str,
    r1: str,
    r2: str | None,
    out_bam: str,
    threads: int = 8,
    markdup: bool = True,
    overwrite: bool = False,
):
    """
    BWA-MEM align → sort → (optional) markdup → index.
    r2 can be None for single-end.

    Writes to out_bam (or a numbered variant if overwrite=False and out_bam exists).
    Returns the final BAM path (string).
    """
    ensure_fasta_fai(ref_fa)
    ensure_bwa_index(ref_fa)

    final_bam = Path(out_bam)
    if final_bam.exists() and not overwrite:
        stem = final_bam.with_suffix("")  # strip .bam
        final_bam = _next_free_name(stem, ".bam")
        logging.info("Output exists; writing remap to %s instead", final_bam)

    tmp_bam = final_bam.with_suffix(".tmp.bam")
    sorted_bam = final_bam.with_suffix(".sorted.bam")

    # Align
    if r2:
        aln_cmd = ["bwa", "mem", "-t", str(threads), ref_fa, r1, r2]
    else:
        aln_cmd = ["bwa", "mem", "-t", str(threads), ref_fa, r1]
    samtools_view = ["samtools", "view", "-bS", "-@", str(max(1, threads // 2 or 1)), "-o", str(tmp_bam)]
    logging.info("Running: %s | %s", " ".join(aln_cmd), " ".join(samtools_view))
    p1 = subprocess.Popen(aln_cmd, stdout=subprocess.PIPE)
    p2 = subprocess.Popen(samtools_view, stdin=p1.stdout)
    p1.stdout.close()
    rc2 = p2.wait(); rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError("bwa mem pipeline failed")

    # Sort
    _run(["samtools", "sort", "-@", str(threads), "-o", str(sorted_bam), str(tmp_bam)])
    tmp_bam.unlink(missing_ok=True)

    # Mark duplicates (name-sort → fixmate → sort → markdup)
    if markdup:
        name_sorted = final_bam.with_suffix(".namesort.bam")
        fixmated = final_bam.with_suffix(".fixmate.bam")
        _run(["samtools", "sort", "-n", "-@", str(threads), "-o", str(name_sorted), str(sorted_bam)])
        _run(["samtools", "fixmate", "-m", str(name_sorted), str(fixmated)])
        name_sorted.unlink(missing_ok=True)
        _run(["samtools", "sort", "-@", str(threads), "-o", str(sorted_bam), str(fixmated)])
        fixmated.unlink(missing_ok=True)
        _run(["samtools", "markdup", "-@", str(threads), str(sorted_bam), str(final_bam)])
        sorted_bam.unlink(missing_ok=True)
    else:
        sorted_bam.rename(final_bam)

    _run(["samtools", "index", str(final_bam)])
    logging.info("Remapped Illumina BAM → %s", final_bam)
    return str(final_bam)

def ensure_illumina_bam_matches_reference(
    illumina_bam: str,
    ref_fa: str,
    threads: int,
    r1_fastq: str | None,
    r2_fastq: str | None,
    out_bam: str | None = None,
    auto_remap: bool = True,
    overwrite: bool = False,
):
    """
    If BAM/FASTA contigs (names+lengths) mismatch and auto_remap=True:
      - remap R1/R2 to ref_fa
      - write to a NEW filename:
          <existing_bam_dir>/<base>.remap.bam  (or .remap.2.bam, .remap.3.bam, ...)
    Returns path to a BAM that is compatible with ref_fa.
    """
    ok, msg = contigs_compatible(illumina_bam, ref_fa)
    if ok:
        logging.info("Illumina BAM compatible with FASTA: %s", msg)
        return illumina_bam

    logging.warning("Illumina BAM vs FASTA mismatch: %s", msg)
    if not auto_remap:
        raise RuntimeError("Contig mismatch and auto_remap is False. Provide matching BAM or enable auto_remap.")

    if not r1_fastq:
        raise RuntimeError("auto_remap is True but illumina R1 FASTQ is not provided in config.")

    # Default output name next to the original BAM
    if out_bam is None:
        bam_path = Path(illumina_bam)
        # Strip a trailing '.bam' if present; otherwise use full name as stem
        base_name = bam_path.name[:-4] if bam_path.name.endswith(".bam") else bam_path.stem
        remap_stem = bam_path.parent / f"{base_name}.remap"
        out_bam_path = (remap_stem.with_suffix(".bam") if overwrite
                        else _next_free_name(remap_stem, ".bam"))
    else:
        out_bam_path = Path(out_bam)

    logging.info("Auto-remapping Illumina reads to %s -> %s", ref_fa, out_bam_path)
    new_bam = remap_illumina(
        ref_fa=ref_fa,
        r1=r1_fastq,
        r2=r2_fastq,
        out_bam=str(out_bam_path),
        threads=threads,
        markdup=True,
        overwrite=overwrite,
    )
    # Sanity: new BAM must now be compatible
    ok2, msg2 = contigs_compatible(new_bam, ref_fa)
    if not ok2:
        raise RuntimeError(f"Remapped BAM still incompatible with FASTA: {msg2}")
    return new_bam

def ensure_minimap2_index(ref_fa: str):
    """Create minimap2 .mmi index if missing."""
    if not _which("minimap2"):
        raise RuntimeError("minimap2 not found in PATH.")
    mmi = ref_fa + ".mmi"
    if not Path(mmi).exists():
        _run(["minimap2", "-d", mmi, ref_fa])

def _coerce_fastqs_list(ont_fastqs):
    """
    Accept a single string path or a list/tuple of paths.
    Return a flat list[str].
    """
    if ont_fastqs is None:
        return []
    if isinstance(ont_fastqs, (list, tuple)):
        return [str(p) for p in ont_fastqs]
    return [str(ont_fastqs)]

def remap_ont(
    ref_fa: str,
    ont_fastqs: str | list[str],
    out_bam: str,
    threads: int = 16,
    preset: str = "map-ont",
    overwrite: bool = False,
):
    """
    minimap2 align (ONT) → samtools sort → samtools index.
    ont_fastqs: path or list of paths to FASTQ(.gz). Files are streamed sequentially to minimap2.
    """
    ensure_fasta_fai(ref_fa)
    ensure_minimap2_index(ref_fa)

    final_bam = Path(out_bam)
    if final_bam.exists() and not overwrite:
        stem = final_bam.with_suffix("")
        final_bam = _next_free_name(stem, ".bam")
        logging.info("Output exists; writing ONT remap to %s instead", final_bam)

    # Build minimap2 command. Multiple FASTQs are fine as separate args.
    fastqs = _coerce_fastqs_list(ont_fastqs)
    if not fastqs:
        raise RuntimeError("No ONT FASTQ provided for ONT remap.")

    mm2_index = ref_fa + ".mmi"
    aln_cmd = ["minimap2", "-ax", preset, "-t", str(threads), mm2_index] + fastqs
    sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", str(final_bam)]

    logging.info("Running: %s | %s", " ".join(aln_cmd), " ".join(sort_cmd))
    p1 = subprocess.Popen(aln_cmd, stdout=subprocess.PIPE)
    p2 = subprocess.Popen(sort_cmd, stdin=p1.stdout)
    p1.stdout.close()
    rc2 = p2.wait(); rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError("minimap2 → sort pipeline failed")

    _run(["samtools", "index", str(final_bam)])
    logging.info("Remapped ONT BAM → %s", final_bam)
    return str(final_bam)

def ensure_ont_bam_matches_reference(
    ont_bam: str,
    ref_fa: str,
    threads: int,
    ont_fastqs: str | list[str] | None,
    out_bam: str | None = None,
    auto_remap: bool = True,
    overwrite: bool = False,
    preset: str = "map-ont",
):
    """
    If ONT BAM/FASTA contigs (names+lengths) mismatch and auto_remap=True:
      - remap ONT FASTQs to ref_fa via minimap2
      - write to <bam>.remap.bam (or numbered variant)
    Returns a BAM path compatible with ref_fa.
    """
    ok, msg = contigs_compatible(ont_bam, ref_fa)
    if ok:
        logging.info("ONT BAM compatible with FASTA: %s", msg)
        return ont_bam

    logging.warning("ONT BAM vs FASTA mismatch: %s", msg)
    if not auto_remap:
        raise RuntimeError("ONT contig mismatch and auto_remap is False. Provide matching BAM or enable auto_remap.")

    if not ont_fastqs:
        raise RuntimeError("auto_remap (ONT) is True but ONT FASTQ(s) not provided in config.")

    # Default output next to the original BAM
    if out_bam is None:
        bam_path = Path(ont_bam)
        base = bam_path.with_suffix("")
        remap_base = bam_path.with_name(f"{base.name}.remap")
        out_bam_path = _next_free_name(remap_base, ".bam") if not overwrite else remap_base.with_suffix(".bam")
    else:
        out_bam_path = Path(out_bam)

    logging.info("Auto-remapping ONT reads to %s -> %s", ref_fa, out_bam_path)
    new_bam = remap_ont(
        ref_fa=ref_fa,
        ont_fastqs=ont_fastqs,
        out_bam=str(out_bam_path),
        threads=threads,
        preset=preset,
        overwrite=overwrite,
    )
    ok2, msg2 = contigs_compatible(new_bam, ref_fa)
    if not ok2:
        raise RuntimeError(f"Remapped ONT BAM still incompatible with FASTA: {msg2}")
    return new_bam