# mpox_qc/callers.py
import subprocess
import logging
import shutil
import os
from pathlib import Path
from mpox_qc.align import ensure_illumina_bam_matches_reference
from mpox_qc.align import ensure_ont_bam_matches_reference

# ---------------------------- helpers ----------------------------

def _run(cmd, **kwargs):
    logging.info("Running: %s", " ".join(map(str, cmd)))
    try:
        return subprocess.run(cmd, check=True, **kwargs)
    except subprocess.CalledProcessError as e:
        # Try to capture and show stderr if not already shown
        stderr = ""
        if e.stderr:
            try:
                stderr = e.stderr.decode() if isinstance(e.stderr, (bytes, bytearray)) else str(e.stderr)
            except Exception:
                stderr = str(e.stderr)
        if stderr:
            logging.error("Command failed: %s\nSTDERR:\n%s", " ".join(map(str, cmd)), stderr.strip())
        else:
            logging.error("Command failed: %s (no stderr captured)", " ".join(map(str, cmd)))
        raise

def _which(name): 
    return shutil.which(name) is not None

def _ensure_fasta_index(ref_fa: str):
    """Ensure <ref.fa>.fai exists."""
    fai = ref_fa + ".fai"
    if Path(fai).exists():
        return
    if _which("samtools"):
        _run(["samtools", "faidx", ref_fa])
    elif _which("lofreq"):
        _run(["lofreq", "faidx", ref_fa])
    else:
        raise RuntimeError("Need samtools or lofreq to index reference FASTA.")

def _bam_has_index(bam: str) -> bool:
    return Path(bam + ".bai").exists() or Path(bam + ".csi").exists()

def _bam_is_coordinate_sorted(bam: str) -> bool:
    """Detect SO:coordinate in BAM header. If detection fails, return True (best-effort)."""
    if not _which("samtools"):
        return True
    try:
        p = subprocess.run(["samtools", "view", "-H", bam],
                           check=True, capture_output=True, text=True)
        return any(line.startswith("@HD") and "SO:coordinate" in line
                   for line in p.stdout.splitlines())
    except Exception:
        return True

def _ensure_bam_sorted_and_indexed(bam: str, threads: int) -> str:
    """Make sure BAM is coordinate-sorted and indexed; return path to usable BAM."""
    use_bam = Path(bam)

    # quick integrity check (non-fatal)
    if _which("samtools"):
        subprocess.run(["samtools", "quickcheck", "-v", bam], check=False)

    # sort if needed
    if not _bam_is_coordinate_sorted(bam):
        sorted_bam = use_bam.with_suffix(".sorted.bam")
        _run(["samtools", "sort", "-@", str(max(1, int(threads))),
              "-o", str(sorted_bam), bam])
        use_bam = sorted_bam

    # index if missing
    if not _bam_has_index(str(use_bam)):
        if not _which("samtools"):
            raise RuntimeError("samtools not found; required to index BAM.")
        _run(["samtools", "index", str(use_bam)])

    return str(use_bam)

def _fai_len_dict(ref_fa: str):
    """Return {contig: length} from <ref.fa>.fai."""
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
    """Return {contig: length} from BAM via samtools idxstats."""
    if not _which("samtools"):
        return {}
    p = subprocess.run(["samtools", "idxstats", bam],
                       check=True, capture_output=True, text=True)
    d = {}
    for line in p.stdout.splitlines():
        if not line:
            continue
        name, length, *_ = line.split("\t")
        if name == "*":
            continue
        try:
            d[name] = int(length)
        except ValueError:
            # Some idxstats builds may report '*' or non-integer; skip
            pass
    return d

def _assert_contigs_match(bam: str, ref_fa: str):
    """
    Ensure contig names AND lengths match between BAM and FASTA.
    Raise a precise, actionable error if not.
    """
    fa = _fai_len_dict(ref_fa)
    ba = _bam_len_dict(bam)

    missing_in_bam = [n for n in fa if n not in ba]
    missing_in_fa  = [n for n in ba if n not in fa]
    length_mismatch = [n for n in (fa.keys() & ba.keys()) if fa[n] != ba[n]]

    if missing_in_bam or missing_in_fa or length_mismatch:
        msgs = []
        if missing_in_bam:
            msgs.append(f"FASTA contigs not in BAM: {missing_in_bam[:5]}{'...' if len(missing_in_bam)>5 else ''}")
        if missing_in_fa:
            msgs.append(f"BAM contigs not in FASTA: {missing_in_fa[:5]}{'...' if len(missing_in_fa)>5 else ''}")
        if length_mismatch:
            ex = length_mismatch[0]
            msgs.append(f"Length mismatch for '{ex}': FASTA={fa[ex]} vs BAM={ba[ex]}")
        msgs.append("Fix by using the EXACT alignment FASTA for LoFreq OR remapping reads to the chosen FASTA. "
                    "Reheadering only helps if the sequences are identical.")
        raise RuntimeError(" / ".join(msgs))


# ---------------------------- indelqual wrapper ----------------------------

def _maybe_indelqual(bam_in: str, ref_fa: str, threads: int, enable: bool) -> str:
    """
    Add indel qualities (lofreq indelqual --dindel). If it fails for any reason,
    fall back to the input BAM (sorted+indexed) so the pipeline can proceed (SNVs only).
    Always return a sorted+indexed BAM.
    """
    # Start from a clean, sorted+indexed BAM
    bam_ready = _ensure_bam_sorted_and_indexed(bam_in, threads)
    if not enable:
        return bam_ready
    if not _which("lofreq"):
        logging.warning("lofreq not found; skipping indelqual")
        return bam_ready

    bam_out = Path(bam_ready).with_suffix(".indelqual.bam")
    try:
        _run(["lofreq", "indelqual", "--dindel", "-f", ref_fa, "-o", str(bam_out), bam_ready])
    except Exception as e:
        logging.error("lofreq indelqual failed (%s). Falling back to BAM without indel quals.", e)
        return bam_ready

    # Ensure the new BAM is sorted+indexed
    bam_out_sorted = Path(str(bam_out).replace(".bam", ".sorted.bam"))
    try:
        if not bam_out_sorted.exists():
            _run(["samtools", "sort", "-@", str(max(1, int(threads))),
                  "-o", str(bam_out_sorted), str(bam_out)])
        if not _bam_has_index(str(bam_out_sorted)):
            _run(["samtools", "index", str(bam_out_sorted)])
        return str(bam_out_sorted)
    except Exception as e:
        logging.error("Sorting/indexing indelqual BAM failed (%s). Falling back to input BAM.", e)
        return bam_ready


# ---------------------------- public API ----------------------------

def run_lofreq(illumina_bam: str,
               ref_fa: str,
               out_vcf: str,
               threads: int = 8,
               call_indels: bool = True,
               use_indelqual: bool = True,
               use_call_parallel: bool = True,
               snvqual_thresh: int = 20,
               illumina_r1: str | None = None,
               illumina_r2: str | None = None,
               auto_remap_illumina: bool = True,
               remap_overwrite: bool = False
               ):
    """
    Run LoFreq on an Illumina BAM → filtered PASS VCF.

    Safety features:
      * auto-index FASTA and BAM; enforce coordinate sort
      * optional indelqual with safe fallback
      * explicit contig name & length agreement check (clear error)
      * optional fallback to single-process 'lofreq call'
      * portable filter flag: --snvqual-thresh
      * optional remapping of Illumina reads if BAM/FASTA contigs disagree
    """
    # Ensure reference FASTA is indexed
    _ensure_fasta_index(ref_fa)

    threads = int(threads)

    # Ensure BAM matches reference; remap if needed
    compatible_bam = ensure_illumina_bam_matches_reference(
        illumina_bam=illumina_bam,
        ref_fa=ref_fa,
        threads=threads,
        r1_fastq=illumina_r1,
        r2_fastq=illumina_r2,
        out_bam=None,
        auto_remap=auto_remap_illumina,
        overwrite=remap_overwrite,
    )

    # Add indel qualities if requested
    bam_for_calling = _maybe_indelqual(compatible_bam, ref_fa, threads, enable=use_indelqual)
    _assert_contigs_match(bam_for_calling, ref_fa)

    # Safety: disable indel calls if indelqual failed
    if (bam_for_calling.endswith(".bam") and "indelqual" not in bam_for_calling) and call_indels and use_indelqual:
        logging.warning("Proceeding WITHOUT indel qualities; disabling LoFreq indel calls for safety.")
        call_indels = False

    out_vcf = str(out_vcf)
    tmp_vcf = out_vcf + ".raw.vcf"

    # Call
    call_cmd_parallel = (["lofreq", "call-parallel", "--pp-threads", str(threads)]
                        if use_call_parallel else None)
    call_cmd_base = ["-f", ref_fa, "-o", tmp_vcf]
    if call_indels:
        call_cmd_base.append("--call-indels")
    call_cmd_base.append(bam_for_calling)

    def _call_with(cmd):
        _run(cmd + call_cmd_base)

    if call_cmd_parallel:
        try:
            _call_with(call_cmd_parallel)
        except subprocess.CalledProcessError:
            logging.warning("lofreq call-parallel failed; retrying with single-process 'lofreq call' for clearer error.")
            _call_with(["lofreq", "call"])
    else:
        _call_with(["lofreq", "call"])

    # Filter with portable flag
    filter_cmd = ["lofreq", "filter",
                  "-i", tmp_vcf,
                  "-o", out_vcf,
                  "--snvqual-thresh", str(int(snvqual_thresh))]
    logging.info(f"Running: {' '.join(filter_cmd)}")
    _run(filter_cmd)

    Path(tmp_vcf).unlink(missing_ok=True)
    return out_vcf

def _pepper_cmd_or_docker():
    """Return a list for invoking PEPPER-Margin-DeepVariant either natively or via docker."""
    if shutil.which("pepper_deepvariant"):
        return ["pepper_deepvariant"]
    if shutil.which("docker"):
        # prefer GPU-tag; fall back to CPU if GPU not available
        image = os.environ.get("PMDV_IMAGE", "kishwars/pepper_deepvariant:r0.8")
        gpu_ok = shutil.which("nvidia-smi") is not None
        base = ["docker", "run", "--rm", "-v", f"{os.getcwd()}:{os.getcwd()}", "-w", os.getcwd()]
        if gpu_ok:
            base += ["--gpus", "all"]
        return base + [image, "pepper_deepvariant"]
    raise FileNotFoundError("pepper_deepvariant not found and docker not available")

def run_pmdv(ont_bam: str,
             ref_fa: str,
             out_vcf: str,
             threads: int = 16,
             workdir: str = ".",
             # NEW:
             ont_fastqs: str | list[str] | None = None,
             auto_remap_ont: bool = True,
             remap_overwrite: bool = False,
             minimap2_preset: str = "map-ont"):
    """
    Run PEPPER-Margin-DeepVariant (ONT) → VCF.
    Now auto-remaps ONT reads to reference if BAM/FASTA differ.
    """
    _ensure_fasta_index(ref_fa)

    # Ensure ONT BAM matches reference; remap if needed
    compatible_bam = ensure_ont_bam_matches_reference(
        ont_bam=ont_bam,
        ref_fa=ref_fa,
        threads=int(threads),
        ont_fastqs=ont_fastqs,
        out_bam=None,
        auto_remap=auto_remap_ont,
        overwrite=remap_overwrite,
        preset=minimap2_preset,
    )

    # Sanity check once more (names + lengths)
    _assert_contigs_match(compatible_bam, ref_fa)

    out_vcf = str(out_vcf)
    try:
        cmd = _pepper_cmd_or_docker() + [
            "--ont", "--bam", compatible_bam, "--ref", ref_fa,
            "--threads", str(int(threads)), "--output_vcf", out_vcf, "--workdir", workdir
        ]
        logging.info("Running: %s", " ".join(cmd))
        _run(cmd)
    except FileNotFoundError as e:
        logging.warning("PMDV failed or unavailable; continuing with LoFreq only: %s", e)
        return None
    return out_vcf