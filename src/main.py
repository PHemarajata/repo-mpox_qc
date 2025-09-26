#!/usr/bin/env python3
"""
Mpox Assembly QC Pipeline (Modular)
===================================
Main CLI entrypoint
"""

import argparse
import logging
import sys
from pathlib import Path

from mpox_qc.config import load_config
from mpox_qc import parser, pileup, qc, fixes, report, utils

# NEW: import VCF-first helpers (make sure these files exist in mpox_qc/)
from mpox_qc import callers, adjudicate


def main():
    parser_cli = argparse.ArgumentParser(
        description="Mpox hybrid assembly QC pipeline"
    )
    parser_cli.add_argument(
        "--config", type=str, help="Path to YAML config file"
    )
    parser_cli.add_argument(
        "--base-dir", type=str, help="Base directory for input files"
    )
    parser_cli.add_argument(
        "--debug", action="store_true", help="Enable debug logging"
    )
    parser_cli.add_argument(
        "--force", action="store_true", help="Re-run all steps even if outputs exist"
    )
    parser_cli.add_argument(
        "--fix-mode",
        choices=["vcf", "pileup"],
        default="vcf",
        help="How to produce fixed consensus: 'vcf' (LoFreq+PMDV adjudication) or 'pileup' (original).",
    )

    args = parser_cli.parse_args()

    # Setup logging
    utils.setup_logging(debug=args.debug)

    logging.info("=== Mpox Assembly QC Pipeline ===")

    # Load config and validate files
    config = load_config(args.config, args.base_dir)
    base = Path(config["base_dir"])

    # ---------------------------------------------------------------------
    # STEP 1: Parse Nextclade → issues table
    # ---------------------------------------------------------------------
    nextclade_out = base / "nextclade.parsed.tsv"
    if nextclade_out.exists() and not args.force:
        logging.info(f"Skipping Nextclade parse (found {nextclade_out})")
        issues_df = utils.load_table(nextclade_out)
    else:
        issues_df = parser.parse_nextclade(config)
        issues_df.to_csv(nextclade_out, sep="\t", index=False)
        logging.info(f"Saved parsed Nextclade issues → {nextclade_out}")

    # ---------------------------------------------------------------------
    # STEP 2: Read support (ONT + Illumina)  → optional (still useful for reports)
    # ---------------------------------------------------------------------
    qc_out = base / "qc_with_reads.tsv"
    if qc_out.exists() and not args.force:
        logging.info(f"Skipping read support (found {qc_out})")
        qc_df = utils.load_table(qc_out)
    else:
        qc_df = pileup.add_read_support(issues_df, config)
        qc_df.to_csv(qc_out, sep="\t", index=False)
        logging.info(f"Saved QC with read support → {qc_out}")

    # ---------------------------------------------------------------------
    # STEP 3: Classify issues (for reporting; pileup mode still uses this)
    # ---------------------------------------------------------------------
    classified_out = base / "qc_classified.tsv"
    if classified_out.exists() and not args.force:
        logging.info(f"Skipping classification (found {classified_out})")
        classified_df = utils.load_table(classified_out)
    else:
        classified_df = qc.classify_issues(qc_df, config)
        classified_df.to_csv(classified_out, sep="\t", index=False)
        logging.info(f"Saved classified QC table → {classified_out}")

    # ---------------------------------------------------------------------
    # STEP 4: Produce fixed consensus (two possible paths)
    # ---------------------------------------------------------------------
    fixed_fasta = base / "consensus.fixed.fasta"
    fixes_log = base / "fixes.json"  # kept for legacy pileup path

    if args.fix_mode == "pileup":
        # ===== Legacy pileup-based fixing (your previous behavior) =====
        if fixed_fasta.exists() and not args.force:
            logging.info(f"Skipping consensus fixing (found {fixed_fasta})")
        else:
            fixes.apply_fixes(classified_df, config, fixed_fasta, fixes_log)
            logging.info(f"Saved fixed consensus → {fixed_fasta}")

    else:
        # ===== VCF-first adjudication (LoFreq + PMDV) =====
        lofreq_vcf = base / "ilm.lofreq.pass.vcf"
        pmdv_vcf   = base / "ont.pmdv.vcf"
        edits_tsv  = base / "adjudicated.edits.tsv"

        # 4.1 Call LoFreq (Illumina) → PASS VCF
        if lofreq_vcf.exists() and not args.force:
            logging.info(f"Skipping LoFreq (found {lofreq_vcf})")
        else:
            callers.run_lofreq(
            config["files"]["illumina_bam"],
            config["files"]["reference_fa"],
            str(lofreq_vcf),
            threads=config["resources"]["threads"],
            call_indels=config.get("calling", {}).get("lofreq_call_indels", True),
            use_indelqual=config.get("calling", {}).get("lofreq_use_indelqual", True),
            use_call_parallel=config.get("calling", {}).get("lofreq_use_call_parallel", True),
            snvqual_thresh=config.get("calling", {}).get("lofreq_filter_snvqual", 20),
            # NEW: pass FASTQs and auto-remap toggle
            illumina_r1=config["files"].get("illumina_r1"),
            illumina_r2=config["files"].get("illumina_r2"),
            auto_remap_illumina=config.get("calling", {}).get("auto_remap_illumina", True),
            remap_overwrite=config.get("calling", {}).get("auto_remap_overwrite", False),
        )


        # 4.2 Call PMDV (ONT) → VCF (best-effort; proceed w/ LoFreq-only if missing)
        if pmdv_vcf.exists() and not args.force:
            logging.info(f"Skipping PMDV (found {pmdv_vcf})")
        else:
            try:
                callers.run_pmdv(
                    config["files"]["ont_bam"],
                    config["files"]["reference_fa"],
                    str(pmdv_vcf),
                    threads=config["resources"]["threads_ont"] if "threads_ont" in config["resources"] else config["resources"]["threads"],
                    workdir=str(Path(config["base_dir"]) / "pmdv_work"),
                    # NEW:
                    ont_fastqs=config["files"].get("ont_fastq") or config["files"].get("ont_fastqs"),
                    auto_remap_ont=config.get("calling", {}).get("auto_remap_ont", True),
                    remap_overwrite=config.get("calling", {}).get("auto_remap_overwrite", False),
                    minimap2_preset=config.get("calling", {}).get("minimap2_preset", "map-ont"),
                )
            except Exception as e:
                logging.warning("PMDV failed or unavailable; continuing with LoFreq only: %s", e)
                # Create an empty file so downstream adjudication can proceed
                pmdv_vcf.touch()

        # 4.3 Adjudicate → edits.tsv
        if edits_tsv.exists() and not args.force:
            logging.info(f"Skipping adjudication (found {edits_tsv})")
        else:
            adjudicate.decide_edits(
                str(lofreq_vcf),
                str(pmdv_vcf),
                config["files"]["nextclade_json"],
                config.get("reference", "REF"),
                str(edits_tsv),
            )

        # 4.4 Apply adjudicated SNVs only → consensus.fixed.fasta (with header prefix)
        if fixed_fasta.exists() and not args.force:
            logging.info(f"Skipping apply (found {fixed_fasta})")
        else:
            header_prefix = config.get("output", {}).get("fasta_header_prefix", "FIXED_")
            fixes.apply_edits_from_tsv(
                config["files"]["hybrid_consensus"],
                str(edits_tsv),
                str(fixed_fasta),
                header_prefix=header_prefix,
            )
            logging.info(f"Saved fixed consensus → {fixed_fasta}")

    # ---------------------------------------------------------------------
    # STEP 5: Reporting (includes decisions breakdown if fixes.json exists)
    # ---------------------------------------------------------------------
    # In VCF mode, we still pass the classified_df; report.py will also read fixes.json if present.
    report.generate_summary(classified_df, config)

    logging.info("Pipeline complete!")


if __name__ == "__main__":
    sys.exit(main())
