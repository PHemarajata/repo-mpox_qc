import yaml
import logging
from pathlib import Path


DEFAULTS = {
    "reference": "DQ011155.1",
    "thresholds": {
        "min_ont_depth": 10,
        "min_illumina_depth": 30,
        "min_allele_freq": 0.8,
        "homopolymer_length": 4,
    },
    "files": {
        "ont_bam": "ont.ref.sorted.bam",
        "illumina_bam": "illumina.on_ont.mkdup.bam",
        "hybrid_consensus": "mpox_case2_hybrid_final.fa",
        "nextclade_json": "nextclade.json",
        "reference_fa": "reference.fasta",
        "reference_gff": "genome_annotation.gff3",
    },
}


def load_config(config_file=None, base_dir=None):
    """Load YAML config or fall back to defaults"""
    if config_file:
        with open(config_file, "r") as f:
            config = yaml.safe_load(f)
    else:
        config = DEFAULTS.copy()

    # Handle base dir
    base = Path(config.get("base_dir", base_dir or Path.cwd()))
    config["base_dir"] = str(base)

    # Expand file paths
    files = {}
    for key, filename in config.get("files", {}).items():
        path = base / filename
        if not path.exists():
            logging.warning(f"Missing file: {path}")
        files[key] = str(path)
    config["files"] = files

    # Resources (threads/memory)
    resources = config.get("resources", {})
    config["resources"] = {
        "threads": resources.get("threads", 4),
        "memory_gb": resources.get("memory_gb", 16),
        "backend": resources.get("backend", "cpu"),
    }

    return config
