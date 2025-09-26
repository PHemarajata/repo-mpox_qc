# mpox-qc

Hybrid ONT/Illumina assembly QC and consensus fixing for mpox:
- Parses Nextclade issues
- Adds read support (pysam pileups)
- Classifies flags with configurable rules
- Adjudicates with LoFreq (and optional PMDV)
- Writes fixed consensus + reports (HTML/PDF/TXT)
