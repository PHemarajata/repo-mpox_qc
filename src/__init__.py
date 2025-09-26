"""
utils.py
--------
Logging, resumable checkpoint helpers
"""

import logging
import pandas as pd


def setup_logging(debug=False):
    log_level = logging.DEBUG if debug else logging.INFO
    logging.basicConfig(
        level=log_level,
        format="%(asctime)s - %(levelname)s - %(message)s",
    )


def load_table(path):
    return pd.read_csv(path, sep="\t")
