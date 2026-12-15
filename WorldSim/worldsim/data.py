"""CSV loading helpers. Every data file lives in ../data and is plain CSV."""

import csv
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def read_csv(relative_name):
    """Return a list of dicts with stripped string values."""
    path = DATA_DIR / relative_name
    with open(path, newline="", encoding="utf-8") as handle:
        return [
            {key: (value or "").strip() for key, value in row.items()}
            for row in csv.DictReader(handle)
        ]
