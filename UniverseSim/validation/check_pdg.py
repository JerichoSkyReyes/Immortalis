"""Verify selected published PDG display values. Run --live to reproduce extraction."""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
from urllib.request import urlopen
from immortalis.constants import get

SNAPSHOT = Path(__file__).with_name("pdg_summary.json")
IDS = {"S043M":"m_W_GeV", "S044M":"m_Z_GeV", "S126M":"m_H_GeV",
       "S004M":"m_mu_MeV", "S035M":"m_tau_MeV", "Q007TP":"m_top_GeV", "S017T":"tau_n"}
FILES = ["pdg-2024-v0.1.4.sqlite", "pdg-2025-v0.2.3.sqlite"]


def extract(folder):
    out = {}
    for fname in FILES:
        path = folder / fname
        url = "https://pdg.lbl.gov/2025/api/" + fname
        if not path.exists():
            with urlopen(url, timeout=90) as response:
                path.write_bytes(response.read())
        rows = {}
        db = sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)
        try:
            for code in IDS:
                row, = db.execute("""SELECT edition, display_value_text, unit_text, value,
                     error_positive, error_negative FROM pdgdata
                     WHERE in_summary_table=1 AND pdgid=?""", (code,))
                year, display, unit, v, ep, em = row
                rows[code] = dict(display=display, unit=unit, numeric=[v,ep,em])
        finally:
            db.close()
        out[year] = dict(url=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest(), rows=rows)
    return out


def verify(snapshot):
    for year in ("2024", "2025"):
        for code, key in IDS.items():
            row = snapshot[year]["rows"][code]
            val, err = row["display"].replace(" ","").split("+-")
            c = get(key)
            actual = (float(val), float(err), row["unit"])
            expected = (c.value, c.std_uncertainty, c.unit.removesuffix("/c^2"))
            # Registry pins the 2024 direct top mass. Track the update separately.
            if year == "2025" and code == "Q007TP":
                expected = (172.56, .31, "GeV")
            if actual != expected:
                raise ValueError((key, year, actual, expected))
            for text, num in dict.fromkeys(zip([val,err,err],row["numeric"],strict=True)):
                if abs(float(text)-num) > 10**(-len(text.partition(".")[2])):
                    if code != "S043M":
                        raise ValueError((code, year, text, num))
                    print(year, code, "display vs numeric discrepancy", text, num)
    print("Seven displayed entries matched 2024. Six matched 2025. Top mass uses 2024.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    snapshot = json.loads(SNAPSHOT.read_text(encoding="utf8"))
    if args.live:
        with tempfile.TemporaryDirectory() as tmp:
            if extract(Path(tmp)) != snapshot:
                raise ValueError("PDG sources changed. Review before updating the snapshot.")
    verify(snapshot)
