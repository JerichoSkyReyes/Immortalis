"""Check the registry against CODATA 2022, offline by default."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
from urllib.request import Request, urlopen
from immortalis.constants import REGISTRY

URL = "https://physics.nist.gov/cuu/Constants/Table/allascii.txt"
TABLE = Path(__file__).with_name("codata2022.txt")
ROWS = {
    "c": "speed of light in vacuum", "e": "elementary charge",
    "h": "Planck constant", "k_B": "Boltzmann constant", "N_A": "Avogadro constant",
    "G": "Newtonian constant of gravitation", "alpha": "fine-structure constant",
    "alpha_inverse": "inverse fine-structure constant", "m_e": "electron mass",
    "m_p": "proton mass", "m_n": "neutron mass", "u": "atomic mass constant",
    "m_p_over_m_e": "proton-electron mass ratio", "R_inf": "Rydberg constant",
    "Ry_eV": "Rydberg constant times hc in eV", "a_0": "Bohr radius",
    "G_F_over_hbarc3": "Fermi coupling constant",
}
for key in ("m_e", "m_p", "m_n"):
    ROWS[key + "_MeV"] = ROWS[key] + " energy equivalent in MeV"


def verify(data, registry=REGISTRY):
    lines = data.decode("ascii").splitlines()
    if not any(s.strip() == "2022 CODATA adjustment" for s in lines):
        raise ValueError("Expected the 2022 CODATA adjustment")
    seen = set()
    for line in lines:
        name, *fields = re.split(r"\s{2,}", line.strip())
        if name not in ROWS.values():
            continue
        if name in seen or len(fields) not in (2, 3):
            raise ValueError(f"Invalid or duplicate row: {name}")
        seen.add(name)
        key = next(k for k, v in ROWS.items() if v == name)
        value, unc = (s.replace(" ", "") for s in fields[:2])
        unit = fields[2] if len(fields) == 3 else "dimensionless"
        # E=mc^2: identical numbers for rest energy in MeV and mass in MeV/c^2.
        if key.endswith("_MeV") and unit == "MeV":
            unit = "MeV/c^2"
        exact = unc == "(exact)"
        expected = float(value), 0.0 if exact else float(unc), unit, exact
        c = registry[key]
        actual = c.value, c.std_uncertainty, c.unit, c.is_exact
        if expected != actual:
            raise ValueError(f"{key}: NIST {expected}, registry {actual}")
    missing = set(ROWS.values()) - seen
    if missing:
        raise ValueError(f"Missing NIST rows: {sorted(missing)}")
    return len(seen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    if args.live:
        with urlopen(Request(URL, headers={"User-Agent": "Immortalis/8.2 CODATA-check"}), timeout=30) as response:
            data = response.read()
    else:
        data = TABLE.read_bytes()
    print(URL)
    print("live" if args.live else "snapshot", "sha256", sha256(data).hexdigest())
    print(f"{verify(data)} of {len(REGISTRY)} registry entries checked and matched")
    print(", ".join(ROWS))
