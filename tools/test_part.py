"""Run one part of the UniverseSim tests, so that several computers can work side by side.

    python tools/test_part.py 2/4           the second of four parts
    python tools/test_part.py 2/4 --list    only name its files

Every test file belongs to exactly one part, and a new file finds its place by itself. Each
file runs in a process of its own, so a crash in one does not hide the results of the others.
GitHub uses this (.github/workflows/checks.yml). `python tools/test_part.py 1/1` runs them all.
"""
import argparse
from pathlib import Path
import subprocess
import sys
import time

UNIVERSE = Path(__file__).resolve().parents[1] / "UniverseSim"
# Seconds on Linux on 2 January 2027, for the files that take the longest. They only balance the parts.
SLOW = dict(test_clock=215, test_background=31, test_igm=25, test_milky_way=22, test_helium_end=19, test_recombination=18,
            test_uv_background=14, test_helium_spectra=14, test_satellites=14, test_bbn=9, test_photon_count=8)
OTHER = 2


def parts(count):
    """The test files in so many parts that take about equally long."""
    files = sorted(path.stem for path in (UNIVERSE / "tests").glob("test*.py"))
    out = [[] for _ in range(count)]
    load = [0] * count
    for name in sorted(files, key=lambda name: (-SLOW.get(name, OTHER), name)):
        least = load.index(min(load))
        out[least].append(name)
        load[least] += SLOW.get(name, OTHER)
    return [sorted(part) for part in out]


def part(text):
    number, count = (int(v) for v in text.split("/"))
    if not 1 <= number <= count:
        raise ValueError(text)
    return number, count


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("part", type=part, help="number of the part and how many there are, such as 2/4")
    cli.add_argument("--list", action="store_true", help="name the files and stop")
    args = cli.parse_args()
    number, count = args.part
    names = parts(count)[number - 1]
    if args.list:
        print("\n".join(names))
        return
    failed = []
    for name in names:
        start = time.monotonic()
        print("=====", name, flush=True)
        code = subprocess.run([sys.executable, "-m", "unittest", "-v", "tests." + name], cwd=UNIVERSE).returncode
        print(f"===== {name}: {'passed' if code == 0 else f'FAILED with code {code}'} after {time.monotonic() - start:.0f} s", flush=True)
        if code:
            failed.append(name)
    print(f"Part {number} of {count}: {len(names) - len(failed)} of {len(names)} test files passed")
    if failed:
        raise SystemExit("Failed: " + ", ".join(failed))


if __name__ == "__main__":
    main()
