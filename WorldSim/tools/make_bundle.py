"""Pack the whole project into ONE text file that can be pasted into any AI chat.

    python3 tools/make_bundle.py                 -> PROJECT_BUNDLE.txt
    python3 tools/make_bundle.py --out my.txt

Format (repeated per file):
    === BEGIN FILE: relative/path ===
    ...exact file text...
    === END FILE: relative/path ===

The other direction is tools/unbundle.py. Generated CSV outputs are left out; run
`python3 -m worldsim` to recreate them.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Only a marker at the very start of a line can confuse unbundle.py; indented examples are safe.
MARKER_LINE = re.compile(r"^=== (BEGIN|END) FILE:", re.M)
TOP_FILES = [
    "HANDOFF.md", "README.md", "TASKS.md", "DATA_SOURCES.md", "CHANGELOG.md",
    "MOON_REPORT.md", "GRAIL_NOTICE.md", "sim_context.py", "PROMPT_FOR_NEXT_AI.md", "project_state.json", "start.py", "START_HERE.bat", "START_HERE.sh",
]
FOLDERS = [("history", "*.md"), ("worldsim", "*.py"), ("worldsim", "*.html.in"), ("evidence", "*.csv"), ("evidence", "*.json"), ("tests", "*.py"), ("tools", "*.py"), ("data", "*.csv"), ("data", "*.json"),
           ("data/moon_base", "*.csv"), ("data/moon_base", "*.py")]
EXTRA = ["outputs/grail.json", "outputs/lola_global.json", "outputs/summary.json", "outputs/site_cr1.json", "outputs/site_cr1_clones.json", "outputs/regolith.json",
         "outputs/lunar_audit.json", "outputs/world.json", "outputs/thermal.json", "outputs/radiation.json", "outputs/seismic.json",
         "outputs/gravity.json", "evidence/gravity_cr1.json", "outputs/moon_love.json", "evidence/moon_love.json",
         "outputs/moon_creep.json", "evidence/moon_creep.json", "outputs/moon_soft_layer.json",
         "evidence/moon_soft_layer.json", "outputs/moon_lateral.json", "evidence/moon_lateral.json"]
# The Moon map's two evidence files are 12 MB of packed rasters and names, more than a chat can
# take. `python -m worldsim.moonmap --prepare data/nasa --fetch` rebuilds them from pinned inputs.
LEFT_OUT = {"evidence/moonmap_rasters.json", "evidence/moonmap_places.json"}
# outputs/thermal_diviner_cr1.json holds per-patch detail. thermal.json keeps its summary, and
# tools/thermal_validation.py retains that summary when the detail file is absent.

HEADER = """Jericho WorldSim source bundle
The files below contain the project and historical notes. Large terrain and ephemeris
caches are separate. See README.md and MOON_REPORT.md for verification and limits.
"""


def collect():
    paths = [ROOT / name for name in TOP_FILES if (ROOT / name).exists()]
    for folder, pattern in FOLDERS:
        paths += sorted((ROOT / folder).glob(pattern))
    paths += [ROOT / name for name in EXTRA if (ROOT / name).exists()]
    seen, ordered = set(), []
    for path in paths:
        if path not in seen and "__pycache__" not in path.parts and path.relative_to(ROOT).as_posix() not in LEFT_OUT:
            seen.add(path)
            ordered.append(path)
    return ordered


def build():
    contents = {p.relative_to(ROOT).as_posix():p.read_bytes() for p in collect()}
    digests = {k:hashlib.sha256(raw).hexdigest() for k,raw in contents.items()}
    chunks = [HEADER, "WORLDSIM-SHA256 "+json.dumps(digests,sort_keys=True)+"\n"]
    for rel, raw in contents.items():
        value = raw.decode("utf8")
        text = value.replace("\r\n","\n")
        if "\r" in text or value not in (text,text.replace("\n","\r\n")):
            raise ValueError(f"{rel} uses mixed newlines")
        if MARKER_LINE.search(text):
            raise SystemExit(f"{rel} has a line that starts like a bundle marker; indent or reword it")
        if not text.endswith("\n"):
            text += "\n"
        chunks.append(f"=== BEGIN FILE: {rel} ===\n{text}=== END FILE: {rel} ===\n")
    return "\n".join(chunks)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default=str(ROOT / "PROJECT_BUNDLE.txt"))
    args = parser.parse_args()
    Path(args.out).write_bytes(build().encode("utf8"))
    size_kb = Path(args.out).stat().st_size / 1024
    print(f"wrote {args.out} ({size_kb:.0f} KB, {len(collect())} files)")


if __name__ == "__main__":
    main()
