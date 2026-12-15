"""Check the Git index against the inventory, or rebuild it after staging edits."""
import argparse
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "SHA256SUMS"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def render():
    algorithm = git("rev-parse", "--show-object-format").decode("ascii").strip()
    rows = {}
    for entry in git("ls-files", "--stage", "-z").split(b"\0"):
        if not entry:
            continue
        header, rel = entry.decode("utf8").split("\t", 1)
        mode, blob, stage = header.split()
        path = ROOT / rel
        if (mode not in ("100644", "100755") or stage != "0" or path.is_symlink()
                or "\n" in rel or "\r" in rel or not path.resolve().is_relative_to(ROOT)):
            raise ValueError(f"Unexpected file or unresolved conflict in {rel}")
        if path == MANIFEST:
            continue
        data = path.read_bytes()
        obj = hashlib.new(algorithm, f"blob {len(data)}\0".encode("ascii"))
        obj.update(data)
        if obj.hexdigest() != blob:
            raise ValueError(f"Working bytes differ from staged bytes in {rel}")
        rows[rel] = hashlib.sha256(data).hexdigest()
    if not {"README.md", "tools/checksums.py", "tools/verify.py"} <= rows.keys():
        raise ValueError("Incomplete checkout or unstaged inventory tool")
    return "".join(f"{rows[name]}  {name}\n" for name in sorted(rows)).encode("utf8")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true", help="Replace SHA256SUMS with the staged file inventory")
    args = cli.parse_args()
    data = render()
    if args.write:
        MANIFEST.write_bytes(data)
        print("Rebuilt SHA256SUMS. Verify the result and stage the manifest.")
    elif (not MANIFEST.is_file() or MANIFEST.read_bytes() != data or
          git("show", ":SHA256SUMS") != data):
        raise SystemExit("Inventory differs from the staged snapshot")
    else:
        print("Checked", data.count(b"\n"), "staged files and the inventory")


if __name__ == "__main__":
    main()
