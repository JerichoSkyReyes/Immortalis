"""Rebuild the website files in a gh-pages worktree from this checkout."""
import argparse
from pathlib import Path
import shutil
import subprocess

from check_start import check
from package_viewers import ROOT, files


def git(site, *args):
    try:
        return subprocess.check_output(["git", "-C", str(site), *args], text=True,
                                       stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def build(site):
    site = site.resolve()
    if (not site.is_dir() or site == ROOT or git(site, "rev-parse", "--abbrev-ref", "HEAD") != "gh-pages"
            or Path(git(site, "rev-parse", "--show-toplevel")).resolve() != site):
        raise SystemExit(f"{site} is not the top folder of a gh-pages worktree")
    check(ROOT)
    selected = files()
    for entry in site.iterdir():
        if entry.name == ".git":
            continue
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry)
        else:
            entry.unlink()
    for rel in selected:
        (site / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / rel, site / rel)
    shutil.copyfile(ROOT / "START_HERE.html", site / "index.html")
    (site / ".nojekyll").write_bytes(b"")
    check(site)
    print(f"Wrote {len(selected)} viewer files, index.html and .nojekyll to {site}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("site", type=Path, help="Top folder of a worktree checked out on gh-pages")
    build(cli.parse_args().site)
