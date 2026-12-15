"""Build a portable offline copy containing just the HTML viewers and their files."""
import argparse
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

from check_start import check, PAGES, Links
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]


def files():
    selected = {"START_HERE.html", "WorldSim/GRAIL_NOTICE.md", *PAGES}
    for page in PAGES:
        path = ROOT / page
        for href in Links(path.read_text(encoding="utf8")).links:
            target = urlsplit(href)
            if not target.scheme and not target.netloc and target.path:
                link = (path.parent / target.path).resolve().relative_to(ROOT)
                if link.as_posix() not in PAGES and link.suffix not in (".csv", ".json"):
                    raise ValueError(f"Review unexpected viewer dependency {link}")
                selected.add(link.as_posix())
    return sorted(selected)


def build(destination):
    check(ROOT)
    if destination.exists():
        raise FileExistsError(destination)
    with TemporaryDirectory(dir=destination.parent) as td:
        archive = Path(td) / "viewers.zip"
        with ZipFile(archive, "x", compression=ZIP_DEFLATED) as out:
            for path in files():
                out.write(ROOT / path, path)
        with ZipFile(archive) as saved:
            for entry in saved.namelist():
                if saved.read(entry) != (ROOT / entry).read_bytes():
                    raise ValueError(f"Failed readback of {entry}")
            saved.extractall(Path(td) / "extracted")
        check(Path(td) / "extracted")
        archive.rename(destination)
    print(destination.name, destination.stat().st_size, "bytes")
    with destination.open("rb") as f:
        print("SHA-256", hashlib.file_digest(f, "sha256").hexdigest())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    build(cli.parse_args().output.resolve())
