"""Restore UTF-8 source and small reference files from a WorldSim text bundle.

    python tools/unbundle.py PROJECT_BUNDLE.txt --dest new_folder

Parse and validate the whole file before writing. Older unsealed text bundles
are accepted. A header digest detects accidental changes, not authorship.
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path, PureWindowsPath

MARK = re.compile(r"^=== (BEGIN|END) FILE: ([^\r\n]+?) ===$", re.M)
HEADER = "WORLDSIM-SHA256 "
DEVICE = re.compile(r"^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])(?:\.|$)",re.I)


def safe_relative(name):
    pieces = name.split("/")
    if (not name or PureWindowsPath(name).anchor or "\\" in name
        or any(ord(c)<32 or c in ':*?"<>|' for c in name)
        or any(x in ("", ".", "..") or x.endswith((" ", ".")) or DEVICE.match(x) for x in pieces)):
        raise ValueError(f"Unsafe path {name!r}")
    return Path(*pieces)


def restore(body, digest):
    """Recover a uniform newline convention and final-newline flag by hash."""
    if digest is None:
        return body.encode("utf8")
    if not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest):
        raise ValueError("Invalid source digest")
    for content in (body, body.removesuffix("\n")):
        for value in (content,content.replace("\n","\r\n")):
            raw = value.encode("utf8")
            if hashlib.sha256(raw).hexdigest()==digest:
                return raw
    raise ValueError("Bundle content differs from its digest")


def parse(text):
    text = text.replace("\r\n","\n")
    matches = list(MARK.finditer(text))
    if len(matches)%2:
        raise ValueError("Incomplete bundle")
    preamble = text[:matches[0].start()] if matches else text
    heads = [line[len(HEADER):] for line in preamble.splitlines() if line.startswith(HEADER)]
    if len(heads)>1:
        raise ValueError("Repeated digest header")
    digests = json.loads(heads[0]) if heads else None
    if heads and not isinstance(digests,dict):
        raise ValueError("Invalid digest header")
    result = {}
    seen = set()
    for left,right in zip(matches[::2],matches[1::2]):
        name = left[2]
        if left[1]!="BEGIN" or right[1]!="END" or name!=right[2]:
            raise ValueError("Mismatched file markers")
        rel = safe_relative(name)
        if name.casefold() in seen:
            raise ValueError("Repeated output path")
        seen.add(name.casefold())
        body = text[left.end()+1:right.start()]
        if heads and name not in digests:
            raise ValueError(f"Unlisted file {name}")
        result[rel] = restore(body,digests[name] if heads else None)
    if heads and set(digests)!={p.as_posix() for p in result}:
        raise ValueError("Missing file from bundle")
    for rel in result:
        if any(p.as_posix().casefold() in seen for p in rel.parents):
            raise ValueError("File and folder paths overlap")
    return result


def unbundle(text,dest,force=False):
    root = Path(dest).resolve()
    files = parse(text)
    for rel in files:
        target = root/rel
        folder = target.parent
        while folder!=root:
            if folder.exists() and not folder.is_dir():
                raise NotADirectoryError(str(folder))
            if folder.is_symlink() or folder.resolve()!=folder:
                raise ValueError("Linked folder in destination")
            folder = folder.parent
        if target.is_symlink() or target.resolve().parent!=target.parent:
            raise ValueError("Linked file in destination")
        if target.exists() and (not force or not target.is_file()):
            raise FileExistsError(f"{target} already exists")
    for rel,raw in files.items():
        target = root/rel
        target.parent.mkdir(parents=True,exist_ok=True)
        with target.open("wb" if force else "xb") as f:
            f.write(raw)
    return [path.as_posix() for path in files]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle",type=Path)
    parser.add_argument("--dest", required=True)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    try:
        written = unbundle(args.bundle.read_text(encoding="utf-8-sig"),args.dest,args.force)
    except (ValueError, OSError) as exc:
        sys.exit(f"Bundle error — {exc}")
    if not written:
        sys.exit("No files found")
    print(f"Restored {len(written)} files to {args.dest}")


if __name__=="__main__":
    main()
