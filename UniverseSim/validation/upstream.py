"""Retrieve verified sources for the optional independent simulations.

The user supplies a scratch directory. No package installation, PATH
edits, system configuration or modification of an existing checkout.
"""
from pathlib import Path,PurePosixPath
import argparse
import hashlib
import json
import urllib.request
import zipfile

REPOS={"ramses":"ramses-organisation/ramses","class":"lesgourg/class_public"}


def manifest(name):
    data=json.loads(Path(__file__).with_name("source_files.json").read_text(encoding="utf8"))
    return data[name]


def digest(file):
    with Path(file).open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def verify(name,root,revision=None):
    data=manifest(name)
    if revision and revision!=data["commit"]:
        raise ValueError("Revision mismatch")
    root=Path(root).resolve()
    for path,key in data["files"].items():
        f=(root/path).resolve()
        if not f.is_relative_to(root) or not f.is_file() or digest(f)!=key:
            raise ValueError(f"{name} source mismatch {path}")
    # Do not let extra same-name translation units shadow manifest files.
    dirs=("amr","io","hydro","pm","poisson") if name=="ramses" else ("include","main","source","tools","external")
    for top in dirs:
        for f in (root/top).rglob("*"):
            if f.is_file() and f.suffix.lower() in (".f90",".inc",".c",".h",".hpp"):
                if f.relative_to(root).as_posix() not in data["files"]:
                    raise ValueError(f"Unexpected {name} source {f.name}")
    return data["commit"]


def fetch(name,base):
    base=Path(base).resolve()
    manifest_data=manifest(name)
    archive=base/(name+".zip")
    checkout=base/name
    if checkout.exists():
        return verify(name,checkout)
    base.mkdir(exist_ok=True,parents=True)
    if not archive.exists():
        url=f"https://codeload.github.com/{REPOS[name]}/zip/{manifest_data['commit']}"
        with urllib.request.urlopen(url,timeout=180) as response:
            data=response.read()
        if hashlib.sha256(data).hexdigest()!=manifest_data["sha256"]:
            raise ValueError("Archive checksum mismatch. See source_files.json for the pinned files.")
        with archive.open("xb") as dst:
            dst.write(data)
    if digest(archive)!=manifest_data["sha256"]:
        raise ValueError(f"Expected a different {name} archive")
    with zipfile.ZipFile(archive) as z:
        if z.comment.decode("ascii")!=manifest_data["commit"]:
            raise ValueError("Wrong archive comment")
        members={PurePosixPath(*PurePosixPath(t.filename).parts[1:]).as_posix():t
                 for t in z.infolist() if not t.is_dir()}
        checkout.mkdir()
        for path,key in manifest_data["files"].items():
            data=z.read(members[path])
            target=(checkout/path).resolve()
            if not target.is_relative_to(checkout) or hashlib.sha256(data).hexdigest()!=key:
                raise ValueError(f"Invalid source entry {path}")
            target.parent.mkdir(exist_ok=True,parents=True)
            with target.open("xb") as f:
                f.write(data)
    return verify(name,checkout)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    p.add_argument("--verify-only",action="store_true")
    args=p.parse_args()
    for name in REPOS:
        digest_value=verify(name,args.base/name) if args.verify_only else fetch(name,args.base)
        print(name,digest_value)
