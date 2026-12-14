"""Package optional original cubes and reference files from a completed run.

Usage from the repository root:
    python tools/archive_runs.py DEST --cases SCRATCH
Only the three primary RAMSES volumes are bundled. No executables, vendor
libraries or compiler working directories are included. Refuse overwrites.
"""
import argparse
from pathlib import Path
import json
from zipfile import ZipFile, ZIP_DEFLATED
import hashlib
import tempfile

ROOT=Path(__file__).resolve().parents[1]
SIZES=(32,64,128)


def sha(file):
    digest=hashlib.sha256()
    with file.open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):
            digest.update(block)
    return digest.hexdigest()


def checked_paths(directory,entries,folder):
    for name,digest in sorted(entries.items()):
        path=directory/name
        if (path.resolve().is_relative_to(directory.resolve()) and path.is_file()
                and path.relative_to(directory).as_posix()==name and ".." not in path.parts
                and sha(path)==digest):
            yield path,folder+"/"+name,digest
        else:
            raise ValueError("Missing or inconsistent data for "+name)


def local(runs):
    for n in SIZES:
        for tag in ("full","matched"):
            name=f"{tag}_{n}"
            record=json.loads((runs/"volume"/(name+".json")).read_text(encoding="utf8"))
            expected={"endpoint.npz",*(f"frame_{i:02d}.npz" for i in range(25))}
            if set(record["arrays"])!=expected:
                raise ValueError("Missing frame information for "+name)
            yield from checked_paths(runs/"arrays"/name,record["arrays"],"UniverseSim/runs/arrays/"+name)


def raw(runs,cases):
    for n in SIZES:
        name=f"volume_{n}"
        record=json.loads((runs/"ramses"/(name+".json")).read_text(encoding="utf8"))
        p=cases/name
        if (len(record["inputs"])!=12 or len(record["outputs"])!=20
            or json.loads((p/"input.json").read_text(encoding="utf8"))!=record["inputs"]
            or (p/"exe.sha256").read_text(encoding="ascii")!=record["exe"]):
            raise ValueError("Mismatched RAMSES manifest for "+name)
        entries={**record["inputs"],**record["outputs"],"ramses.log":record["log_sha256"],
                 "input.json":sha(p/"input.json"),"exe.sha256":sha(p/"exe.sha256")}
        yield from checked_paths(p,entries,"cases/"+name)


def archive(target,rows):
    index={}
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        path=Path(tmp)/target.name
        with ZipFile(path,"x",compression=ZIP_DEFLATED,compresslevel=2) as z:
            for file,name,digest in rows:
                z.write(file,name)
                index[name]=dict(sha256=digest,bytes=file.stat().st_size)
        with ZipFile(path) as z:
            if len(z.namelist())!=len(index):
                raise ValueError("Unexpected archive length")
            for name,entry in index.items():
                h=hashlib.sha256()
                with z.open(name) as s:
                    for chunk in iter(lambda:s.read(1024*1024),b""):
                        h.update(chunk)
                if entry["sha256"]!=h.hexdigest():
                    raise ValueError("Read-back failed for "+name)
        if target.exists():
            raise FileExistsError(target)
        path.rename(target)
    report=dict(sha256=sha(target),bytes=target.stat().st_size,entries=index)
    print(target.name,len(index),report["bytes"],report["sha256"],flush=True)
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest",type=Path)
    p.add_argument("--cases",type=Path)
    p.add_argument("--runs",type=Path,default=ROOT/"UniverseSim"/"runs")
    args=p.parse_args()
    args.dest.mkdir(exist_ok=True,parents=True)
    groups={"Immortalis-8.5-arrays.zip":local(args.runs.resolve())}
    if args.cases:
        groups["Immortalis-8.5-RAMSES.zip"]=raw(args.runs.resolve(),args.cases.resolve())
    for name in [*groups,"data_index.json"]:
        if (args.dest/name).exists():
            raise FileExistsError(args.dest/name)
    table={k:archive(args.dest/k,v) for k,v in groups.items()}
    (args.dest/"data_index.json").write_text(json.dumps(table,indent=2)+"\n",encoding="utf8",newline="\n")
