"""Measure Moon radii from global PDS LOLA rasters. Optional, offline by default.

Read pixel-registered cylindrical heights as a radial graph. Each longitude cell
in a row spans the same solid angle. This test does not change the Moon surface
used in the simulation, isostatically compensate relief, or use Earth DEMs.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import tempfile
import urllib.request

from . import constants as c
from .lunar import RADII, CORES, THICKNESSES, scenario
from .moon_interior import solve_linear_mantle

ROOT = Path(__file__).resolve().parent.parent
BASE = ("https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/"
        "lrolol_1xxx/data/lola_gdr/cylindrical/float_img/")
# Local hashes of the original bytes downloaded in December 2026. These check
# replay of the pinned inputs. They are not signatures issued by the PDS.
SOURCES = {
    4: ("V3.0", 5125, "37315910c3064d66623180fe49e91abc6c0c6b43b064042d2ac8002d997479d4",
        "6eaee9376442dc851b8f8e94790499ec339d923367d7b8608a4316088b85bd45"),
    8: ("V2.0", 4583, "1a2169249d2a1159805abaa3a304bdd2b8f8fef2690c471e7d54c884e7d65bc8",
        "240147d9af3c593ad3fb1ba1c45ac365927c9a6236e3a020aaee9bdf589cccf2"),
    16: ("V3.1", 5139, "b39b1e1ec3d7dbd0ec451f1d4df0304ab383f6ebbc52601b8bf819e0a8d5111a",
         "c6b790f14409f0a74d6640b69ddb0c48b8cd3e330117366162669f85f567a432")
}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(path, size, digest, online=False):
    if not path.exists():
        if not online:
            raise FileNotFoundError(f"{path} absent. Use --fetch to request the pinned PDS files.")
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            candidate = Path(tmp) / "pds"
            total = 0
            with urllib.request.urlopen(BASE+path.name, timeout=90) as r, candidate.open("wb") as f:
                for block in iter(lambda: r.read(1024*1024), b""):
                    total += len(block)
                    if total > size:
                        raise ValueError("Unexpected PDS file size")
                    f.write(block)
            fetch(candidate, size, digest)
            if not path.exists():
                candidate.rename(path)
    if path.stat().st_size != size or sha(path) != digest:
        raise ValueError(f"Check local data and upstream product version for {path.name}")
    return path


def labels(text, ppd):
    """Read only the PDS3 fields required by this pinned product family."""
    version = SOURCES[ppd][0]
    prod = f"LDEM_{ppd}_FLOAT"
    n = 180*ppd
    entries = {}
    for line in text.splitlines():
        k, sep, v = line.partition("=")
        if sep:
            entries[k.strip()] = re.sub(r"\s+<.*?>$", "", v.strip()).strip('"')
    expected = {
        "PDS_VERSION_ID":"PDS3", "DATA_SET_ID":"LRO-L-LOLA-4-GDR-V1.0",
        "INSTRUMENT_ID":"LOLA", "TARGET_NAME":"MOON", "PRODUCT_ID":prod,
        "PRODUCT_VERSION_ID":version, "^IMAGE":prod+".IMG", "NAME":"HEIGHT",
        "SAMPLE_TYPE":"PC_REAL", "UNIT":"KILOMETER", "SAMPLE_BITS":"32",
        "MAP_PROJECTION_TYPE":"SIMPLE CYLINDRICAL", "POSITIVE_LONGITUDE_DIRECTION":"EAST",
        "COORDINATE_SYSTEM_NAME":"MEAN EARTH/POLAR AXIS OF DE421"
    }
    required = dict(LINES=n, LINE_SAMPLES=2*n, FILE_RECORDS=n, RECORD_BYTES=8*n,
                    LINE_FIRST_PIXEL=1, SAMPLE_FIRST_PIXEL=1, LINE_LAST_PIXEL=n,
                    SAMPLE_LAST_PIXEL=2*n, LINE_PROJECTION_OFFSET=n/2-.5,
                    SAMPLE_PROJECTION_OFFSET=n-.5, MAP_RESOLUTION=ppd, MAXIMUM_LATITUDE=90,
                    MINIMUM_LATITUDE=-90, WESTERNMOST_LONGITUDE=0, EASTERNMOST_LONGITUDE=360,
                    MAP_PROJECTION_ROTATION=0, OFFSET=1737.4, SCALING_FACTOR=1)
    for k, v in expected.items():
        if entries.get(k) != v:
            raise ValueError(f"Unexpected {prod} {k} = {entries.get(k)}")
    for k, v in required.items():
        if float(entries.get(k, "nan")) != v:
            raise ValueError(f"Unexpected {prod} {k} = {entries.get(k)}")
    return entries


def stream(path, n):
    unpack = struct.Struct(f"<{2*n}f")
    with path.open("rb") as f:
        for _ in range(n):
            row = f.read(unpack.size)
            if len(row) != unpack.size:
                raise ValueError("Truncated DEM")
            yield unpack.unpack(row)
        if f.read(1):
            raise ValueError("Extra bytes in DEM")


def weights(n):
    """Fraction of 4 pi in each complete row, north to south."""
    edges = [math.cos(math.pi*i/n) for i in range(n+1)]
    return [(a-b)*.5 for a,b in zip(edges,edges[1:])]


def coarsen(rows, n, factor):
    """Replace blocks by solid-angle weighted mean heights of the same raster."""
    if type(factor) is not int or factor <= 0 or n % factor:
        raise ValueError("Expected a positive integer factor dividing the row count")
    w = weights(n)
    source = iter(rows)
    for start in range(0, n, factor):
        block = [next(source, None) for _ in range(factor)]
        if any(row is None or len(row) != 2*n for row in block):
            raise ValueError("Misaligned source")
        use = w[start:start+factor]
        total = math.fsum(use)*factor
        yield tuple(math.fsum(f*math.fsum(row[j:j+factor]) for f,row in zip(use,block))/total
                    for j in range(0,2*n,factor))
    if next(source,None) is not None:
        raise ValueError("Extra row")


def moments(rows, n, offset_km=1737.4):
    """Full solid angle averages of height powers, plus direct radius cubed."""
    if type(n) is not int or n < 1 or not math.isfinite(offset_km) or offset_km <= 20:
        raise ValueError("Invalid sphere")
    w = weights(n)
    pieces = [[] for _ in range(6)]
    direct_cube = []
    minimum, maximum = math.inf, -math.inf
    for i, row in enumerate(rows):
        if i >= n or len(row) != 2*n or not all(-20. < x < 20. for x in row):
            raise ValueError("Bad shape, outlier or nonfinite height")
        minimum, maximum = min(minimum,min(row)), max(maximum,max(row))
        f = w[i]/(2*n)
        h2 = [x*x for x in row]
        pieces[0].append(w[i])
        pieces[1].append(f*math.fsum(row))
        pieces[2].append(f*math.fsum(h2))
        pieces[3].append(f*math.fsum(x*y for x,y in zip(row,h2)))
        pieces[4].append(f*math.fsum(x*x for x in h2))
        pieces[5].append(f*math.fsum(x*y*y for x,y in zip(row,h2)))
        direct_cube.append(f*math.fsum((offset_km+x)**3 for x in row))
    if len(direct_cube) != n:
        raise ValueError("Wrong row count")
    h = [math.fsum(q) for q in pieces]
    mean = offset_km+h[1]
    variance = max(h[2]-h[1]*h[1], 0.)
    cubic = sum(math.comb(3,j)*h[j]*offset_km**(3-j) for j in range(4))
    err = abs(cubic/math.fsum(direct_cube)-1)
    if err > 2e-14 or abs(h[0]-1)>1e-14:
        raise ArithmeticError("Angular normalization or raw radius cube check failed")
    vol = cubic**(1/3)
    return dict(samples=2*n*n, minimum_km=minimum, maximum_km=maximum, datum_km=offset_km,
                height_powers_km=h, standard_deviation_m=1000*math.sqrt(variance),
                angular_mean_radius_m=1000*mean, volume_equivalent_radius_m=1000*vol,
                volume_minus_mean_m=1000*(vol-mean), volume_minus_jpl_m=1000*vol-c.R_MOON_M,
                mean_minus_williams_m=1000*mean-c.R_MOON_LOLA_M,
                cube_crosscheck_relative=err)


def analyze(folder, ppd, online=False):
    _, count, check_lbl, check_img = SOURCES[ppd]
    n = ppd*180
    base = folder/f"ldem_{ppd}_float"
    lbl = fetch(base.with_suffix(".lbl"), count, check_lbl, online)
    image = fetch(base.with_suffix(".img"), n*n*8, check_img, online)
    entries = labels(lbl.read_text(encoding="ascii"),ppd)
    stats = moments(stream(image,n),n,float(entries["OFFSET"]))
    md5 = json.loads((ROOT/"evidence"/"pds_md5.json").read_text(encoding="utf8"))["md5"]
    for path in (lbl,image):
        h = hashlib.md5(usedforsecurity=False)
        with path.open("rb") as f:
            for block in iter(lambda: f.read(1024*1024),b""):
                h.update(block)
        if h.hexdigest() != md5[path.name]:
            raise ValueError(f"PDS checksum mismatch for {path.name}")
    ex = [float(entries["MINIMUM"]),float(entries["MAXIMUM"])]
    ok = max(abs(ex[0]-stats["minimum_km"]),abs(ex[1]-stats["maximum_km"]))<.0005001
    return dict(label_extrema_km=ex, label_matches_extrema_at_metre=ok, pds_md5_match=True,
                product=entries["PRODUCT_ID"], version=entries["PRODUCT_VERSION_ID"],
                creation_time=entries["PRODUCT_CREATION_TIME"], directory=BASE,
                label=lbl.name, label_sha256=check_lbl, raster=image.name, raster_sha256=check_img,
                pixels_per_degree=ppd, **stats)


def relief_terms(stats, surface_m, density):
    """Mass and mean principal moment of uniform relief relative to a sphere.

    For the trace divided by three, dI_mean = (2/3) r^2 dm in any direction.
    We integrate only over the radial interval between the model's surface
    and the topographic boundary, with negative mass where the surface recedes.
    """
    if not all(math.isfinite(x) and x > 0 for x in (surface_m, density)):
        raise ValueError("Invalid relief model")
    r = surface_m/1000
    ref = stats["datum_km"]
    h = stats["height_powers_km"]
    if len(h)!=6 or not all(math.isfinite(x) for x in h) or abs(h[0]-1)>1e-14:
        raise ValueError("Expected raw height moments 0..5")
    def delta(k):
        base = (ref-r)*sum(ref**(k-1-j)*r**j for j in range(k))
        terms = [math.comb(k,j)*ref**(k-j)*h[j] for j in range(1,k+1)]
        return (base+math.fsum(terms))*1000**k
    return 4*math.pi*density*delta(3)/3, 8*math.pi*density*delta(5)/15


def shape_sensitivity(stats):
    """Keep the Moho and deeper boundaries spherical and fixed in space."""
    result = []
    mass = c.M_MOON_KG
    ref = c.MOON_I_MR2_GRAIL_REF_RADIUS_M
    moment = c.MOON_I_MR2_GRAIL*mass*ref**2
    for name,r in RADII.items():
        for core in CORES:
            for crust in ("uniform_grail_2550","uniform_seismic_2760"):
                for thickness in THICKNESSES:
                    model,_ = scenario(core,crust,thickness,name)
                    sh = model[-1]
                    if (sh.zone!="moon_crust" or sh.fluid or sh.rho_in!=sh.rho_out
                        or (stats["datum_km"]+stats["minimum_km"])*1000 <= sh.r_in):
                        raise ValueError("Relief needs a single uniform crust down to the Moho")
                    dm,di = relief_terms(stats,r,sh.rho_out)
                    # solve_linear_mantle scales the normalized target by its
                    # input mass. Convert back to keep the dimensional target.
                    adjusted_m = mass-dm
                    adjusted_i = (moment-di)/(adjusted_m*ref**2)
                    base = [s for s in model if s.zone=="moon_mantle"]
                    changed,(top,bottom) = solve_linear_mantle(model,adjusted_m,adjusted_i,ref)
                    m_err = (math.fsum(s.mass() for s in changed)+dm)/mass-1
                    i_err = (math.fsum(s.inertia() for s in changed if not s.fluid)+di)/moment-1
                    if max(abs(m_err),abs(i_err))>1e-12:
                        raise ArithmeticError("Relief residuals exceed solve tolerance")
                    result.append(dict(surface=name,core=core,crust=crust,thickness_km=thickness,
                                       mass_change_kg=dm, solid_inertia_change_kg_m2=di,
                                       mass_residual=m_err, solid_inertia_residual=i_err,
                                       top_shift_kg_m3=top-base[-1].rho_out,
                                       bottom_shift_kg_m3=bottom-base[0].rho_in))
    return result


def run(folder, online=False):
    datasets = [analyze(folder,p,online) for p in SOURCES]
    top = datasets[-1]
    n = 180*top["pixels_per_degree"]
    reduced = {}
    for factor in (2,4):
        rows = coarsen(stream(folder/top["raster"], n), n, factor)
        low = moments(rows,n//factor)
        if abs(low["angular_mean_radius_m"]-top["angular_mean_radius_m"])>1e-7:
            raise ArithmeticError("Rebinning changed the angular mean")
        if low["volume_equivalent_radius_m"]>top["volume_equivalent_radius_m"]+1e-7:
            raise ArithmeticError("Rebinning increased the mean cube")
        reduced[str(top["pixels_per_degree"]//factor)] = low
    return dict(products=datasets, rebinned_16_pixels_per_degree=reduced,
                relief_model="16 ppd outer surface. Uniform uncompensated crust above a spherical Moho.",
                relief=shape_sensitivity(top),
                interpretation=("These grids share instrument data and have different release dates. "
                                "Their scatter is not an uncertainty estimate. No default radius changed."))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,default=ROOT/"data"/"lola_global")
    parser.add_argument("--fetch",action="store_true", help="Download missing public inputs, about 87 MB")
    parser.add_argument("--out",type=Path,default=ROOT/"outputs"/"lola_global.json")
    a = parser.parse_args()
    result = run(a.cache, a.fetch)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2,allow_nan=False)+"\n",encoding="utf8",newline="\r\n")
    for row in result["products"]:
        print(row["product"], row["version"], row["angular_mean_radius_m"],
              row["volume_equivalent_radius_m"],row["volume_minus_mean_m"],"m")


if __name__=="__main__":
    main()
