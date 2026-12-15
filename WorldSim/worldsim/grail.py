"""Use the four published GRAIL crust models as conditional radial boundaries.

This is a forward integral over the archived maps plus a two-parameter
mantle fit. It does not re-invert lunar tracking data. Every angular input
uses the archive's principal-axis frame and 0.25-degree nodes. In particular,
the radar or topography cell centres of other products are never substituted.

Run with --archive PATH to reproduce from the Zenodo ZIP or --fetch to obtain
it first. The offline model needs only the integrated coefficients in evidence/.
"""
import argparse
from array import array
import hashlib
import json
import math
from pathlib import Path
import tempfile
import urllib.request
from functools import lru_cache
from zipfile import ZipFile

from . import constants as c
from .lunar import CORES
from .moon_interior import Shell, load_models, solve_linear_mantle
from .lola_global import ROOT, sha

ARCHIVE = "GRAILCrustalThicknessArchive.zip"
URL = "https://zenodo.org/records/997347/files/" + ARCHIVE + "?download=1"
DOI = "10.5281/zenodo.997347"
MD5 = "88467d4cf4960ab7416e36a79d4f2da7"  # Zenodo record
SHA256 = "4ea89cac2564f666c0eed5300c6d4852b43c284d46f80631d0bdd5710353ad2c"
SIZE = 96142347
PREFIX = "GRAILCrustalThicknessArchive/Data/"
# Mean thickness (km), porosity, mantle density (kg/m^3), filter half-power
# degree as tabulated in the archive. The last two are input metadata.
PARAMS = {1:(34,.12,3220,80), 2:(35,.07,3360,80),
          3:(43,.12,3150,70), 4:(43,.07,3300,70)}
N = 720
EVIDENCE = ROOT/"evidence"/"grail.json"


def verified(path, fetch=False):
    path = Path(path)
    if not path.exists():
        if not fetch:
            raise FileNotFoundError(f"Supply the original Zenodo ZIP at {path} or use --fetch")
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as td:
            source = Path(td)/ARCHIVE
            total = 0
            with urllib.request.urlopen(URL,timeout=240) as response, source.open("xb") as dst:
                for chunk in iter(lambda: response.read(1024*1024),b""):
                    total += len(chunk)
                    if total>SIZE:
                        raise ValueError("Unexpected archive length")
                    dst.write(chunk)
            verified(source)
            if not path.exists():
                source.rename(path)
    if path.stat().st_size!=SIZE or sha(path)!=SHA256:
        raise ValueError("Unexpected GRAIL edition or corrupt download")
    md5 = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024),b""):
            md5.update(chunk)
    if md5.hexdigest()!=MD5:
        raise ValueError("Archive and published MD5 disagree")
    return path


@lru_cache(maxsize=4)
def weights(n):
    """Clenshaw-Curtis weights for the sphere average over cos(colatitude)."""
    if type(n) is not int or n<4 or n%2:
        raise ValueError("Need an even number of latitude intervals")
    endpoint = .5/(n*n-1)
    half = [endpoint]
    for j in range(1,n//2+1):
        theta = math.pi*j/n
        series = math.fsum(2*math.cos(2*k*theta)/(4*k*k-1) for k in range(1,n//2))
        half.append((1-series-(-1)**j/(n*n-1))/n)
    w = half+half[-2::-1]
    if len(w)!=n+1 or min(w)<=0 or abs(math.fsum(w)-1)>1.e-14:
        raise ArithmeticError("Invalid angular quadrature")
    return tuple(w)


@lru_cache(maxsize=4)
def open_weights(n):
    """Fejér's second rule for cos(theta), normalized for a spherical mean.

    The endpoints have zero weight. Keep both poles for audit and plotting,
    including the southern .dat value which does not match the zonal series.
    """
    if type(n) is not int or n<4 or n%2:
        raise ValueError("Need an even number of latitude intervals")
    half=[0.]
    for j in range(1,n//2+1):
        angle=math.pi*j/n
        odd=math.fsum(math.sin(k*angle)/k for k in range(1,n,2))
        half.append(2*math.sin(angle)*odd/n)
    result=half+half[-2::-1]
    if len(result)!=n+1 or min(result[1:-1])<=0 or abs(math.fsum(result)-1)>1.e-13:
        raise ArithmeticError("Invalid open spherical quadrature")
    return tuple(result)


def zonal_mean(coeff,theta):
    """Longitude mean of 4pi-normalized real spherical harmonics."""
    if not coeff or not 0<=theta<=math.pi:
        raise ValueError("Invalid zonal data")
    x=math.cos(theta)
    a,b=1.,x
    terms=[coeff[0]]
    for l,v in enumerate(coeff[1:],1):
        terms.append(math.sqrt(2*l+1)*b*v)
        a,b=b,((2*l+1)*x*b-l*a)/(l+1)
    return math.fsum(terms)


def check_zonal(z,stem,values,origin,scale):
    """Test every ring against the m=0 series and quantify the final row."""
    coeff=[]
    with z.open(PREFIX+stem+".sh") as f:
        for line in f:
            if not line.strip():
                continue
            degree,m,value,sine=map(float,line.split())
            if m==0:
                if degree!=len(coeff) or sine or not math.isfinite(value):
                    raise ValueError("Invalid zonal expansion")
                coeff.append(value)
    if len(coeff)!=311:
        raise ValueError("Expected the archived degree-310 zonal expansion")
    mean=[origin+scale*math.fsum(row)/len(row) for row in rows(values)]
    projected=[zonal_mean(coeff,math.pi*j/N) for j in range(N+1)]
    diff=[a-b for a,b in zip(mean,projected)]
    closed=math.fsum(x*w for x,w in zip(mean,weights(N)))
    opened=math.fsum(x*w for x,w in zip(mean,open_weights(N)))
    expected_shift=diff[-1]*weights(N)[-1]
    if (max(map(abs,diff[:-1]))>1.e-5 or abs(closed-coeff[0]-expected_shift)>1.e-6
        or abs(opened-coeff[0])>1.e-6):
        raise ArithmeticError(f"Unexplained zonal residual for {stem}")
    return dict(unit="kg/m3" if scale==1 else "m",rings=len(mean),
                max_abs_other_rings=max(map(abs,diff[:-1])),south_grid=mean[-1],
                south_harmonics=projected[-1],south_minus_harmonics=diff[-1],
                south_minus_adjacent_mean=mean[-1]-mean[-2],
                closed_mean_minus_degree_zero=closed-coeff[0],
                open_mean_minus_degree_zero=opened-coeff[0])


def validate_grid(values,n):
    """Archive repeats the 0-degree meridian at 360 degrees, including the poles."""
    k = 2*n+1
    if (len(values)!=(n+1)*k or not all(map(math.isfinite,values)) or
        values[::k]!=values[k-1::k] or min(values[:k])!=max(values[:k])
        or min(values[-k:])!=max(values[-k:])):
        raise ValueError("Bad finite grid, longitude seam or poles")


def read_grid(z,stem):
    path = PREFIX+stem
    with z.open(path+".dat") as f:
        values = array("d",map(float,f))
    validate_grid(values,N)
    with z.open(path+".sh") as f:
        degree,order,coeff,sine = map(float,f.readline().split())
    if degree!=0 or order!=0 or sine!=0 or not math.isfinite(coeff):
        raise ValueError("Expected zonal term of degree zero")
    return values,coeff


def rows(values,step=1,n=N):
    if type(step) is not int or step<1 or n%step:
        raise ValueError("Sampling step must divide the number of intervals")
    k = 2*n+1
    for j in range(0,n+1,step):
        yield values[j*k:(j+1)*k-1:step]


def half_means(row):
    """Hemisphere split at PA 90 and 270 degrees, sharing both boundary nodes."""
    if len(row)%4 or len(row)<4:
        raise ValueError("Need whole quadrants")
    k = len(row)//4
    boundary = .5*(row[k]+row[3*k])
    return ((math.fsum(row[:k])+math.fsum(row[3*k+1:])+boundary)/(2*k),
            (math.fsum(row[k+1:3*k])+boundary)/(2*k))


def extrema(field,n):
    answer = {}
    for label,fn in (("min",min),("max",max)):
        value = fn(field)
        j,i = divmod(field.index(value),2*n+1)
        answer[label] = dict(value_km=value, latitude_deg=90-180*j/n,east_deg=180*i/n)
    return answer


def integrate(surface,grain,thickness,moho,reference_m,porosity,*,n=N,step=1):
    """Angular moments of the radial crust and mantle boundaries, in SI.

    'moho' is signed height relative to the degree-zero radius, negative
    below it. The thickness is always checked against the paired grids.
    No relief approximation is used in r^3 or r^5.
    """
    if (not math.isfinite(reference_m) or reference_m<=0 or not 0<=porosity<1
        or n%2 or type(step) is not int or step<1 or n%step or (n//step)%2):
        raise ValueError("Invalid grid or material parameters")
    grids = surface,grain,thickness,moho
    if any(len(a)!=(n+1)*(2*n+1) for a in grids):
        raise ValueError("Different grid shapes")
    w = open_weights(n//step)
    count = 2*(n//step)
    parts = []
    worst = 0.
    for weight,h,g,t,b in zip(w,*(rows(a,step,n) for a in grids)):
        if min(t)<=0 or min(g)<=0 or min(b)*1000<=-reference_m:
            raise ValueError("Nonpositive thickness, material or radial boundary")
        residual = max(abs(y-z-x) for x,y,z in zip(t,h,b))
        if not math.isfinite(residual) or residual>1.e-8:
            raise ValueError("Thickness does not equal surface minus interface")
        worst = max(worst,residual)
        top = [reference_m+1000*y for y in h]
        base = [reference_m+1000*y for y in b]
        bulk = [(1-porosity)*v for v in g]
        v = [(x**3-y**3)/3 for x,y in zip(top,base)]
        mass = math.fsum(d*r for d,r in zip(bulk,v))
        moment = math.fsum(d*(x**5-y**5) for d,x,y in zip(bulk,top,base))*(2/15)
        averages = (math.fsum(t),math.fsum(h),math.fsum(g),math.fsum(v),mass,moment,
                    math.fsum(x**3 for x in top),math.fsum(z*z for z in t),
                    sum(z<10 for z in t),sum(z>50 for z in t),
                    *(math.fsum(x**p for x in base) for p in range(1,6)))
        a,b = half_means(t)
        parts.append([v*weight/count for v in averages]+[weight*a,weight*b])
    mean,h,g,v,m,i,s3,t2,thin,thick,*rest = map(math.fsum,zip(*parts))
    if abs(mean-.5*(rest[-2]+rest[-1]))>1.e-10:
        raise ArithmeticError("Hemisphere and full means disagree")
    if not all(map(math.isfinite,(mean,h,g,v,m,i,s3,t2,*rest))) or v<=0:
        raise ArithmeticError("Bad spherical integral")
    return dict(nodes=len(w)*count,spacing_deg=180/(len(w)-1),
                max_thickness_misfit_km=worst, mean_thickness_km=mean,
                std_thickness_km=math.sqrt(max(0.,t2-mean**2)),
                near_km=rest[-2],far_km=rest[-1],
                fraction_below_10_km=thin,fraction_above_50_km=thick,
                mean_surface_height_km=h,mean_grain_density_kg_m3=g,
                volume_equivalent_radius_m=s3**(1/3),
                volume_m3=4*math.pi*v, mass_kg=4*math.pi*m,
                solid_moment_kg_m2=4*math.pi*i, bulk_kg_m3=m/v,
                interface_moments_m=[1.,*rest[:5]])


def coefficients(p,a,b):
    """Integral of r^p times a linear density from a to the local boundary B.

    b[j] is the average of B**j. The density interpolation variable for
    each radial column is (r-a)/(B-a). Dividing out B-a analytically leaves
    a polynomial and avoids storing the entire angular grid for replay.
    """
    if (p not in (2,4) or len(b)!=6 or b[0]!=1 or min(b)<=0 or not 0<a<b[1]
        or not all(map(math.isfinite,b))):
        raise ValueError("Invalid mantle bounds or moments")
    all_r = (b[p+1]-a**(p+1))/(p+1)
    upper = (b[p+1]-math.fsum(b[p+1-j]*a**j for j in range(1,p+2))/(p+1))/(p+2)
    if not 0<upper<all_r:
        raise ValueError("Invalid basis integrals")
    return all_r-upper,upper


def solve(core,stats,reference_m,mean_thickness):
    """Hold the core fixed. Solve for bottom and top density across all columns."""
    shells = load_models(reference_m,mean_thickness)[core]
    core_layers = [s for s in shells if s.zone=="moon_core"]
    bottom = core_layers[-1].r_out
    fixed_mass = math.fsum(s.mass() for s in core_layers)
    fixed_solid = math.fsum(s.inertia() for s in core_layers if not s.fluid)
    total_mass = c.M_MOON_KG
    total_i = c.MOON_I_MR2_GRAIL*total_mass*c.MOON_I_MR2_GRAIL_REF_RADIUS_M**2
    m0,m1 = (4*math.pi*t for t in coefficients(2,bottom,stats["interface_moments_m"]))
    i0,i1 = (8*math.pi/3*t for t in coefficients(4,bottom,stats["interface_moments_m"]))
    m = total_mass-fixed_mass-stats["mass_kg"]
    i = total_i-fixed_solid-stats["solid_moment_kg_m2"]
    det = m0*i1-m1*i0
    if det<=m0*i1*1.e-12:
        raise ArithmeticError("Degenerate mantle fit")
    low,high = (m*i1-m1*i)/det,(m0*i-m*i0)/det
    if not (0<low<math.inf and 0<high<math.inf):
        raise ArithmeticError("Nonphysical mantle fit")
    mass_error = (low*m0+high*m1-m)/total_mass
    moment_error = (low*i0+high*i1-i)/total_i
    if max(abs(mass_error),abs(moment_error))>1.e-12:
        raise ArithmeticError("Constraints not recovered")
    # A separate equal-mean spherical case isolates the additional change
    # when replacing a uniform crust by the distributed boundaries.
    r = reference_m-mean_thickness*1000
    density = stats["bulk_kg_m3"]
    uniform = Shell("control",r,reference_m,density,density,False,
                    "moon_crust","GRAIL-MEAN-CONTROL","derived")
    control = [s for s in shells if s.zone!="moon_crust"]+[uniform]
    _,(ut,ub) = solve_linear_mantle(control)
    return dict(top_kg_m3=high,bottom_kg_m3=low,denser_inward=low>high,
                mass_residual=mass_error,solid_moment_residual=moment_error,
                sphere_top_kg_m3=ut,sphere_bottom_kg_m3=ub,
                top_shift_kg_m3=high-ut,bottom_shift_kg_m3=low-ub)


def fit(grid,reference,thickness):
    return {core:solve(core,grid,reference,thickness) for core in CORES}


def analyze(z):
    surface,r = read_grid(z,"LOLA_PA_310")
    grain,g0 = read_grid(z,"grain_density_310")
    rings={"LOLA_PA_310":check_zonal(z,"LOLA_PA_310",surface,r,1000),
           "grain_density_310":check_zonal(z,"grain_density_310",grain,0.,1)}
    models = {}
    for j,(t,p,rho,degree) in PARAMS.items():
        tt,t0 = read_grid(z,f"Model{j}_thick")
        mm,m0 = read_grid(z,f"Model{j}_cmi")
        rings[f"Model{j}_thick"]=check_zonal(z,f"Model{j}_thick",tt,0.,1000)
        rings[f"Model{j}_cmi"]=check_zonal(z,f"Model{j}_cmi",mm,r,1000)
        data = surface,grain,tt,mm,r,p
        full = integrate(*data)
        half = integrate(*data,step=2)
        if (abs(r-t0-m0)>1.e-5 or abs(t0-t*1000)>1.e-5 or
            abs(1000*full["mean_thickness_km"]-t0)>1.e-5 or
            abs(full["mean_grain_density_kg_m3"]-g0)>1.e-5 or
            abs(1000*full["mean_surface_height_km"])>1.e-5 or
            abs(full["interface_moments_m"][1]-m0)>1.e-5):
            raise ArithmeticError("Grid means disagree with archived degree-zero coefficients")
        models[str(j)] = dict(porosity=p,source_mantle_kg_m3=rho,filter_degree=degree,
            thickness_degree_zero_m=t0,interface_degree_zero_m=m0,extrema=extrema(tt,N),
            full=full,half=half,solutions=fit(full,r,t),half_solutions=fit(half,r,t))
        print("GRAIL",j,"near/far",full["near_km"],full["far_km"],
              "mass",full["mass_kg"],"mean bulk",full["bulk_kg_m3"],flush=True)
    return dict(doi=DOI,archive=ARCHIVE,sha256=SHA256,md5=MD5,reference_m=r,
                grain_degree_zero_kg_m3=g0,models=models,zonal_audit=rings,
                quadrature="Open Fejer type II in cos(colatitude). Periodic longitude, no duplicate endpoint.",
                frame="Principal axes of the archived GRAIL and LOLA models",
                interpretation="Uniform porosity by model. Radial columns above fixed spherical cores. "
                   "Gravity informed the input maps. Mass and solid moment are fit constraints.")


def replay(path=EVIDENCE):
    """Check integrated inputs, solve all columns and verify both sampling grids."""
    record = json.loads(Path(path).read_text(encoding="utf8"))
    if (record["sha256"]!=SHA256 or record["md5"]!=MD5 or record["doi"]!=DOI
        or set(record["models"])!=set(map(str,PARAMS))):
        raise ValueError("Incorrect model set or digest")
    rings=record["zonal_audit"]
    expected={"LOLA_PA_310","grain_density_310",*(f"Model{j}_{k}" for j in PARAMS for k in ("thick","cmi"))}
    if set(rings)!=expected:
        raise ValueError("Incomplete ring comparison")
    for row in rings.values():
        if (row["rings"]!=N+1 or not 0<=row["max_abs_other_rings"]<=1.e-5
            or not abs(row["open_mean_minus_degree_zero"])<1.e-6 or
            not abs(row["south_grid"]-row["south_harmonics"]-row["south_minus_harmonics"])<1.e-7
            or not abs(row["closed_mean_minus_degree_zero"]-row["south_minus_harmonics"]*.5/(N*N-1))<1.e-6):
            raise ValueError("Inconsistent pole evidence")
    r = record["reference_m"]
    rows = []
    for j,(t,p,rho,l) in PARAMS.items():
        model = record["models"][str(j)]
        if (model["porosity"]!=p or model["source_mantle_kg_m3"]!=rho or
            model["filter_degree"]!=l or abs(model["thickness_degree_zero_m"]-t*1000)>1.e-5
            or abs(model["interface_degree_zero_m"]+t*1000-r)>1.e-5):
            raise ValueError("Mismatched model header")
        for key,field,n in (("full","solutions",N),("half","half_solutions",N//2)):
            stats = model[key]
            if (stats["nodes"]!=2*n*(n+1) or stats["spacing_deg"]!=180/n
                or not 0<=stats["max_thickness_misfit_km"]<1.e-8
                or abs(stats["mean_thickness_km"]-t)>1.e-5
                or abs(stats["interface_moments_m"][1]+1000*t-r)>.01
                or abs(stats["near_km"]+stats["far_km"]-2*t)>1.e-5
                or abs(stats["bulk_kg_m3"]-stats["mass_kg"]/stats["volume_m3"])>1.e-8):
                raise ValueError("Invalid GRAIL quadrature")
            for core,sol in fit(stats,r,t).items():
                orig = model[field][core]
                for k,v in sol.items():
                    if not math.isclose(v,orig[k],rel_tol=1.e-11,abs_tol=1.e-8):
                        raise ValueError(f"Fit disagrees for model {j}, {field}, {core}, {k}")
                if key=="full":
                    rows.append(dict(model=j,core=core,porosity=p,mean_thickness_km=t,
                        near_km=stats["near_km"],far_km=stats["far_km"],
                        mass_kg=stats["mass_kg"],crust_volume_mean_kg_m3=stats["bulk_kg_m3"],
                        archive_mantle_kg_m3=rho,**sol))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive",type=Path,default=ROOT/"data"/"grail"/ARCHIVE)
    cli.add_argument("--fetch",action="store_true")
    cli.add_argument("--out",type=Path,default=ROOT/"outputs"/"grail.json")
    args = cli.parse_args()
    with ZipFile(verified(args.archive,args.fetch)) as z:
        result = analyze(z)
    args.out.parent.mkdir(exist_ok=True,parents=True)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf8",newline="\n")
    print(len(replay(args.out)),"fits verified")


if __name__=="__main__":
    main()
