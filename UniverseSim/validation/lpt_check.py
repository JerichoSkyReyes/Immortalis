"""One-fluid, flat matter + Lambda growth. Comparison at fixed physical epochs.

The reference uses unmodified pmwd at the commit recorded in pmwd_sources.json.
The offline check needs only the saved outputs, NumPy and SciPy.
"""
from pathlib import Path
import argparse
import numpy as np
from .qualification import read, write
from .ramses.interface import sha
from .ramses.cases import matter_background
from immortalis.lpt_growth import flat_growth
from immortalis.lpt import lpt_fields

TIMES=(.05,.10,1./3,.5,1.)
OM=(.20,.31,.50,1.)
N=16


def template():
    x,y,z=np.indices((N,)*3)*(2.*np.pi/N)
    return .10*(np.cos(x+.32)+np.sin(2*y-.12)+.6*np.cos(x+z)+.4*np.cos(y-z))


def produce(out):
    import jax
    jax.config.update("jax_enable_x64",True)
    import jax.numpy as jnp
    import pmwd as m
    root=Path(m.__file__).resolve().parent
    upstream=read(Path(__file__).with_name("pmwd_sources.json"))
    hashes={p.name:sha(p) for p in sorted(root.glob("*.py"))}
    if hashes!=upstream["files"]:
        raise ValueError("Unexpected pmwd sources")
    data=dict(a=TIMES,omega=OM,template=template())
    rows=[]
    for om in OM:
        # The requested times are knots of a 1/600 grid. No interpolation
        # error at the test epochs apart from floating-point rounding.
        cf=m.Configuration(1.,(N,)*3,a_start=.05,a_stop=1.,a_nbody_maxstep=1./600,
                a_lpt_maxstep=.005,lpt_order=2,float_dtype=jnp.float64,
                growth_rtol=1e-12,growth_atol=1e-13)
        cos=m.growth_integ(m.SimpleLCDM(cf,Omega_m=om,Omega_b=.05,h=.6766),cf)
        rows.append([np.array(m.growth(jnp.asarray(TIMES),cos,cf,order=n,deriv=k))
                     for n in (1,2) for k in (0,1)])
        print("pmwd",om,rows[-1][0],flush=True)
    data["growth"]=rows
    for a in (.05,.5):
        cf=m.Configuration(1.,(N,)*3,a_start=a,a_stop=1.,a_nbody_maxstep=.005,
            a_lpt_maxstep=.005,lpt_order=2,float_dtype=jnp.float64,growth_rtol=1e-12,growth_atol=1e-13)
        cos=m.growth_integ(m.SimpleLCDM(cf,Omega_m=.31,Omega_b=.05,h=.6766),cf)
        # Sign reversal isolates the even, purely second-order part without
        # taking any displacement or velocity from the model under test.
        for sign in (1,-1):
            q,_=m.lpt(jnp.fft.rfftn(jnp.asarray(sign*data["template"])),cos,cf)
            key=f"a{a:g}_{sign}"
            data[key+"_disp"]=np.asarray(q.disp).T.reshape(3,N,N,N)
            data[key+"_u"]=np.asarray(q.vel).T.reshape(3,N,N,N)
    out.mkdir(exist_ok=True,parents=True)
    path=out/"pmwd_lambda.npz"
    np.savez_compressed(path,**data)
    write(path.with_suffix(".json"),dict(commit=upstream["commit"],jax=jax.__version__,
                                        sources=hashes,sha256=sha(path)))


def direct(om):
    """Solve D1 and D2 themselves with a different adaptive method.

    Scale by their matter-era powers of the starting epoch, to keep
    absolute error control from dominating the initially small D2.
    """
    from scipy.integrate import solve_ivp
    start=1.e-5
    def rhs(x,y):
        a=np.exp(x)
        b=1.5*om/(om+(1-om)*a**3)
        d,v,q,u=y
        return v,b*d-(2-b)*v,u,b*(q+d*d)-(2-b)*u
    sol=solve_ivp(rhs,(np.log(start),0.),(1.,1.,3./7,6./7),
                  t_eval=np.log(TIMES),method="DOP853",rtol=5.e-13,atol=2.e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y*np.array([start,start,start*start,start*start])[:,None]


def scalar(om,panels):
    result=[]
    for a in TIMES:
        m=flat_growth(om,a,panels=panels)
        result.append((m.linear,m.linear*m.log_rate,m.second,m.second*m.second_log_rate))
    return np.asarray(result).T


def rel(x,y):
    return float(np.linalg.norm(x-y)/np.linalg.norm(y))


def compare(out):
    from .extended import local
    from .sensitivity import BASE
    from .ramses.reduce import compare_files
    path=out/"pmwd_lambda.npz"
    meta=read(path.with_suffix(".json"))
    ref=read(Path(__file__).with_name("pmwd_sources.json"))
    if (meta["sha256"]!=sha(path) or meta["commit"]!=ref["commit"] or meta["sources"]!=ref["files"]):
        raise ValueError("Unexpected pmwd inputs")
    with np.load(path) as f:
        raw=dict(f)
    np.testing.assert_array_equal(TIMES,raw["a"])
    np.testing.assert_array_equal(OM,raw["omega"])
    np.testing.assert_allclose(template(),raw["template"],rtol=0,atol=1.e-15)
    by_omega={}
    for om,other in zip(OM,raw["growth"],strict=True):
        expected=direct(om)
        series=scalar(om,192)
        difference=[float(np.max(abs(scalar(om,p)/expected-1))) for p in (48,96,192)]
        np.testing.assert_allclose(series,other,rtol=1.e-8,atol=0)
        np.testing.assert_allclose(series,expected,rtol=1.e-8,atol=0)
        by_omega[str(om)]=dict(pmwd_max_rel=float(np.max(abs(series/other-1))),
                               direct_max_rel=difference,
                               epochs=[dict(a=a,**vars(flat_growth(om,a))) for a in TIMES])
    bg=matter_background(.05/.31,.31)
    fields={}
    for a in (.05,.5):
        g=flat_growth(.31,a)
        delta=g.linear*template()
        x,v=lpt_fields(delta,g.log_rate,N,bg,a,kernel="flat_lambda")
        xe,ve=lpt_fields(delta,g.log_rate,N,bg,a)
        x1,v1=lpt_fields(delta,g.log_rate,N,bg,a,order=1)
        def test(key,ours,eds,first,convert):
            plus=convert*raw[f"a{a:g}_1_{key}"]
            minus=convert*raw[f"a{a:g}_-1_{key}"]
            odd=.5*(plus-minus)
            even=.5*(plus+minus)
            if any(not np.isfinite(x).all() or x.shape!=(3,N,N,N) for x in (plus,minus)):
                raise ValueError("Invalid reference field")
            return dict(full=rel(ours,plus),linear=rel(first,odd),
                        second=rel(ours-first,even),eds_second=rel(eds-first,even))
        fields[str(a)]=dict(psi=test("disp",x,xe,x1,1.),
                             velocity=test("u",v,ve,v1,bg.params.H0/a))
        for values in fields[str(a)].values():
            if not max(values[k] for k in ("full","linear","second"))<1.e-7:
                raise ArithmeticError(values)
    local(out,"ratio",64,{**BASE,"kernel":"flat_ratio"},matched=False)
    local(out,"full",64,BASE,matched=False)
    trial=out/"volume"/"ratio_64.npz"
    base=out/"volume"/"full_64.npz"
    response=compare_files(trial,base)
    return dict(scalar=by_omega,steps_per_efold=[48,96,192],pmwd_omega=.31,
                fields=fields,volume_64_ratio_vs_eds=response,
                scope="Scalar and field checks are one pressureless fluid. The 64^3 mixed case varies only R and its derivative.")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=Path("runs"))
    cli.add_argument("--generate",action="store_true")
    args=cli.parse_args()
    if args.generate:
        produce(args.out)
    result=compare(args.out)
    write(args.out/"lpt_check.json",result)
    print(result["fields"])


if __name__=="__main__":
    main()
