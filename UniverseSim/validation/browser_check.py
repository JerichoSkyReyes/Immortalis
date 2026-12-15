"""Optional offline Chrome checks of the standalone replay and its CSV output."""
import argparse
import json
import tempfile
from pathlib import Path
from time import monotonic
import numpy as np
from .qualification import write,read


def projected(d,start,depth,cut):
    n=len(d)
    d=d.astype(float)
    if cut:
        k=np.fft.fftfreq(n)*n
        k2=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2
        d=1+np.fft.ifftn(np.fft.fftn(d-1)*((k2>0)&(k2<=cut**2))).real
    return d[:,:,start*n//16:(start+depth)*n//16].mean(axis=2)


def check(out,shots=None,channel="chrome"):
    from playwright.sync_api import sync_playwright
    errors=[]
    observations=[]
    sizes=[(1440,900),(1280,800),(1024,768),(925,740),(768,1024),(612,850),(390,844),(320,720)]
    with tempfile.TemporaryDirectory() as td,sync_playwright() as p:
        browser=p.chromium.launch(channel=channel,headless=True,args=["--disable-gpu"])
        page=browser.new_page(viewport=dict(width=1400,height=925),accept_downloads=True)
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.on("request",lambda r: errors.append("Unexpected request") if r.url.startswith(("http:","https:")) else None)
        page.goto((out/"Immortalis.html").resolve().as_uri())
        assert not errors,errors
        assert page.inner_text("#step")=="25 / 25"
        n=page.evaluate("N()")
        def shot(name):
            if shots:
                shots.mkdir(exist_ok=True,parents=True)
                page.screenshot(path=str(shots/(name+".png")),full_page=True)
        shot("desktop")
        def sample(label,files,start,depth,cut=0):
            page.select_option("#depth",str(depth))
            page.locator("#location").evaluate("(e,v)=>{e.value=v;e.dispatchEvent(new Event('input'))}",start)
            page.select_option("#filter",str(cut))
            with page.expect_download() as event:
                page.click("#download")
            file=Path(td)/"sample.csv"
            event.value.save_as(file)
            data=np.loadtxt(file,delimiter=",",skiprows=1)
            grid=page.evaluate("N()")
            assert data.shape==(grid**2,9)
            np.testing.assert_array_equal(data[:,0],np.tile(np.arange(grid)*160/grid,grid))
            np.testing.assert_array_equal(data[:,1],np.repeat(np.arange(grid)*160/grid,grid))
            assert np.all(data[:,2]==10*start) and np.all(data[:,3]==10*depth)
            assert np.all(data[:,5]==(160/cut if cut else 0))
            np.testing.assert_allclose(data[:,6]-data[:,7],data[:,8],atol=1e-14,rtol=0)
            for j,(path,key) in enumerate(files):
                with np.load(path) as fields:
                    expected=projected(fields[key],start,depth,cut)
                delta=float(np.max(abs(data[:,6+j].reshape(grid,grid).T-expected)/(1+abs(expected))))
                if delta>(1.e-6 if cut else 5.e-5):
                    raise ArithmeticError(f"Wrong display projection {label} {key} {delta}")
                observations.append(dict(case=label,field=key,cut=cut,error=delta))
        def files(i):
            return [(out/"arrays"/f"full_{n}"/f"frame_{i:02d}.npz",k) for k in ("gas","cold")]
        sample("endpoint",files(24),6,4)
        page.click("#diff")
        assert page.get_attribute("#diff","aria-pressed")=="true"
        shot("difference")
        page.locator("#plot0").hover(position=dict(x=42,y=72))
        page.locator("#plot0").click(position=dict(x=42,y=72))
        value=page.inner_text("#coord")
        page.locator("#plot1").hover(position=dict(x=10,y=15))
        assert page.inner_text("#coord")==value and page.inner_text("#unlock")=="Unpin"
        page.locator("#plot0").press("ArrowRight")
        assert page.inner_text("#coord")!=value
        page.locator("#plot0").press("Escape")
        assert page.inner_text("#unlock")=="Pin point"
        page.click("#side")
        page.locator("#time").press("Home")
        sample("start",files(0),15,1,8)
        page.locator("#time").evaluate("e=>{e.value=12;e.dispatchEvent(new Event('input'))}")
        sample("midpoint",files(12),0,16,4)
        page.select_option("#speed","175")
        page.click("#play")
        page.wait_for_function("document.querySelector('#step').textContent==='25 / 25'",timeout=14000)
        assert not page.evaluate("Boolean(S.timer)")
        page.click("#play")
        page.wait_for_function("document.querySelector('#step').textContent==='2 / 25'",timeout=4000)
        page.click("#play")
        page.click("#compare")
        assert not page.evaluate("Boolean(S.timer)")
        for grid in [32,64,128]:
            page.select_option("#grid",str(grid))
            for key in ("gas","cold"):
                page.click("#"+("gas" if key=="gas" else "dm"))
                sample("compare_"+str(grid),[(out/"arrays"/f"matched_{grid}"/"frame_24.npz",key),
                                          (out/"external"/f"volume_{grid}.npz",key)],3,8,
                       2 if key=="cold" else 0)
        page.click("#gas")
        page.select_option("#filter","0")
        shot("comparison")
        page.click("#diff")
        page.click("#contours")
        assert not page.locator(".iso").first.is_visible()
        for width,height in sizes:
            page.set_viewport_size(dict(width=width,height=height))
            for view in ("replay","compare","method"):
                page.click("#"+view)
                page.wait_for_timeout(100)
                overflow=page.evaluate("document.documentElement.scrollWidth-innerWidth")
                assert overflow<=1,(width,height,view,overflow)
                if view!="method":
                    boxes=page.evaluate("""Array.from(document.querySelectorAll('#rampLabels span'))
                        .map(e=>e.getBoundingClientRect()).filter(r=>r.width).map(r=>[r.left,r.right])""")
                    assert all(a[1]<=b[0]+.5 for a,b in zip(boxes,boxes[1:])),(width,boxes)
                if width==390:
                    shot(view+"_mobile")
        assert not errors,errors
        version=browser.version
        browser.close()
    return dict(browser=channel,version=version,viewports=sizes,samples=observations,
                worst=max(v["error"] for v in observations),page_errors=errors)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("runs"))
    p.add_argument("--shots",type=Path)
    p.add_argument("--channel",default="chrome")
    args=p.parse_args()
    result=check(args.out,args.shots,args.channel)
    write(args.out/"browser_check.json",result)
    print("Verified",len(result["samples"]),"projections,",len(result["viewports"]),"sizes",result["worst"])
