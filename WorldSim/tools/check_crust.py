"""Development only. Check the self-contained GRAIL viewer in Windows Chrome."""
from pathlib import Path
import sys
import argparse
import csv
import json
import tempfile
import math

ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from worldsim.crust import dataset,decode,coordinates,index_at,W,H


def verify(page,path,shots):
    model=dataset()
    fields=decode(model["map"])
    if shots:
        shots.mkdir(parents=True,exist_ok=True)
    issues=[]
    widths=(1440,1150,982,868,860,760,560,390,320)
    page.on("pageerror",lambda err:issues.append(str(err)))
    page.on("request",lambda q:issues.append(q.url) if q.url.startswith(("https:","http:")) else None)
    page.goto(path.resolve().as_uri())
    def settle():
        page.evaluate("()=>new Promise(ok=>requestAnimationFrame(()=>requestAnimationFrame(()=>ok(0))))")
    def shot(name):
        settle()
        if shots:
            page.screenshot(path=str(shots/f"{name}.png"),full_page=True)
    def inspect(m,k):
        lat,lon=coordinates(k)
        assert float(page.input_value("#lat"))==lat
        assert float(page.input_value("#lon"))==lon
        for j in range(1,5):
            a=fields[f"Model{j}_thick"][k]/200
            text=page.inner_text(f"#model{j} strong")
            assert abs(float(text)-a)<.00501,(a,text,m,k)
            if j==m:
                assert page.inner_text("#value")==text
                assert page.get_attribute(f"#model{j}","aria-pressed")=="true"
        assert bool(page.inner_text("#note"))==(abs(lat)==90)
    shot("crust")
    assert not issues,issues
    inspect(1,index_at(-20,315))
    assert page.evaluate("()=>{for(let i=0;i<N;i++){if(indexAt(...centre(i))!==i)throw Error('bad coordinates')}return N}") == W*H
    # All visible samples must use the displayed grid and projection.
    assert page.evaluate("""()=>{
      for(let side=0;side<2;side++){
        const image=imgs[side], bytes=image.data, a=thickness(1);
        let count=0;
        for(let y=0;y<diskSize;y++)for(let x=0;x<diskSize;x++){
          const i=4*(y*diskSize+x),k=inverse(x+.5,y+.5,side);
          if(k<0){if(bytes[i+3])throw Error("outside");continue}
          count++;
          const c=color(a[k]); if(bytes[i+3]!==255||c.some((b,j)=>bytes[i+j]!==b))throw Error("map value");
        }
        if(Math.abs(count-Math.PI*R*R)>3*diskSize)throw Error("map area");
      }
      return true;
    }""")
    probes=0
    for j in range(1,5):
        page.click(f"#model{j}")
        for key,idx in (("thin","map_min"),("thick","map_max"),("pole",None)):
            page.click("#"+key)
            k=index_at(-90,0) if not idx else model["ref"]["models"][str(j)][idx]
            inspect(j,k)
            probes+=1
    shot("crust_pole")
    for key,lo in (("near",0),("far",180)):
        c=page.locator("#"+key).bounding_box()
        page.mouse.click(c["x"]+c["width"]/2,c["y"]+c["height"]/2)
        # Chrome dispatches mouse events at integer CSS pixels. Infer the
        # exact expected nearest node at that pixel, even on fractional boxes.
        lx=math.floor(c["x"]+c["width"]/2)-c["x"]
        ly=math.floor(c["y"]+c["height"]/2)-c["y"]
        e=(lx/c["width"]-.5)/.468
        north=(.5-ly/c["height"])/.468
        lat=math.degrees(math.asin(north))
        lng=lo+math.degrees(math.atan2(e,math.sqrt(1-e*e-north*north)))
        assert max(abs(lat),abs(lng-lo))<.5
        inspect(4,index_at(lat,lng))
    page.fill("#lat","-23.1")
    page.fill("#lon","-13.3")
    page.click("#locate")
    target=index_at(-23.1,-13.3)
    inspect(4,target)
    with tempfile.TemporaryDirectory() as td:
        with page.expect_download() as item:
            page.click("#save")
        file=Path(td)/"line.csv"
        item.value.save_as(file)
        with file.open(encoding="utf8",newline="") as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==W
        for col,row in enumerate(rows):
            k=(target//W)*W+col
            la,lo=coordinates(k)
            assert float(row["latitude_deg_N"])==la and float(row["longitude_deg_E"])==lo
            for j in range(1,5):
                assert float(row[f"thickness_{j}_km"])==fields[f"Model{j}_thick"][k]/200
            z=fields["LOLA_PA_310"][k]/1000
            assert float(row["surface_km"])==z
            expected=z-fields["Model4_thick"][k]/200
            assert abs(float(row["base_height_km"])-expected)<1.e-10
            assert float(row["grain_kg_m3"])==fields["grain_density_310"][k]/10
            assert math.isclose(float(row["bulk_kg_m3"]),fields["grain_density_310"][k]*.093,abs_tol=1.e-8)
            assert row["model"]=="4" and row["flag"]==""
    page.locator("#cut").scroll_into_view_if_needed()
    settle()
    c=page.locator("#cut").bounding_box()
    page.mouse.click(c["x"]+39+(c["width"]-62)*.5,c["y"]+90)
    px=math.floor(c["x"]+39+(c["width"]-62)*.5)
    inspect(4,index_at(-23.1,(px-c["x"]-39)*360/(c["width"]-62)))
    page.evaluate("window.scrollTo(0,0)")
    for size in widths:
        page.set_viewport_size({"width":size,"height":950})
        settle()
        issue=page.evaluate("""()=>Array.from(document.querySelectorAll("body,header,main,section,div,aside,button,figure,table,td,th,form")).filter(e=>e.scrollWidth>e.clientWidth+1).map(e=>[e.tagName,e.id,e.className,e.scrollWidth-e.clientWidth])""")
        assert not issue,(size,issue)
        if size in (868,390,320):
            shot(f"crust{size}")
    assert not issues,issues
    return dict(nodes=W*H,models=4,export_samples=W,extreme_probes=probes,
                widths=widths,http_requests=0,errors=issues)


def check(path,shots=None):
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        browser=p.chromium.launch(channel="chrome",headless=True,args=["--disable-gpu"])
        try:
            page=browser.new_page(viewport={"width":1440,"height":955},accept_downloads=True)
            return verify(page,path,shots)
        finally:
            browser.close()


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--file",type=Path,default=ROOT/"outputs"/"Crust.html")
    cli.add_argument("--shots",type=Path)
    cli.add_argument("--record",type=Path)
    args=cli.parse_args()
    result=check(args.file,args.shots)
    if args.record:
        args.record.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")
    print(result)
