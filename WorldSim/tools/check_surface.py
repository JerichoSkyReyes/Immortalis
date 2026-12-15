"""Optional browser QA for the offline Moon surface reader. Playwright & Chrome."""
from pathlib import Path
import sys
import argparse
import csv
import json
import tempfile

ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from worldsim.surface import dataset,pixels,coordinates,cell,WIDTH,HEIGHT


def check(path,shots=None):
    from playwright.sync_api import sync_playwright
    model=dataset()
    heights=pixels(model["grid"])
    if shots:
        shots.mkdir(parents=True,exist_ok=True)
    issues=[]
    widths=(1440,1100,880,835,768,550,390,320)
    with tempfile.TemporaryDirectory() as td,sync_playwright() as p:
        browser=p.chromium.launch(channel="chrome",headless=True,args=["--disable-gpu"])
        page=browser.new_page(viewport={"width":1440,"height":955},accept_downloads=True)
        page.on("pageerror",lambda error:issues.append(str(error)))
        page.on("request",lambda q:issues.append(q.url) if q.url.startswith(("https:","http:")) else None)
        page.goto(path.absolute().as_uri())
        def settle():
            page.evaluate("()=>new Promise(ok=>requestAnimationFrame(()=>requestAnimationFrame(()=>ok(0))))")
        def shot(name):
            settle()
            if shots:
                page.screenshot(path=str(shots/f"{name}.png"))
        def inspect(k,offset=0):
            lat,lon=coordinates(k)
            assert float(page.input_value("#lat"))==lat
            assert float(page.input_value("#lon"))==lon
            v=page.inner_text("#value").replace(",","").replace("−","-").replace("m","").strip()
            assert int(v)==heights[k]+offset,(v,k)
            r=(model["jpl"]+heights[k])/1000
            assert f"{r:,.3f}" in page.inner_text("#radius")
        shot("surface")
        assert not issues,issues
        inspect(cell(-14,74))
        for key in ("near","far","south","low","high"):
            page.click(f'[data-centre="{key}"]')
            k={"near":cell(0.,0.),"far":cell(0.,180.),"south":cell(-90,0),
               "high":model["high"],"low":model["low"]}[key]
            inspect(k)
        page.click("#lola")
        inspect(model["high"],249)
        page.uncheck("#shade")
        shot("lola_high")
        r=page.evaluate("""()=>{
          for(let i=0;i<Z.length;i++){
            if(indexAt(...centre(i))!==i)throw Error("centre index");
          }
          const c=ball.getContext("2d"), a=c.getImageData(0,0,ball.width,ball.height).data;
          let m=0;for(let i=3;i<a.length;i+=4)m+=a[i]>0;
          return [m/(ball.width*ball.height),Z.length];
        }""")
        assert .69<r[0]<.71 and r[1]==WIDTH*HEIGHT,r
        with page.expect_download() as capture:
            page.click("#save")
        local=Path(td)/"export.csv"
        capture.value.save_as(local)
        with local.open(encoding="utf8",newline="") as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==WIDTH
        for j,row in enumerate(rows):
            k=(model["high"]//WIDTH)*WIDTH+j
            assert (float(row["latitude_deg_N"]),float(row["longitude_deg_E"]))==coordinates(k)
            assert int(row["map_height_m"])==heights[k]
            assert int(row["relative_height_m"])==heights[k]+249
            assert float(row["radius_m"])==heights[k]+model["jpl"]
        page.fill("#lat","20")
        page.fill("#lon","-0.1")
        page.click("#locate")
        inspect(cell(20,-.1),249)
        page.locator("#pick").press("Home")
        inspect(cell(20,0.),249)
        page.click("#jpl")
        page.check("#shade")
        disk=page.locator("#ball").bounding_box()
        assert disk
        x=disk["x"]+.5*disk["width"]
        y=disk["y"]+.5*disk["height"]
        orig=page.input_value("#lon")
        page.mouse.move(x,y)
        page.mouse.down()
        page.mouse.move(x+80,y+20,steps=4)
        page.mouse.up()
        assert orig!=page.input_value("#lon")
        for w in widths:
            page.set_viewport_size({"width":w,"height":865})
            settle()
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth"),w
            assert page.locator("#ball").bounding_box()["width"]>=220,w
            page.click("[data-centre=near]")
            inspect(cell(0,0))
            if w in (835,390,320):
                page.evaluate("window.scrollTo(0,0)")
                shot(f"surface_{w}")
        page.click('a[href="Moon.html"]')
        assert page.url.endswith("Moon.html")
        page.click('a[href="Surface.html"]')
        assert page.url.endswith("Surface.html")
        assert not issues,issues
        browser.close()
    return dict(widths=widths,grid_cells=r[1],export_rows=len(rows),disk_fraction=r[0],errors=issues)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--shots",type=Path)
    cli.add_argument("--record",type=Path)
    cli.add_argument("--page",type=Path,default=ROOT/"outputs"/"Surface.html")
    a=cli.parse_args()
    result=check(a.page,a.shots)
    if a.record:
        a.record.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")
    print(result)
