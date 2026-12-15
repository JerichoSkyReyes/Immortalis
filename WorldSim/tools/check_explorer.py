"""Optional offline browser QA. Requires Playwright and local Chrome."""
import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from worldsim.explorer import data


def check(path, shots=None):
    from playwright.sync_api import sync_playwright
    issues = []
    sizes = [(1440,920),(1100,900),(835,960),(768,1024),(556,860),(390,844),(320,780)]
    if shots:
        shots.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as td, sync_playwright() as p:
        browser = p.chromium.launch(channel="chrome", headless=True, args=["--disable-gpu"])
        page = browser.new_page(viewport=dict(width=1440,height=920),accept_downloads=True)
        page.on("pageerror",lambda e:issues.append(str(e)))
        page.on("request",lambda r:issues.append("remote request") if r.url.startswith(("http:","https:")) else None)
        page.goto(path.resolve().as_uri())
        assert not issues,issues
        assert page.inner_text("#top").startswith("3,320.25")
        def shot(label):
            if shots:
                page.screenshot(path=str(shots/(label+".png")))
        shot("moon")
        reference = data()
        assert json.loads(page.locator("#payload").text_content())==reference
        checks = page.evaluate("""()=>{
            let n=0, indices=0;
            for(const a of model.cases){
                el("core").value=a.core;el("crust").value=a.crust;
                el("thickness").value=a.thickness_km+" km";el("radius").value=a.radius;
                show();
                if(el("legInner").hidden!==!a.inner_km||a!==current||el("comparison").children.length!==7)throw Error("selection");
                for(const i of [0,Math.floor(rows.length/2),rows.length-1]){
                    cursor=i;draw();
                    if(el("rho").textContent!==f(a.samples[i][1],1)||
                       el("gravity").textContent!==f(a.samples[i][2],4)||
                       el("p").textContent!==f(a.samples[i][3],4))throw Error("readouts");
                    indices++;
                }
                n++;
            }
            return [n,indices]
        }""")
        assert checks==[84,252],checks
        page.select_option("#core",value="garcia2011")
        page.select_option("#crust",value="pressure_10")
        page.click('#outer')
        page.click('[data-mode="2"]')
        page.locator("#depth").press("Home")
        assert page.inner_text("#rho")=="2,400.0"
        page.locator("#depth").press("End")
        assert "60.0 km" in page.inner_text("#depthText") and "Mantle" in page.inner_text("#depthText")
        shot("outer")
        page.click('[data-mode="3"]')
        with page.expect_download() as capture:
            page.click("#export")
        dl = capture.value
        assert dl.suggested_filename.endswith("garcia2011_pressure_10_43km_lola.csv")
        path_csv = Path(td)/"export.csv"
        dl.save_as(path_csv)
        with path_csv.open(newline="") as f:
            got = [[float(k) for k in row] for row in list(csv.reader(f))[1:]]
        assert got==page.evaluate("current.samples")
        page.click('[data-case="uniform_grail_2550"]')
        assert "Outside" in page.inner_text("#status")
        page.click("#all")
        page.locator("#depth").press("End")
        assert "Fluid core" in page.inner_text("#depthText")
        page.click("#evidence summary")
        assert page.locator("#checkrows .flag").count()==1
        page.evaluate("scrollTo(0,0)")
        for width,height in sizes:
            page.set_viewport_size(dict(width=width,height=height))
            page.evaluate("draw()")
            result = page.evaluate("""()=>({
                pageOver:document.documentElement.scrollWidth-innerWidth,
                svgOver:Array.from(document.querySelectorAll("svg:not(.mark)")).filter(s=>{
                    const box=s.getBoundingClientRect();
                    return [...s.querySelectorAll("text")].some(t=>{
                      const a=t.getBoundingClientRect(); return a.left<box.left-1||a.right>box.right+1
                    })
                }).map(s=>s.id),
                overflow:[...document.querySelectorAll(".readout>div,.metrics>div, .controls label")]
                   .filter(s=>s.scrollWidth>s.clientWidth+1).map(a=>a.innerText)})""")
            if result["pageOver"]>0 or result["svgOver"] or result["overflow"]:
                issues.append((width,result))
            if width in [390,835,320]:
                page.evaluate("scrollTo(0,0)")
                shot(f"w{width}")
                page.locator("#graph").scroll_into_view_if_needed()
                shot(f"p{width}")
        browser.close()
    if issues:
        raise AssertionError(issues)
    return {"cases":checks[0],"sample_readouts":checks[1],"widths":[s[0] for s in sizes],
            "checked_export_rows":len(got),"errors":issues}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--file", type=Path, default=Path("outputs/Moon.html"))
    cli.add_argument("--shots",type=Path)
    cli.add_argument("--record",type=Path)
    args=cli.parse_args()
    result=check(args.file,args.shots)
    if args.record:
        args.record.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")
    print(result)
