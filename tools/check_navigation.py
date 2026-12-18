"""Optional navigation regression tests with Playwright, Chrome and mobile WebKit."""
import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from urllib.parse import urljoin

from playwright.sync_api import sync_playwright
from check_start import PAGES, SITE

ROOT = Path(__file__).resolve().parents[1]
WORLD = "WorldSim/outputs/"
EARLY = "UniverseSim/runs/early_universe/"
DOWNLOADS = {"report": (WORLD, 35), "earlyuniverse": (EARLY, 16)}


def routes():
    for target in PAGES:
        yield "START_HERE.html", target, target
    moon = ("Surface.html", "Crust.html", "Moon.html")
    for name in (*moon, "report.html"):
        for other in moon:
            if name != other:
                yield WORLD + name, other, WORLD + other
    for name in moon:
        yield WORLD + name, "Map.html", WORLD + "Map.html"
    for other in ("Surface.html", "Crust.html"):
        yield WORLD + "Map.html", other, WORLD + other
    yield WORLD + "report.html", "summary.json", WORLD + "summary.json"


def check(browser, mobile, standalone):
    width = 390 if mobile else 1280
    ctx = browser.new_context(viewport={"width": width, "height": 840},
                              has_touch=mobile, is_mobile=mobile)
    # Exercise fallback without depending on connectivity or the current deployment.
    ctx.route(SITE + "**", lambda r: r.fulfill(status=200, content_type="text/html",
                                              body="<title>Hosted fallback</title>"))
    tab = ctx.new_page()
    tab.set_default_timeout(12500)
    errors = []
    tab.on("pageerror", lambda error: errors.append(str(error)))
    with TemporaryDirectory() as tmp:
        for isolated in (False, True):
            for src, label, dst in routes():
                path = ROOT / src
                if isolated:
                    single = Path(tmp) / "separate copy.html"
                    copyfile(path, single)
                    path = single
                expected = urljoin(SITE, dst) if isolated else (ROOT / dst).as_uri()
                tab.goto(path.as_uri())
                link = tab.locator(f'a[href="{label}"]')
                if mobile:
                    link.tap()
                else:
                    link.click()
                tab.wait_for_url(expected)
                assert tab.url == expected, (tab.url, expected)
                if isolated:
                    assert tab.title() == "Hosted fallback"
                elif dst.endswith(".html"):
                    assert tab.title() and "ERR_FILE" not in tab.inner_text("body")
                    assert tab.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"), dst
            print(width, "isolated" if isolated else "folder", "links passed", flush=True)
    if standalone:
        ctx.unroute_all()
        ctx.set_offline(True)
        requests = []
        tab.on("request", lambda r: requests.append(r.url[:100])
               if r.url.startswith(("http:", "https:")) else None)
        tab.goto(standalone.resolve().as_uri())
        for path in PAGES:
            slug = Path(path).stem.lower()
            tab.locator(f'#launcher a[href="#{slug}"]').click()
            screen = tab.frame_locator("#screen iframe")
            screen.locator("body").wait_for()
            if slug == "surface":
                screen.locator('a[href="#crust"]').click()
                tab.wait_for_url("**#crust")
                screen.locator('a[href="#surface"]').wait_for()
                tab.go_back()
                tab.wait_for_url("**#surface")
                screen.locator('a[href="#crust"]').wait_for()
            if slug in DOWNLOADS:
                folder, count = DOWNLOADS[slug]
                downloads = screen.locator("a[download]")
                names = {link.get_attribute("download") for link in downloads.all()}
                assert len(names) == count, (slug, names)
                for name in sorted(names):
                    with tab.expect_download() as download:
                        downloads.and_(screen.locator(f'[download="{name}"]')).first.click()
                    assert download.value.path().read_bytes() == (ROOT / folder / name).read_bytes()
            tab.locator("#home").click()
            tab.locator("#launcher").wait_for()
        assert not requests, requests
        print(width, "single HTML passed", flush=True)
    ctx.close()
    if errors:
        raise AssertionError(errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--webkit", action="store_true", help="Use Playwright WebKit instead of Chrome")
    parser.add_argument("--standalone", type=Path, help="Also test the all-in-one HTML offline")
    args = parser.parse_args()
    with sync_playwright() as p:
        browser = p.webkit.launch() if args.webkit else p.chromium.launch(channel="chrome")
        try:
            for phone in (True, False):
                check(browser, phone, args.standalone)
        finally:
            browser.close()
