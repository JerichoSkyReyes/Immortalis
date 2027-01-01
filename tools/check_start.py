"""Check START_HERE.html in a checkout or an extracted viewer folder, offline."""
import argparse
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit

SITE = "https://jerichoskyreyes.github.io/Immortalis/"
GUIDE = "https://github.com/JerichoSkyReyes/Immortalis/blob/main/GUIDE.md"

# These strings identify real embedded data or the rendered report.
PAGES = {
    "UniverseSim/runs/Immortalis.html": '"replay":[[',
    "UniverseSim/runs/EarlyUniverse.html": '"thermal_history":{"title":',
    "UniverseSim/runs/Today.html": '"halos_today":{"title":',
    "UniverseSim/runs/MilkyWay.html": '"small_clumps":{"title":',
    "WorldSim/outputs/Map.html": '"sites":[{"id":"cr1",',
    "WorldSim/outputs/Surface.html": '"grid":{"source":',
    "WorldSim/outputs/Crust.html": '"map":{"source":',
    "WorldSim/outputs/Moon.html": '"cases":[{',
    "WorldSim/outputs/report.html": "<h2>Earth-Moon system</h2>",
    "UniverseSim/history/8.4/runs/Gravity.html": "const run={",
    "UniverseSim/history/8.4/runs/Gas.html": "const frames=[{",
}


class Links(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.links = []
        self.feed(html)
        self.close()

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.links.append(dict(attrs)["href"])


def require_file(folder, relative):
    # Check actual spelling even on case-insensitive file systems.
    target = folder
    for name in relative.split("/"):
        if name not in {entry.name for entry in target.iterdir()}:
            raise FileNotFoundError(f"Missing file or incorrect case in {folder / relative}")
        target = target / name
    if not target.is_file():
        raise ValueError(f"Expected a file at {target}")
    return target


def check(folder):
    start = require_file(folder, "START_HERE.html")
    menu = start.read_text(encoding="utf8")
    links = Links(menu).links
    if sorted(links) != sorted([*PAGES, SITE, GUIDE]):
        raise ValueError(f"Unexpected links in {start}: {links}")
    template = folder / "WorldSim/worldsim/viewer_links.html.in"
    # A portable folder omits the sources. In that case use the embedded script.
    marker = '<script id="viewer-links">'
    if marker not in menu:
        raise ValueError("Missing local navigation")
    script = marker + menu.split(marker, 1)[1].split("</script>", 1)[0] + "</script>"
    if SITE not in script or (template.is_file() and template.read_text(encoding="utf8").strip() != script):
        raise ValueError("Launcher navigation differs from the template")
    count = 0
    for relative, marker in PAGES.items():
        page = require_file(folder, relative)
        html = page.read_text(encoding="utf8")
        if marker not in html or not html.rstrip().endswith("</html>"):
            raise ValueError(f"Missing embedded output or incomplete HTML in {page}")
        if relative.startswith("WorldSim/") and script not in html:
            raise ValueError(f"Missing or stale navigation in {page}")
        for href in Links(html).links:
            target = urlsplit(href)
            if not target.scheme and not target.netloc and target.path:
                require_file(page.parent, target.path)
                count += 1
    print(f"Verified {len(PAGES)} full HTML pages and {count} local links inside them.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    check(cli.parse_args().folder)
