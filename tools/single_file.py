"""Pack the complete Immortalis viewers into one browser file, including downloads."""
import argparse
from base64 import b64encode
from gzip import compress
from html import escape
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

from check_start import PAGES, Links, require_file

ROOT = Path(__file__).resolve().parents[1]
PANEL = Path(__file__).with_name("single_view.html.in")
TYPES = {".csv": "text/csv", ".json": "application/json"}
SLUG = {path: Path(path).stem.lower() for path in PAGES}
ANCHOR = re.compile(r"<a\s[^>]*>", re.I)
HREF = re.compile(r"""\bhref=(["'])([^"']*)\1""", re.I)


def launcher():
    """Keep the folder launcher's layout, with only in-document destinations."""
    source = (ROOT / "START_HERE.html").read_text(encoding="utf8")
    source = re.sub(
        r"<!-- folder:start -->(.*?)<!-- folder:end -->",
        lambda m: "Works offline" if 'id="mode"' in m[1] else "", source, flags=re.S
    )
    source = re.sub(r"<script\b.*?</script>", "", source, flags=re.S)
    seen = set()

    def change(match):
        anchor = match[0]
        page = re.search(r"""data-page=(["'])([^"']*)\1""", anchor) or HREF.search(anchor)
        if page is None or page[2] not in SLUG:
            raise ValueError(f"Unexpected launcher link {anchor}")
        seen.add(page[2])
        return HREF.sub(f'href="#{SLUG[page[2]]}"', anchor)

    source = ANCHOR.sub(change, source)
    expected = sorted("#" + slug for slug in SLUG.values())
    if seen != PAGES.keys() or len(set(expected)) != len(PAGES) or sorted(Links(source).links) != expected:
        raise ValueError("Incomplete or ambiguous viewer list")
    source = source.replace(
        "</h1>", f"</h1>\n    <p>All {len(PAGES)} viewers and their data are in this file. "
        "Choose a simulation to open it offline.</p>\n"
        "    <noscript><p>Open this file in a web browser with JavaScript enabled. "
        "Some phone previews cannot run interactive pages.</p></noscript>"
    )
    notice = escape((ROOT / "WorldSim/GRAIL_NOTICE.md").read_text(encoding="utf8"))
    return source.replace("<body>", '<body>\n<div id="launcher">').split("</body>")[0] + (
        '<details id="notice"><summary>GRAIL attribution and license</summary>'
        f'<pre>{notice}</pre></details>\n</div>\n'
    )


def viewer(path):
    """Rewrite only static links. Each viewer retains its own scripts and exports."""
    page = require_file(ROOT, path)
    html = page.read_text(encoding="utf8")
    if PAGES[path] not in html or not html.rstrip().endswith("</html>"):
        raise ValueError(f"Incomplete viewer {path}")

    def change(match):
        anchor = match[0]
        href = HREF.search(anchor)[2]
        url = urlsplit(href)
        if url.scheme or url.netloc:
            if 'target=' not in anchor:
                return anchor[:-1] + ' target="_blank" rel="noopener">'
            return anchor
        if not url.path:
            return anchor
        target = (page.parent / url.path).resolve().relative_to(ROOT).as_posix()
        if target in SLUG:
            slug = SLUG[target]
            # The blob URL has no sibling files. Route through the outer document.
            link = (f'href="#{slug}" '
                    f'onclick="parent.postMessage(\'{slug}\', \'*\');return false"')
        else:
            file = require_file(ROOT, target)
            if file.suffix not in TYPES:
                raise ValueError(f"Unexpected local link {href} in {path}")
            content = b64encode(file.read_bytes()).decode("ascii")
            link = (f'download="{escape(file.name)}" '
                    f'href="data:{TYPES[file.suffix]};base64,{content}"')
        return HREF.sub(lambda _: link, anchor)

    html = ANCHOR.sub(change, html)
    for href in Links(html).links:
        if not href.startswith(("#", "https://", "data:")):
            raise ValueError(f"Unresolved link in {path}")
    return html.encode("utf8")


def build(destination):
    if destination.exists():
        raise FileExistsError(destination)
    with TemporaryDirectory(dir=destination.parent) as directory:
        output = Path(directory) / "Immortalis.html"
        with output.open("wb") as stream:
            style, panel = PANEL.read_bytes().split(b"</style>", 1)
            home = launcher().encode("utf8")
            stream.write(home.replace(b"</head>", style + b"</style>\n</head>"))
            # Independent members let a phone open one viewer without decoding the others.
            for path, slug in SLUG.items():
                packed = compress(viewer(path), compresslevel=6, mtime=0)
                stream.write(f'<script type="application/gzip" id="view-{slug}">'.encode("ascii"))
                stream.write(b64encode(packed))
                stream.write(b"</script>\n")
            stream.write(panel)
        output.rename(destination)
    print(f"Built {destination.name} with {len(SLUG)} viewers, {destination.stat().st_size:,} bytes")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    build(cli.parse_args().output.resolve())
