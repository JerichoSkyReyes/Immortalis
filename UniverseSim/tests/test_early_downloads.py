"""A copy of EarlyUniverse.html must contain its own downloadable tables."""
from html.parser import HTMLParser
import json
from pathlib import Path
import unittest

from validation import early_view as ev


class Downloads(HTMLParser):
    def __init__(self, page):
        super().__init__()
        self.links = set()
        self.scripts = {}
        self.current = None
        self.feed(page)
        self.close()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "a" and attrs.get("href", "").startswith(ev.FOLDER + "/"):
            self.links.add(attrs["href"])
        if tag == "script" and attrs.get("type") == "application/json":
            self.current = attrs["id"]
            self.scripts[self.current] = ""

    def handle_data(self, data):
        if self.current is not None:
            self.scripts[self.current] += data

    def handle_endtag(self, tag):
        if tag == "script":
            self.current = None


class EarlyDownloads(unittest.TestCase):
    def test_all_local_downloads_match_files_byte_for_byte(self):
        folder = Path(__file__).resolve().parents[1] / "runs"
        page = Downloads(ev.render(ev.stored(folder)))
        files = json.loads(page.scripts["csv-files"])
        files["data.json"] = page.scripts["data"].replace("<\\/", "</") + "\n"
        self.assertEqual(set(files), {"data.json"} | {p.name for p in (folder / ev.FOLDER).glob("*.csv")})
        self.assertEqual(page.links, {ev.FOLDER + "/" + name for name in files})
        for name, text in files.items():
            self.assertEqual(text.encode("utf8"), (folder / ev.FOLDER / name).read_bytes(), name)
