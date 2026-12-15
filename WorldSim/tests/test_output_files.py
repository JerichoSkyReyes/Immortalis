"""Output files must come out byte-identical on Windows and Linux.

Python writes the platform's line ending in text mode unless `newline` is given, so
every text-mode file write in WorldSim must name its line ending.
"""

import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP = {"tools/site_clones.py"}  # one-off research helper; writes outside the project


def _mode(call):
    if isinstance(call.func, ast.Attribute) and call.func.attr == "write_text":
        return "w"
    if not ((isinstance(call.func, ast.Name) and call.func.id == "open")
            or (isinstance(call.func, ast.Attribute) and call.func.attr == "open")):
        return None
    index = 1 if isinstance(call.func, ast.Name) else 0
    args = [kw.value for kw in call.keywords if kw.arg == "mode"] or call.args[index:index + 1]
    if not args or not isinstance(args[0], ast.Constant) or not isinstance(args[0].value, str):
        return None
    return args[0].value


def text_writes_without_newline():
    files = [ROOT / "start.py", *sorted((ROOT / "worldsim").glob("*.py")), *sorted((ROOT / "tools").glob("*.py"))]
    found = []
    for path in files:
        rel = path.relative_to(ROOT).as_posix()
        if rel in SKIP:
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf8"))):
            if not isinstance(node, ast.Call):
                continue
            mode = _mode(node)
            if mode and "b" not in mode and set(mode) & set("wax"):
                if not any(kw.arg == "newline" for kw in node.keywords):
                    found.append(f"{rel}:{node.lineno}")
    return found


class OutputFileTests(unittest.TestCase):
    def test_every_text_write_names_its_line_ending(self):
        self.assertEqual(text_writes_without_newline(), [])

    def test_committed_json_outputs_use_one_line_ending(self):
        for path in sorted((ROOT / "outputs").glob("*.json")):
            raw = path.read_bytes()
            lf, crlf = raw.count(b"\n"), raw.count(b"\r\n")
            self.assertIn(crlf, (0, lf), path.name)


if __name__ == "__main__":
    unittest.main()
