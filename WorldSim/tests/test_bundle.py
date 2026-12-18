"""Text interchange retains exact input bytes and checks the destination first."""
from pathlib import Path
import tempfile
import unittest
from tools import make_bundle, unbundle


def block(path,body="hello"):
    return f"=== BEGIN FILE: {path} ===\n{body}\n=== END FILE: {path} ===\n"


class BundleTests(unittest.TestCase):
    def test_exact_readback(self):
        text=make_bundle.build()
        data=unbundle.parse(text)
        expected={p.relative_to(make_bundle.ROOT):p.read_bytes() for p in make_bundle.collect()}
        self.assertEqual(set(data),set(expected))
        for k in data:
            if data[k]!=expected[k]:
                self.fail(f"Unmatched bundle bytes in {k}")
        self.assertIn(Path("sim_context.py"),data)
        self.assertIn(Path("evidence/T15_crust_supplied.csv"),data)
        self.assertIn(Path("worldsim/moon.html.in"),data)
        self.assertIn(Path("worldsim/moonmap.py"),data)
        self.assertNotIn(Path("evidence/moonmap_rasters.json"),data)

    def test_partial_and_duplicate(self):
        for content in (block("A")+block("a"),block("x")+"=== BEGIN FILE: y ===\n",
                        block("x")+block("x/y"),block("x").replace("END FILE: x","END FILE: z")):
            with self.assertRaises(ValueError):
                unbundle.parse(content)

    def test_bad_digest(self):
        with self.assertRaises(ValueError):
            unbundle.parse('WORLDSIM-SHA256 {"z":"bad"}\n'+block("z"))

    def test_safe_paths(self):
        for name in ("..","../escape","C:/test","dir\\..\\x","/test","x//y","thing.txt:stream",
                     "NUL","x/CON.txt","path./test","a/./b","x\nz"):
            with self.assertRaises(ValueError):
                unbundle.safe_relative(name)

    def test_existing_tree(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            (root/"a").write_bytes(b"prior")
            source=block("x/y")+block("a")
            with self.assertRaises(FileExistsError):
                unbundle.unbundle(source,root)
            self.assertFalse((root/"x").exists())
            self.assertEqual((root/"a").read_bytes(),b"prior")
            self.assertEqual(unbundle.unbundle(source,root,True),["x/y","a"])
            self.assertEqual((root/"a").read_bytes(),b"hello\n")
