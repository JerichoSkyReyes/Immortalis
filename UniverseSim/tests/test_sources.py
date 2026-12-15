import io
import json
import unittest
from contextlib import redirect_stdout
from validation.check_pdg import SNAPSHOT, verify


class Sources(unittest.TestCase):
    def test_selected_display_values_and_warning(self):
        with redirect_stdout(io.StringIO()) as log:
            verify(json.loads(SNAPSHOT.read_text(encoding="utf8")))
        self.assertIn("2025 S043M display vs numeric discrepancy",log.getvalue())

    def test_bad_units(self):
        data = json.loads(SNAPSHOT.read_text(encoding="utf8"))
        data["2024"]["rows"]["S004M"]["unit"] = "GeV"
        with self.assertRaises(ValueError), redirect_stdout(io.StringIO()):
            verify(data)
