"""Regression tests for the comparative haemoglobin teaching activity."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from molecular_jigsaw.conservation import global_identity, read_case, write_materials
from molecular_jigsaw.model import builtin_names


class ConservationTests(unittest.TestCase):
    def test_alignment(self):
        self.assertEqual(global_identity("ACDE", "ACDE")["identity"], 1.0)
        aligned = global_identity("ACDE", "ACE")
        self.assertEqual(aligned["identical"], 3)
        self.assertEqual(aligned["columns"], 4)
        self.assertEqual(aligned["aligned_query"].replace("-", ""), "ACE")
        self.assertEqual(aligned["identity"], .75)
        with self.assertRaises(ValueError):
            global_identity("ACX", "ACD")

    def test_real_sequences(self):
        data = read_case()
        cases = {c["pdb"]:c for c in data["cases"]}
        for pdb, expected in {"2HHB":((141,141),(146,146)),
                              "1GCV":((62,143),(51,146)),
                              "2QSP":((124,141),(122,146))}.items():
            for kind,(same,columns) in zip(("alpha","beta"),expected):
                info=cases[pdb]["identity"][kind]
                self.assertEqual((info["identical"], info["columns"]), (same,columns))
                self.assertEqual(info["aligned_query"].replace("-", ""),cases[pdb]["sequences"][kind])
        self.assertEqual(sorted(data["contact_presence"].values()),[1,3,3,3,3,3])
        self.assertEqual(data["contact_presence"]["beta1+beta2"],1)
        self.assertNotIn("conservation", builtin_names())

    def test_materials(self):
        with TemporaryDirectory() as d:
            data=write_materials(d)
            root=Path(d)
            self.assertTrue((root/"student/conservation_card.pdf").read_bytes().startswith(b"%PDF"))
            worksheet=(root/"student/worksheet.html").read_text()
            self.assertIn("43.4%",worksheet)
            self.assertIn("Not",data["definition"]["limitations"])
            self.assertTrue((root/"teacher/answers.html").is_file())
            self.assertTrue((root/"teacher/results.json").is_file())
            self.assertFalse((root/"student/results.json").exists())


if __name__ == "__main__":
    unittest.main()
