# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     test_format_sobol.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Tests Sobol header generation, reproducibility, and invalid input handling.
#
# ********************************************************************************/

import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SRC = Path(__file__).resolve().parents[1]
SCRIPT = SRC / "format_sobol.py"
SOURCE = SRC / "new-joe-kuo-6.21201"


class FormatSobolTest(unittest.TestCase):
    def run_script(self, source, output):
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(source), str(output)],
            text=True, capture_output=True, check=False,
        )

    def test_header_matches_source_and_is_reproducible(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "directions.h"
            result = self.run_script(SOURCE, output)
            self.assertEqual(result.returncode, 0, result.stderr)
            header = output.read_text(encoding="utf-8")
            source_lines = SOURCE.read_text(encoding="ascii").splitlines()[1:256]
            pattern = re.compile(r"^\s*\{(\d+), (\d+), \{([\d, ]+)\}\}, // (\d+)$", re.MULTILINE)
            generated = pattern.findall(header)
            self.assertEqual(len(generated), 255)
            for source, (degree, polynomial, initial, dimension) in zip(source_lines, generated):
                values = [int(value) for value in source.split()]
                actual = [int(dimension), int(degree), int(polynomial)]
                actual.extend(int(value) for value in initial.split(", "))
                self.assertEqual(actual, values)
            self.assertIn("max_dimension = 256;", header)
            self.assertIn("Copyright (c) 2008, Frances Y. Kuo and Stephen Joe", header)
            result = self.run_script(SOURCE, output)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(output.read_text(encoding="utf-8"), header)

    def test_invalid_input_does_not_replace_output(self):
        lines = SOURCE.read_text(encoding="ascii").splitlines()[:256]
        cases = [
            lines[:10],
            [lines[0], "3 1 0 1"] + lines[2:],
            [lines[0], "2 2 0 1"] + lines[2:],
            [lines[0], "2 1 1 1"] + lines[2:],
            [lines[0], "2 1 0 2"] + lines[2:],
            [lines[0], "2 1 0 x"] + lines[2:],
            ["bad header"] + lines[1:],
        ]
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.txt"
            output = Path(directory) / "directions.h"
            for case in cases:
                with self.subTest(row=case[0:2]):
                    source.write_text("\n".join(case) + "\n", encoding="ascii")
                    output.write_text("unchanged", encoding="ascii")
                    result = self.run_script(source, output)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("Error:", result.stderr)
                    self.assertEqual(output.read_text(encoding="ascii"), "unchanged")

    def test_input_cannot_be_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.txt"
            source.write_text("unchanged", encoding="ascii")
            result = self.run_script(source, source)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("input and output must be different", result.stderr)
            self.assertEqual(source.read_text(encoding="ascii"), "unchanged")


if __name__ == "__main__":
    unittest.main()
