# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     test_generate_radiation.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Tests radiation calculations, output files, and leap-day handling.
#
# ********************************************************************************/

import sys
import tempfile
import unittest
from datetime import date
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from generate_radiation import extraterrestrial_radiation, generate_radiation


class GenerateRadiationTest(unittest.TestCase):
    def test_fao_published_example_and_polar_night(self):
        self.assertAlmostEqual(extraterrestrial_radiation(-20, 246), 32.2, delta=0.1)
        self.assertAlmostEqual(extraterrestrial_radiation(80, 355), 0.0, places=10)
        self.assertGreater(extraterrestrial_radiation(80, 172), 0)

    def test_outputs_and_leap_day(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_radiation(directory, date(2024, 2, 28), date(2024, 3, 2))
            folder = Path(directory)
            stations = (folder / "radiation_stations.txt").read_text().splitlines()
            self.assertEqual(stations, [
                "IDNR\tutm32_x\tutm32_y",
                "station1\t436980\t6539220",
                "station2\t433980\t6541208",
            ])
            rows = [
                line.split()
                for line in (folder / "austen_radiation.txt").read_text().splitlines()
            ]
            self.assertEqual(rows[0], ["Date", "station1", "station2"])
            self.assertEqual([row[0] for row in rows[1:]], [
                "2024022800", "2024022900", "2024030100",
            ])
            self.assertTrue(all(len(row) == 3 for row in rows))
            self.assertAlmostEqual(
                float(rows[1][1]),
                extraterrestrial_radiation(58.98788604327848, 59),
                places=5,
            )
            self.assertAlmostEqual(
                float(rows[1][2]),
                extraterrestrial_radiation(59.005283574143, 59),
                places=5,
            )
            self.assertNotEqual(rows[1][1], rows[1][2])

    def test_invalid_date_range(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                generate_radiation(directory, date(2024, 1, 1), date(2024, 1, 1))
            self.assertEqual(list(Path(directory).iterdir()), [])


if __name__ == "__main__":
    unittest.main()
