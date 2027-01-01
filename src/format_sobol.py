#!/home/bernt/py_env/drm_py/bin/python

# /********************************************************************************
# Project:      The Distributed Regression Model (DRM)
# Filename:     format_sobol.py
# Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
# Organization: Å Energi, www.ae.no
#
# This software is released under the MIT license:
# Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>
#
#
# Purpose:
# Converts Joe-Kuo direction-number parameters into the DRM C++ header.
#
# ********************************************************************************/

"""Convert the Joe-Kuo direction-number parameters to a DRM C++ header."""

import argparse
from pathlib import Path
import sys


MAX_DIMENSION = 256
SCRIPT_DIR = Path(__file__).resolve().parent

LICENSE = """\
Copyright (c) 2008, Frances Y. Kuo and Stephen Joe
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright
      notice, this list of conditions and the following disclaimer.

    * Redistributions in binary form must reproduce the above copyright
      notice, this list of conditions and the following disclaimer in the
      documentation and/or other materials provided with the distribution.

    * Neither the names of the copyright holders nor the names of the
      University of New South Wales and the University of Waikato
      and its contributors may be used to endorse or promote products derived
      from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY
DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE."""


def read_parameters(path):
    rows = []
    with path.open(encoding="ascii") as source:
        if source.readline().split() != ["d", "s", "a", "m_i"]:
            raise ValueError(f"{path}: invalid direction-number header")
        for dimension in range(2, MAX_DIMENSION + 1):
            line = source.readline()
            if not line:
                raise ValueError(f"{path}: missing dimension {dimension}")
            try:
                values = [int(value) for value in line.split()]
            except ValueError as error:
                raise ValueError(f"{path}: dimension {dimension}: invalid integer") from error
            if len(values) < 3:
                raise ValueError(f"{path}: dimension {dimension}: incomplete row")
            actual_dimension, degree, polynomial = values[:3]
            initial = values[3:]
            if actual_dimension != dimension:
                raise ValueError(f"{path}: expected dimension {dimension}, got {actual_dimension}")
            if not 1 <= degree <= 32 or len(initial) != degree:
                raise ValueError(f"{path}: dimension {dimension}: invalid degree or coefficient count")
            if not 0 <= polynomial < (1 << (degree - 1)):
                raise ValueError(f"{path}: dimension {dimension}: invalid polynomial coefficient")
            for index, value in enumerate(initial, start=1):
                if value <= 0 or value >= (1 << index) or value % 2 == 0:
                    raise ValueError(f"{path}: dimension {dimension}: invalid initial number {index}")
            rows.append((degree, polynomial, initial))
    return rows


def format_header(rows):
    max_degree = max(degree for degree, _, _ in rows)
    lines = [
        "/********************************************************************************",
        "Project:      The Distributed Regression Model (DRM)",
        "Filename:     sobol_directions.h",
        "Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)",
        "Organization: Å Energi, www.ae.no",
        "",
        "This software is released under the MIT license:",
        "Copyright (c) <2026> <Å Energi, Bernt Viggo Matheussen>",
        "",
        "",
        "Purpose:",
        "Provides Joe-Kuo direction-number parameters for Sobol sampling.",
        "",
        "********************************************************************************/",
        "",
        "/*",
        "Joe-Kuo D(6) direction-number parameters, dimensions 2 through 256.",
        "Source: https://web.maths.unsw.edu.au/~fkuo/sobol/new-joe-kuo-6.21201",
        "Generated by format_sobol.py. Dimension 1 is handled separately.",
        "",
        LICENSE,
        "*/",
        "#ifndef DRM_SOBOL_DIRECTIONS_H",
        "#define DRM_SOBOL_DIRECTIONS_H",
        "",
        "#include <cstddef>",
        "#include <cstdint>",
        "",
        "namespace sobol_directions {",
        f"constexpr std::size_t max_dimension = {MAX_DIMENSION};",
        f"constexpr std::size_t max_degree = {max_degree};",
        "struct Parameters {",
        "    std::uint32_t degree;",
        "    std::uint32_t polynomial;",
        "    std::uint32_t initial[max_degree];",
        "};",
        "",
        "// Entry 0 is dimension 2; unused initial numbers are zero-initialized.",
        "static const Parameters parameters[max_dimension - 1] = {",
    ]
    for dimension, (degree, polynomial, initial) in enumerate(rows, start=2):
        numbers = ", ".join(str(value) for value in initial)
        lines.append(f"    {{{degree}, {polynomial}, {{{numbers}}}}}, // {dimension}")
    lines.extend(["};", "} // namespace sobol_directions", "", "#endif", ""])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path,
                        default=SCRIPT_DIR / "new-joe-kuo-6.21201")
    parser.add_argument("output", nargs="?", type=Path,
                        default=SCRIPT_DIR / "sobol_directions.h")
    args = parser.parse_args()
    try:
        if args.input.resolve() == args.output.resolve() or (
            args.output.exists() and args.input.samefile(args.output)
        ):
            raise ValueError("input and output must be different files")
        rows = read_parameters(args.input)
        args.output.write_text(format_header(rows), encoding="utf-8")
    except (OSError, UnicodeError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    print(f"Wrote {len(rows)} rows for dimensions 2-{MAX_DIMENSION} to {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
