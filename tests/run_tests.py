#!/usr/bin/env python3
"""Run the FDTD cases against their saved reference outputs."""

import argparse
from itertools import zip_longest
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile


TESTS_DIR = Path(__file__).resolve().parent
EXECUTABLE = TESTS_DIR.parent / "build" / "bin" / "MARADO.e"

# Numerical comparison tolerances; adjust these to match the required accuracy.
RTOL = 1e-3
ATOL = 1e-10

DFTB_OUTPUTS = {
    "band.out", "charges.bin", "detailed.out", "dftb_pin.hsd", "tddump.bin"
}
OUTPUT_DIR = re.compile(r"output_(?:detector_\d{7}|q_group_\d{4})")


def input_integer(text, name, default=None):
    matches = re.findall(rf"(?im)^\s*{re.escape(name)}\s*=\s*(\d+)\s*(?:!.*)?$", text)
    if not matches and default is not None:
        return default
    if len(matches) != 1:
        raise ValueError(f"Expected one integer assignment for {name}")
    return int(matches[0])


def reference_directories(case, text):
    detectors = input_integer(text, "mxll_n_detectors", 0)
    groups = input_integer(text, "mxll_n_q_groups", 0)
    expected = {f"output_detector_{number:07d}.ok" for number in range(1, detectors + 1)}
    for number in range(1, groups + 1):
        group = case / f"mol_group_{number:07d}.in"
        header = shlex.split(group.read_text(encoding="utf-8").splitlines()[0])
        if len(header) != 4 or header[3] not in ("print_none", "print_all", "print_selected"):
            raise ValueError(f"Invalid group header in {group}")
        if header[3] != "print_none":
            expected.add(f"output_q_group_{number:04d}.ok")
    actual = {
        path.name for path in case.iterdir()
        if path.is_dir() and path.name.endswith(".ok") and OUTPUT_DIR.fullmatch(path.name[:-3])
    }
    if not expected or actual != expected:
        raise ValueError(f"Reference directories differ: expected {sorted(expected)}, found {sorted(actual)}")
    return sorted(expected)


def compare_file(reference, result):
    with reference.open(encoding="utf-8") as expected, result.open(encoding="utf-8") as actual:
        for line_number, (left, right) in enumerate(zip_longest(expected, actual), 1):
            if left is None or right is None:
                raise ValueError(f"{reference}: different number of lines at line {line_number}")
            left_tokens, right_tokens = left.split(), right.split()
            if len(left_tokens) != len(right_tokens):
                raise ValueError(f"{reference}:{line_number}: different number of fields")
            for column, (left_token, right_token) in enumerate(zip(left_tokens, right_tokens), 1):
                try:
                    left_number = float(left_token.replace("D", "E").replace("d", "e"))
                except ValueError:
                    if left_token != right_token:
                        raise ValueError(
                            f"{reference}:{line_number}:{column}: "
                            f"expected {left_token!r}, got {right_token!r}"
                        )
                    continue
                try:
                    right_number = float(right_token.replace("D", "E").replace("d", "e"))
                except ValueError as exc:
                    raise ValueError(
                        f"{reference}:{line_number}:{column}: expected a number, got {right_token!r}"
                    ) from exc
                if not (math.isfinite(left_number) and math.isfinite(right_number)):
                    raise ValueError(f"{reference}:{line_number}:{column}: non-finite number")
                if not math.isclose(left_number, right_number, rel_tol=RTOL, abs_tol=ATOL):
                    raise ValueError(
                        f"{reference}:{line_number}:{column}: "
                        f"expected {left_number:.17g}, got {right_number:.17g}"
                    )


def compare_outputs(case, work, references):
    expected_names = {name[:-3] for name in references}
    actual_names = {path.name for path in work.iterdir() if path.is_dir() and OUTPUT_DIR.fullmatch(path.name)}
    if actual_names != expected_names:
        raise ValueError(f"Output directories differ: expected {sorted(expected_names)}, found {sorted(actual_names)}")
    for name in references:
        reference = case / name
        result = work / name[:-3]
        expected_files = {path.relative_to(reference) for path in reference.rglob("*") if path.is_file()}
        actual_files = {path.relative_to(result) for path in result.rglob("*") if path.is_file()}
        if not expected_files or expected_files != actual_files:
            raise ValueError(
                f"{name}: file sets differ: expected {sorted(map(str, expected_files))}, "
                f"found {sorted(map(str, actual_files))}"
            )
        for filename in sorted(expected_files):
            compare_file(reference / filename, result / filename)


def run_case(case, mpi, threads):
    input_file = case / ("inp_mpi" if mpi else "inp_serial")
    text = input_file.read_text(encoding="utf-8")
    dimensions = input_integer(text, "mxll_dimensions")
    if dimensions not in (1, 2, 3):
        raise ValueError(f"Unsupported dimensionality: {dimensions}")
    references = reference_directories(case, text)

    with tempfile.TemporaryDirectory(prefix=f"marado-{case.name}-") as temp_dir:
        work = Path(temp_dir)
        for path in case.iterdir():
            if path.name in ("inp", "inp_serial", "inp_mpi"):
                continue
            if path.name in DFTB_OUTPUTS or path.name.startswith("temp_output_"):
                continue
            if path.name.endswith(".ok") or OUTPUT_DIR.fullmatch(path.name):
                continue
            if path.is_dir():
                shutil.copytree(path, work / path.name)
            elif path.is_file():
                shutil.copy2(path, work / path.name)

        shutil.copy2(input_file, work / "inp")
        if mpi:
            command = ["mpirun", "-np", str(2 ** dimensions), str(EXECUTABLE)]
        else:
            command = [str(EXECUTABLE)]

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(threads)
        result = subprocess.run(command, cwd=work, env=env, text=True, capture_output=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(
                f"MARADO exited with status {result.returncode}\n{result.stdout}\n{result.stderr}"
            )
        compare_outputs(case, work, references)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("serial", "mpi"), help="execution mode")
    args = parser.parse_args()
    try:
        threads = int(input("Number of OpenMP threads: "))
        if threads < 1:
            raise ValueError
    except (ValueError, EOFError):
        print("Error: the number of OpenMP threads must be a positive integer.", file=sys.stderr)
        return 2
    if not EXECUTABLE.is_file():
        print(f"Error: MARADO executable not found: {EXECUTABLE}", file=sys.stderr)
        return 2
    if args.mode == "mpi" and shutil.which("mpirun") is None:
        print("Error: mpirun was not found on PATH.", file=sys.stderr)
        return 2
    cases = sorted(path for path in TESTS_DIR.iterdir()
                   if path.is_dir() and re.match(r"^\d{2}_", path.name))
    if not cases:
        print("Error: no test cases found.", file=sys.stderr)
        return 2
    failures = 0
    for case in cases:
        print(f"Running {case.name}...", flush=True)
        try:
            run_case(case, args.mode == "mpi", threads)
        except (OSError, ValueError, RuntimeError) as exc:
            failures += 1
            print(f"FAIL {case.name}: {exc}", file=sys.stderr, flush=True)
        else:
            print(f"PASS {case.name}", flush=True)
    print(f"{len(cases) - failures}/{len(cases)} cases passed.")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
