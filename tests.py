#!/usr/bin/env python3
"""Replay both proofs and check that damaged certificates fail closed."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def run(cmd, *, want=0, contains=None):
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    output = (p.stdout + p.stderr).strip()
    if p.returncode != want or (contains and contains not in output):
        raise SystemExit(f"Unexpected result from {cmd}\n{output}")
    return output


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--sanitize", action="store_true", help="enable undefined behavior sanitizer")
    args = cli.parse_args()
    print(run([sys.executable, "-I", "-S", "stripes.py"], contains="PASS"), flush=True)
    with TemporaryDirectory() as td:
        tmp = Path(td)
        original = ROOT / "certificate.txt"
        raw = original.read_text().split()
        models, mesh, angles, many, n, b, k = map(int, raw[:7])
        pos = 7 + 6*n + 4 + 2*b*(k+1)
        # Use only the first rectangle of the first block.
        few = ["1", str(mesh), str(angles), "1", *raw[4:pos+4]]
        if models <= 1 or many < 1 or few[-4:] == ["0", "2048", "0", "2048"]:
            raise ValueError("first rectangle must leave a gap")
        bad = {
            "empty": [],
            "truncated": few[:-1],
            "gap": few,
            "negative weight": [*few[:7], "-1", *few[8:]],
            "all weights zero": [*few[:7], *(["0"]*(pos-7)), *few[pos:]],
            "degenerate box": [*few[:pos], "0", "0", "0", "1"],
            "out of domain": [*few[:pos], "0", "2049", "0", "1"],
        }
        for binary, match, missing in [
            ("check", "PASS ", "uncovered terminal cell"),
            ("independent", "PASSED ", "gap in terminal square"),
        ]:
            target = tmp / binary
            flags = ["-O3", "-std=c++20"]
            if args.sanitize:
                flags += ["-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all"]
            run([os.environ.get("CXX", "c++"), *flags, binary+".cpp", "-o", target])
            print("Checking", binary, flush=True)
            for name, mutation in bad.items():
                f = tmp / "damaged.txt"
                f.write_text(" ".join(mutation) + "\n")
                reason = (missing if name == "gap" else
                          "FAIL " if binary == "check" else "REJECTED")
                run([target, f], want=1, contains=reason)
            print("Rejected all", len(bad), "negative controls", flush=True)
            print(run([target, original], contains=match).splitlines()[-1], flush=True)


if __name__ == "__main__":
    main()
