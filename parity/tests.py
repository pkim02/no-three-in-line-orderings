#!/usr/bin/env python3
"""Rebuild and replay the four-class certificate, including negative controls."""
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


def panels(raw, offset):
    n, b, k = map(int, raw[offset:offset+3])
    return n, offset+3+6*n+4+2*b*(k+1)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--sanitize", action="store_true", help="enable undefined behavior sanitizer")
    cli.add_argument("--data", default=ROOT / "certificate.txt", type=Path)
    args = cli.parse_args()
    with TemporaryDirectory() as td:
        tmp = Path(td)
        original = args.data.resolve()
        with original.open() as f:
            # Only the first header, pair of tables and rectangle are needed.
            raw = f.read(200000).split()
        models, mesh, angles, many, rate = map(int, raw[:5])
        n, mid = panels(raw, 5)
        n2, pos = panels(raw, mid)
        few = ["1", str(mesh), str(angles), "1", *raw[4:pos+4]]
        if (models <= 1 or many < 1 or len(few) != pos+4 or
                few[-4:] == ["0", "2048", "0", "2048"]):
            raise ValueError("first rectangle must leave a gap")

        def change(index, value):
            return [*few[:index], str(value), *few[index+1:]]

        zero = few.copy()
        zero[8:mid] = ["0"] * (mid-8)
        zero[mid+3:pos] = ["0"] * (pos-mid-3)
        bad = {
            "empty": [],
            "truncated": few[:-1],
            "gap": few,
            "first diagonal": change(8+2*n+2, 1),
            "second diagonal": change(mid+3+2*n2+2, 1),
            "coordinate mismatch": change(mid+3, 1 if few[8] == "0" else 0),
            "negative ordinate": change(mid-1, -1),
            "zero multiplier": change(4, 0),
            "unit multiplier": change(4, 100),
            "all weights zero": zero,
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
