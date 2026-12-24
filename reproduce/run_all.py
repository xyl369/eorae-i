"""Regenerate the numerical supplement and vector figures. No internet access needed."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Use the standard interpreter with assertions enabled.")


def run(name, output=None):
    proc = subprocess.run(
        [sys.executable, "-B", name + ".py"],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    )
    if output:
        (ROOT / output).write_text(proc.stdout, encoding="utf-8")
    print(f"{name}.py passed", flush=True)


def main():
    # Each calculation runs with fresh precision, PRNG state and assertion checks.
    for name in (
        "values",
        "readout",
        "refinement",
        "trees",
        "timing",
        "finite_wait",
        "verify",
        "coordinates",
        "witness_check",
    ):
        run(name, name + ".txt")
    run("angles", "angles.json")
    for name in ("certificate", "check_limits", "certify_scaling"):
        run(name, name + ".txt")
    # Keep Matplotlib's configuration and font cache outside the supplement.
    with tempfile.TemporaryDirectory() as temp:
        os.environ["MPLCONFIGDIR"] = temp
        run("figures")
        run("scaling")
    for name in ("order", "scaling", "seven", "geometry"):
        assert (
            (ROOT.parent / "figures" / (name + ".pdf")).read_bytes().startswith(b"%PDF")
        )
    print(
        "All checks passed. Numerical outputs are in reproduce/ and diagrams in figures/."
    )


if __name__ == "__main__":
    main()
