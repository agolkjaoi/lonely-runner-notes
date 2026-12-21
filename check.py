"""Run the finite checks in isolated processes with Python assertions enabled."""

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SUITE = (
    ("endpoint_81.py",),
    ("endpoint_84.py",),
    ("endpoint_210.py",),
    ("free_bands.py",),
    ("single_grid.py",),
    ("height_13_4.py",),
    ("scale_separation.py",),
    ("endpoint.py",),
    ("triples.py",),
    ("dilations.py",),
    ("outliers.py", "--check"),
    ("resonance.py", "--check"),
    ("resonance.py", "--survey"),
    ("prefix.py", "--check"),
    ("supplement.py",),
)


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Python 3.10 or newer is required.")
    for script, *args in SUITE:
        print(f"\n>>> checks/{script} {' '.join(args)}".rstrip(), flush=True)
        # -E ignores PYTHONOPTIMIZE, which would otherwise disable assert.
        subprocess.run([sys.executable, "-E", "-B", f"checks/{script}", *args],
                       cwd=ROOT, check=True)
    print(f"\nAll {len(SUITE)} finite checks completed.")


if __name__ == "__main__":
    main()
