"""Write MANIFEST.json for the PR-202 D1 study: source commit, GAUSS
version, Python/numpy/scipy versions, and SHA-256 of every input the
study #includes and every file it produced.
Usage (from this directory): python -I make_manifest.py"""
import hashlib
import json
import os
import platform
import subprocess

import numpy
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

INPUTS = [
    "src/quaids.sdf", "src/quaidsutil.src", "src/quaidsiv.src", "src/quaidselas.src",
    "src/quaidsslutzky.src", "src/quaids.src", "tests/quaidsfixtures.src",
    "dev/experiments/convergence-anderson/direct_objective.src",
    "dev/experiments/convergence-anderson/pilot_lib.src",
    "dev/experiments/convergence-anderson/anderson_sweep_output.txt",
    "dev/prototypes/aids_direct_lm/quaidsdirect.src",
]
STUDY = ["README.md", "d1_includes.inc", "d1_lib.src", "d1_core.inc", "d1_run_m0.e", "d1_run_m1.e",
         "d1_a1_integrity.e", "d1_a1_check.py", "d1_analyze.py", "make_manifest.py", "RESULTS.md"]


def sha(path):
    """SHA-256 of the file's bytes with CRLF normalized to LF, so the hash
    is the same in an autocrlf (CRLF) checkout and in the repository blob."""
    with open(path, "rb") as fh:
        data = fh.read().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def gauss_version():
    with open(os.path.join(HERE, "out", "run_m1_console.txt"), encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("GAUSS"):
                return line.strip()
    return "unknown"


def main():
    base = git("merge-base", "HEAD", "origin/master")
    src_diff = git("diff", "--stat", base, "--", "src", "tests/quaidsfixtures.src")
    outs = sorted(f for f in os.listdir(os.path.join(HERE, "out")))
    man = {
        "study": "PR-202 D1 private calibration study (dev seeds 1-30 only)",
        "sourceBaseCommit": base,
        "srcChangedSinceBase": src_diff != "",
        "gaussVersion": gauss_version(),
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "scipy": scipy.__version__,
        "hashRule": "sha256 of file bytes after CRLF -> LF normalization",
        "seeds": "1-30 (both models); held-out 31-200 and reserved 3001-3050 not run",
        "inputs": {p: sha(os.path.join(ROOT, p)) for p in INPUTS},
        "study_files": {p: sha(os.path.join(HERE, p)) for p in STUDY if os.path.exists(os.path.join(HERE, p))},
        "outputs": {"out/" + p: sha(os.path.join(HERE, "out", p)) for p in outs if p != "MANIFEST.json"},
    }
    with open(os.path.join(HERE, "MANIFEST.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(man, fh, indent=1)
        fh.write("\n")
    print(f"MANIFEST.json: {len(man['inputs'])} inputs, {len(man['study_files'])} study files, "
          f"{len(man['outputs'])} outputs; base {base}; src changed: {man['srcChangedSinceBase']}")


if __name__ == "__main__":
    main()
