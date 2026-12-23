"""PR-202 D5 manifests (protocol dev/PR202_STABILITY_D2_PROTOCOL.md section 8.2
item 2, and design section 7.5).

  python -I make_manifest.py --prerun          write PRERUN_MANIFEST.json (before step 4)
  python -I make_manifest.py --verify-prerun   exit 0 and "PRERUN OK" iff every listed hash matches
  python -I make_manifest.py --final           write MANIFEST.json (after the run): source commit,
                                               GAUSS version, SHA-256 of every input and output

Hash rule as the D2 freeze manifest: SHA-256 of the file's bytes with CRLF
normalized to LF (= the git blob in an autocrlf checkout). Paths are
repository-relative. No timestamp is written.
"""
import hashlib
import json
import os
import platform
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
D = "dev/experiments/pr202_stability_d5/"

IMPLEMENTATION = ["src/quaidsstability.src", "src/quaids.sdf"]
SHIPPED_INCLUDED = ["src/quaidsutil.src", "src/quaidsiv.src", "src/quaidselas.src", "src/quaidsslutzky.src",
                    "src/quaids.src", "tests/quaidsfixtures.src",
                    "tests/fixtures/published/blanciforti86_food32.csv"]
FROZEN_INCLUDED = ["dev/experiments/convergence-anderson/direct_objective.src",
                   "dev/experiments/convergence-anderson/pilot_lib.src",
                   "dev/experiments/convergence-anderson/anderson_sweep_output.txt",
                   "dev/prototypes/aids_direct_lm/quaidsdirect.src",
                   "dev/experiments/pr202_stability_d1/d1_lib.src"]
HARNESS = [D + f for f in ("README.md", "columns.txt", "d5_includes.inc", "d5_seed.template.e", "run_d5.ps1",
                           "d5_a1_integrity.e", "d5_a1_check.py", "d5_equiv_check.py", "d5_interim.py",
                           "d5_g6.e", "make_manifest.py")]
ANALYSIS = [D + f for f in ("d5_lib.py", "d5_analyze.py")]
ANALYSIS_TESTS = [D + "test_d5_analyze.py"]
D2_MANIFEST = ["dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json",
               "dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.sha256"]


def sha(rel):
    with open(os.path.join(ROOT, rel), "rb") as fh:
        return hashlib.sha256(fh.read().replace(b"\r\n", b"\n")).hexdigest()


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def gauss_version():
    p = subprocess.run([r"C:\gauss26\tgauss.exe", "-v"], capture_output=True, text=True,
                       stdin=subprocess.DEVNULL, timeout=60)
    for line in (p.stdout + p.stderr).splitlines():
        if line.startswith("GAUSS"):
            return line.strip()
    return "unknown"


def groups_prerun():
    return {"implementation": IMPLEMENTATION, "shipped_included": SHIPPED_INCLUDED,
            "frozen_included": FROZEN_INCLUDED, "harness": HARNESS, "analysis": ANALYSIS,
            "analysis_tests": ANALYSIS_TESTS, "d2_freeze_manifest": D2_MANIFEST}


def versions():
    import scipy
    return {"gauss": gauss_version(), "python": platform.python_version(), "scipy": scipy.__version__}


def write_prerun():
    path = os.path.join(HERE, "PRERUN_MANIFEST.json")
    if os.path.exists(path):
        sys.exit("PRERUN_MANIFEST.json exists -- it is written once. STOP.")
    groups = groups_prerun()
    with open(os.path.join(ROOT, D2_MANIFEST[1])) as fh:
        d2digest = fh.read().split()[0]
    man = {
        "stage": "PR-202 D5 pre-run manifest (protocol section 8.2 item 2)",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "git_head": git("rev-parse", "HEAD"),
        "git_head_note": "commit the pre-run files were written on; the manifest itself is committed next",
        "d2_freeze_manifest_digest": d2digest,
        "d2_freeze_commit": "229e10b (D2 freeze); manifest re-issued in D4 (src/quaids.sdf hash only, owner-approved)",
        "versions": versions(),
        "groups": groups,
        "files": {f: sha(f) for g in groups.values() for f in g},
    }
    with open(path, "w", newline="\n") as fh:
        json.dump(man, fh, indent=1)
        fh.write("\n")
    print(f"wrote PRERUN_MANIFEST.json ({len(man['files'])} files)")


def verify_prerun():
    with open(os.path.join(HERE, "PRERUN_MANIFEST.json")) as fh:
        man = json.load(fh)
    bad = [f for f, h in man["files"].items() if sha(f) != h]
    for f in bad:
        print("CHANGED:", f)
    if bad:
        print("PRERUN FAILED")
        return 1
    print(f"PRERUN OK ({len(man['files'])} files)")
    return 0


def write_final():
    path = os.path.join(HERE, "MANIFEST.json")
    outs = []
    for dirpath, _, files in os.walk(os.path.join(HERE, "out")):
        for f in files:
            outs.append(os.path.relpath(os.path.join(dirpath, f), ROOT).replace("\\", "/"))
    outs.sort()
    groups = groups_prerun()
    groups["results"] = [D + "RESULTS.md", D + "PRERUN_MANIFEST.json"]
    groups["outputs"] = outs
    man = {
        "stage": "PR-202 D5 held-out evaluation: final manifest (design section 7.5 versioned artifact)",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "source_commit": git("rev-parse", "HEAD"),
        "source_commit_note": "HEAD when this manifest was written; src/ is byte-identical to origin/master e9dea8f",
        "src_diff_vs_e9dea8f": git("diff", "--stat", "e9dea8f", "--", "src"),
        "versions": versions(),
        "groups": groups,
        "files": {f: sha(f) for g in groups.values() for f in g},
    }
    with open(path, "w", newline="\n") as fh:
        json.dump(man, fh, indent=1)
        fh.write("\n")
    with open(path, "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    with open(os.path.join(HERE, "MANIFEST.sha256"), "w", newline="\n") as fh:
        fh.write(f"{digest}  MANIFEST.json\n")
    print(f"wrote MANIFEST.json ({len(man['files'])} files), sha256 {digest}")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else ""
    if arg == "--prerun":
        write_prerun()
    elif arg == "--verify-prerun":
        sys.exit(verify_prerun())
    elif arg == "--final":
        write_final()
    else:
        sys.exit(__doc__)
