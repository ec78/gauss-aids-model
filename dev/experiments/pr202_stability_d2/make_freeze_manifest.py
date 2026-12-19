"""make_freeze_manifest.py -- PR-202 D2 freeze manifest (SHA-256 of the
frozen protocol and every file it depends on).

EXPERIMENT ONLY. See dev/PR202_STABILITY_D2_PROTOCOL.md section 11.

  python -I make_freeze_manifest.py --write    # (re)write FREEZE_MANIFEST.json + .sha256
  python -I make_freeze_manifest.py --verify   # exit 0 and print MANIFEST OK if every hash matches

Hash rule: SHA-256 of each file's bytes with CRLF normalized to LF, so the
hash equals the git blob's in an autocrlf (CRLF) checkout. The manifest has
no timestamp. FREEZE_MANIFEST.sha256 holds the digest of the manifest file
(same rule). --verify checks every file hash and the sidecar digest; the
recorded git HEAD is informational and is not compared.
"""
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT_REL = "../../.."
ROOT = os.path.normpath(os.path.join(HERE, ROOT_REL))
MANIFEST = os.path.join(HERE, "FREEZE_MANIFEST.json")
SIDECAR = os.path.join(HERE, "FREEZE_MANIFEST.sha256")

D1 = "dev/experiments/pr202_stability_d1"
CA = "dev/experiments/convergence-anderson"
LM = "dev/prototypes/aids_direct_lm"

GROUPS = {
    "protocol": ["dev/PR202_STABILITY_D2_PROTOCOL.md", "dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md"],
    "d1_evidence": [f"{D1}/RESULTS.md", f"{D1}/README.md", f"{D1}/MANIFEST.json",
                    f"{D1}/out/columns.txt", f"{D1}/out/seeds_m0.csv", f"{D1}/out/seeds_m1.csv",
                    f"{D1}/out/arms_m0.csv", f"{D1}/out/arms_m1.csv", f"{D1}/out/probe_m0.csv",
                    f"{D1}/out/probe_m1.csv", f"{D1}/out/d1_summary.json", f"{D1}/out/d1_tables.md",
                    f"{D1}/out/a1_check.txt"],
    "frozen_definitions": [f"{D1}/d1_lib.src", f"{D1}/d1_core.inc", f"{D1}/d1_includes.inc",
                           f"{D1}/d1_analyze.py", f"{CA}/direct_objective.src", f"{CA}/pilot_lib.src",
                           f"{CA}/anderson_sweep_output.txt", f"{LM}/quaidsdirect.src",
                           f"{LM}/symmetry/SYM_FREEZE_MANIFEST.json"],
    "shipped_unchanged": ["src/quaids.sdf", "src/quaidsutil.src", "src/quaidsiv.src", "src/quaidselas.src",
                          "src/quaidsslutzky.src", "src/quaids.src", "tests/quaidsfixtures.src"],
    "g6_data": ["tests/fixtures/published/blanciforti86_food32.csv"],
    "manifest_tool": ["dev/experiments/pr202_stability_d2/make_freeze_manifest.py"],
}


def sha256(path):
    with open(path, "rb") as fh:
        data = fh.read().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def git_head():
    try:
        return subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception as e:  # pragma: no cover
        return f"unavailable ({e})"


def gauss_version():
    path = os.path.join(ROOT, D1, "out", "run_m1_console.txt")
    if os.path.exists(path):
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("GAUSS"):
                    return line.strip()
    return "unknown"


def build():
    files, groups = {}, {}
    for g, paths in sorted(GROUPS.items()):
        groups[g] = sorted(paths)
        for rel in paths:
            p = os.path.join(ROOT, rel)
            if not os.path.exists(p):
                sys.exit(f"missing frozen file: {rel}")
            files[rel] = sha256(p)
    return {
        "protocol": "PR202_STABILITY_D2_PROTOCOL.md v1 (dev/)",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "repo_root_rel": ROOT_REL,
        "git_head": git_head(),
        "versions": {"gauss_d1": gauss_version(), "python": platform.python_version()},
        "frozen_constants": {"critTol": 0.12, "coefTol": 0.05, "shareTol": 1e-3, "minValid": 2,
                             "restartArms": 8, "startSeed": 20261009,
                             "probe": {"AIDS": "L16 (_quaidsDirectFit)", "QUAIDS": "L16 cold LM, no C16"}},
        "seed_sets": {"dev": "1-30", "H1": "31-200", "H2": "6001-6200", "revision": "6201-6400",
                      "determinism": [31, 115, 200, 6001, 6100, 6200]},
        "groups": groups,
        "files": dict(sorted(files.items())),
    }


def dump(man):
    return (json.dumps(man, indent=1, sort_keys=False) + "\n").encode("utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args()
    if a.write == a.verify:
        sys.exit("use exactly one of --write / --verify")
    if a.write:
        data = dump(build())
        with open(MANIFEST, "wb") as fh:
            fh.write(data)
        with open(SIDECAR, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(f"{hashlib.sha256(data).hexdigest()}  FREEZE_MANIFEST.json\n")
        print(f"FREEZE_MANIFEST.json written: {len(json.loads(data)['files'])} files")
        return
    with open(MANIFEST, encoding="utf-8") as fh:
        man = json.load(fh)
    bad = []
    with open(SIDECAR, encoding="utf-8") as fh:
        want = fh.read().split()[0]
    if sha256(MANIFEST) != want:
        bad.append("FREEZE_MANIFEST.json (sidecar digest)")
    for rel, h in man["files"].items():
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p):
            bad.append(f"{rel} (missing)")
        elif sha256(p) != h:
            bad.append(rel)
    if bad:
        print("MANIFEST MISMATCH:\n  " + "\n  ".join(bad))
        sys.exit(1)
    print(f"MANIFEST OK ({len(man['files'])} files)")


if __name__ == "__main__":
    main()
