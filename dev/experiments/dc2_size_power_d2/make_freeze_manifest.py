"""make_freeze_manifest.py -- D-C2.2 freeze manifest (SHA-256 of the frozen
endogeneity-test size/power protocol and every file it depends on).

EXPERIMENT ONLY. See dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md section 13.

  python -I make_freeze_manifest.py --write    # (re)write FREEZE_MANIFEST.json + .sha256
  python -I make_freeze_manifest.py --verify   # exit 0 and print MANIFEST OK if every hash matches

Hash rule (as dev/experiments/pr202_stability_d2/make_freeze_manifest.py):
SHA-256 of each file's bytes with CRLF normalized to LF, so the hashed
content equals the git blob content in an autocrlf (CRLF) checkout (the
digest is not a git blob id). Repository-relative paths, no timestamp.
FREEZE_MANIFEST.sha256 holds the digest of the manifest file (same rule).
--verify checks every file hash, the sidecar digest, and that every file
under src/ is in the manifest (protocol section 13.2 hashes the whole
src/ tree); the recorded git HEAD is informational and is not compared.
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
PUB = "tests/fixtures/published"


def src_tree():
    out = []
    for dirpath, _dirs, names in os.walk(os.path.join(ROOT, "src")):
        for nm in names:
            rel = os.path.relpath(os.path.join(dirpath, nm), ROOT).replace(os.sep, "/")
            out.append(rel)
    return sorted(out)


def groups():
    return {
        "protocol": ["dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md",
                     "dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md",
                     "dev/DGP_CATALOGUE.md"],
        "dgp": ["tests/quaidsdgp.src", "tests/quaids_dgp_test.e"],
        "src_tree": src_tree(),
        "tests_relied_on": ["tests/quaidsfixtures.src",
                            "tests/quaids_endogeneity_test.e",
                            "tests/quaids_exogenous_test.e",
                            "tests/quaids_weakiv_test.e",
                            "tests/quaids_exogenous_published_test.e"],
        "v3_reference": [f"{PUB}/python_exogenous_reference_check.py",
                         f"{PUB}/python_exogenous_reference_output.txt",
                         f"{PUB}/blanciforti86_food32.csv",
                         f"{PUB}/weakiv_synth_L3.csv"],
        "manifest_tool": ["dev/experiments/dc2_size_power_d2/make_freeze_manifest.py"],
    }


def sha256(path):
    with open(path, "rb") as fh:
        data = fh.read().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip()
    except Exception as e:  # pragma: no cover
        return f"unavailable ({e})"


def build():
    files, grp = {}, {}
    for g, paths in sorted(groups().items()):
        grp[g] = sorted(paths)
        for rel in paths:
            p = os.path.join(ROOT, rel)
            if not os.path.exists(p):
                sys.exit(f"missing frozen file: {rel}")
            files[rel] = sha256(p)
    return {
        "protocol": "DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1 (dev/)",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (content = git blob content; not a blob id)",
        "repo_root_rel": ROOT_REL,
        "git_head": run(["git", "-C", ROOT, "rev-parse", "HEAD"]),
        "versions": {"gauss": "GAUSS 26.1.4 (timing probe and quaids_dgp_test.e)",
                     "python": platform.python_version(),
                     "r": "R 4.5.0 (reference generation only)"},
        "frozen_constants": {
            "models": {"LA-AIDS": "linear=1 maxiter=1", "iterated AIDS": "linear=1 maxiter=100",
                       "QUAIDS": "linear=0 maxiter=100", "common": "homogenous=1 relax=1 err=1e-4 unweighted L=1"},
            "designs": {"AIDS": "D01 edits (= D06, D10-D14)", "QUAIDS": "D02 edits",
                        "edited_fields": "2 T, 6 piz, 8 rhoScale (0 in size cells), 26 rhoMult (power cells)"},
            "T": {"gated": [250, 1000, 3000], "descriptive": [100]},
            "mu2": {"S": "9T (piz 0.3)", "M": 100, "W": 10, "V": 2, "gated": ["S", "M"]},
            "rhoMult_grid": [0.025, 0.05, 0.1, 0.2, 1],
            "R": {"size": 2000, "power": 1000, "power_fallback": 500},
            "cells": {"size": "101-136", "small_T": "141-143", "power": "201-380"},
            "variants": {"V1": "binding", "V2": "binding", "V3": "reported (option b)", "V4": "out of scope v1"},
            "band": "CP 95% interval overlaps [0.03, 0.07] at nominal 0.05; reject iff p < a",
            "availability_max": 0.05,
            "runtime_cap_hours": 6,
        },
        "seed_blocks": {"rule": "B + 10000*c + r", "P": "B=30e6, 31,010,001-33,801,000",
                        "X_revision": "B=40e6, reserved", "R_robust_v2": "B=50e6, reserved",
                        "determinism": "r=1 and r=R of cells 101, 136, 143, 201, 380"},
        "groups": grp,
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
    for rel in src_tree():
        if rel not in man["files"]:
            bad.append(f"{rel} (new file under src/, not in manifest)")
    if bad:
        print("MANIFEST MISMATCH:\n  " + "\n  ".join(bad))
        sys.exit(1)
    print(f"MANIFEST OK ({len(man['files'])} files)")


if __name__ == "__main__":
    main()
