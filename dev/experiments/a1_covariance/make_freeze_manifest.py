"""make_freeze_manifest.py -- A1 freeze manifest (protocol
dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md draft v2.1, section 14). P3 freeze-time
item. Modelled on dev/experiments/pr202_stability_d2/make_freeze_manifest.py.

  python -I make_freeze_manifest.py --write    write FREEZE_MANIFEST.json + FREEZE_MANIFEST.sha256
                                               (once; refuses to overwrite)
  python -I make_freeze_manifest.py --verify   exit 0 and print MANIFEST OK iff the sidecar
                                               digest and every file hash match and the
                                               listed files are exactly the covered list
  python -I make_freeze_manifest.py --list     print the covered files (no hashing, no writing)

Conventions (PR-202 D2 / symmetry): repository-relative paths; SHA-256 of
each file's bytes with CRLF normalized to LF (= the git blob in an autocrlf
checkout); no timestamp; versions and git HEAD recorded (informational,
not compared by --verify). --write additionally requires every covered file
to be tracked by git and unmodified against HEAD (the hash is then the
committed blob's), and records the symmetry manifest's sidecar digest
explicitly (protocol 10.1 step 2 verifies against it).

Covered (section 14): the protocol and the design document; the estimator
(quaidsdirect.src, quaidsdirectsym.src, quaidsdirectmvp.src,
quaidsdirectmvp_test.e, the symmetry freeze manifest and its sidecar); the
designs at #21's merge commit (tests/quaidsdgp.src, tests/quaids_dgp_test.e,
dev/DGP_CATALOGUE.md, dev/dgp_catalogue_calibrate.e); the shipped files the
estimator includes plus src/quaidsrobust.src (the H1 reference); the
Blanciforti86 CSV (P2's cross-check data); and the P3 freeze-time items
(seeds.csv, a1_seeds.py, its --check unit test test_a1_seeds.py, and this
script; all in dev/experiments/a1_covariance/, self-contained).
"""
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
MANIFEST_NAME = "FREEZE_MANIFEST.json"
SIDECAR_NAME = "FREEZE_MANIFEST.sha256"

LM = "dev/prototypes/aids_direct_lm"
P3 = "dev/experiments/a1_covariance"
SYM_SIDECAR = f"{LM}/symmetry/SYM_FREEZE_MANIFEST.sha256"

GROUPS = {
    "protocol": ["dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md", "dev/AIDS_DIRECT_LM_DESIGN.md"],
    "estimator": [f"{LM}/quaidsdirect.src", f"{LM}/quaidsdirectsym.src", f"{LM}/quaidsdirectmvp.src",
                  f"{LM}/quaidsdirectmvp_test.e", f"{LM}/symmetry/SYM_FREEZE_MANIFEST.json", SYM_SIDECAR],
    "designs": ["tests/quaidsdgp.src", "tests/quaids_dgp_test.e", "dev/DGP_CATALOGUE.md",
                "dev/dgp_catalogue_calibrate.e"],
    "shipped_included": ["src/quaids.sdf", "src/quaidsutil.src", "src/quaidsiv.src", "src/quaidselas.src",
                         "src/quaidsslutzky.src", "src/quaids.src", "src/quaidsrobust.src"],
    "p2_crosscheck_data": ["tests/fixtures/published/blanciforti86_food32.csv"],
    "p3_freeze_time": [f"{P3}/seeds.csv", f"{P3}/a1_seeds.py", f"{P3}/test_a1_seeds.py",
                       f"{P3}/make_freeze_manifest.py"],
}

FROZEN_FACTS = {
    "estimator_entry": "_quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl), aCtl.linear = 1, aCtl.homogenous = 1",
    "catalogue_commit": "55dd33e (PR #21 squash merge; head 3b2d4c3)",
    "designs_k": {"1": "D01", "2": "D06", "3": "D01 spec, field 2 (T) = 250", "4": "D10", "5": "D15", "6": "D16",
                  "7": "D21", "8": "D22 (binding: cluster form)", "9": "D11 (stress)", "10": "D17 (descriptive)"},
    "R": {"k1-9": 1000, "k10": 500},
    "seed_rule": "base + 10000*k + r; dev 90.0e6/90.5e6, conf 91e6/92e6/93e6, rev 94e6/95e6/96e6",
    "gates": {"C1": "sum covered in [930K, 970K] (S: K=35, E: K=55)", "C2": "covered in [900, 990]",
              "C3": "unavailable <= 20 of 1000", "inclusive": True},
    "z": 1.959964,
    "per_fit_wall_limit_s": 1800,
}


def sha256_file(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read().replace(b"\r\n", b"\n")).hexdigest()


def git(root, *args):
    p = subprocess.run(["git", "-C", root, *args], capture_output=True, text=True)
    return p.returncode, p.stdout.strip()


def covered(groups=None):
    groups = groups or GROUPS
    return sorted({f for g in groups.values() for f in g})


def build(root=ROOT, groups=None, require_git=True):
    groups = groups or GROUPS
    files, missing, dirty = {}, [], []
    for rel in covered(groups):
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            missing.append(rel)
            continue
        if require_git:
            rc, _ = git(root, "ls-files", "--error-unmatch", rel)
            rc2, _ = git(root, "diff", "--quiet", "HEAD", "--", rel)
            if rc != 0 or rc2 != 0:
                dirty.append(rel)
        files[rel] = sha256_file(p)
    if missing or dirty:
        raise SystemExit("cannot write the freeze manifest:\n"
                         + "".join(f"  missing: {m}\n" for m in missing)
                         + "".join(f"  untracked or modified against HEAD: {d}\n" for d in dirty))
    sym = None
    sp = os.path.join(root, SYM_SIDECAR)
    if os.path.exists(sp):
        with open(sp, encoding="utf-8") as fh:
            sym = fh.read().split()[0]
    head = git(root, "rev-parse", "HEAD")[1] if require_git else "n/a"
    try:
        import numpy
        npv = numpy.__version__
    except ImportError:  # pragma: no cover
        npv = "not installed"
    return {
        "stage": "A1 freeze manifest (protocol section 14)",
        "protocol": "dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "git_head": head,
        "git_head_note": "informational; --verify compares file hashes and the sidecar only",
        "versions": {"python": platform.python_version(), "numpy": npv},
        "sym_freeze_manifest_digest": sym,
        "frozen_facts": FROZEN_FACTS,
        "groups": {g: sorted(v) for g, v in sorted(groups.items())},
        "files": files,
    }


def dump(man):
    return (json.dumps(man, indent=1) + "\n").encode("utf-8")


def write(here=HERE, root=ROOT, groups=None, require_git=True):
    mp, sp = os.path.join(here, MANIFEST_NAME), os.path.join(here, SIDECAR_NAME)
    if os.path.exists(mp) or os.path.exists(sp):
        raise SystemExit(f"{MANIFEST_NAME} exists -- the freeze manifest is written once "
                         "(a re-issue follows protocol section 14). STOP.")
    data = dump(build(root, groups, require_git))
    with open(mp, "wb") as fh:
        fh.write(data)
    with open(sp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{hashlib.sha256(data).hexdigest()}  {MANIFEST_NAME}\n")
    return len(json.loads(data)["files"])


def verify(here=HERE, root=ROOT, groups=None):
    """Returns a list of problems (empty = MANIFEST OK)."""
    mp, sp = os.path.join(here, MANIFEST_NAME), os.path.join(here, SIDECAR_NAME)
    if not os.path.exists(mp) or not os.path.exists(sp):
        return [f"{MANIFEST_NAME} or its sidecar is missing (not frozen yet)"]
    bad = []
    with open(sp, encoding="utf-8") as fh:
        want = fh.read().split()[0]
    if sha256_file(mp) != want:
        bad.append(f"{MANIFEST_NAME} (sidecar digest)")
    with open(mp, encoding="utf-8") as fh:
        man = json.load(fh)
    want_files = set(covered(groups))
    listed = set(man["files"])
    bad += [f"{f} (covered but not listed)" for f in sorted(want_files - listed)]
    bad += [f"{f} (listed but not covered)" for f in sorted(listed - want_files)]
    for rel, h in man["files"].items():
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            bad.append(f"{rel} (missing)")
        elif sha256_file(p) != h:
            bad.append(rel)
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--verify", action="store_true")
    g.add_argument("--list", action="store_true")
    a = ap.parse_args()
    if a.list:
        for f in covered():
            print(f)
        return 0
    if a.write:
        n = write()
        print(f"{MANIFEST_NAME} written: {n} files")
        return 0
    bad = verify()
    if bad:
        print("MANIFEST MISMATCH:\n  " + "\n  ".join(bad))
        return 1
    with open(os.path.join(HERE, MANIFEST_NAME), encoding="utf-8") as fh:
        print(f"MANIFEST OK ({len(json.load(fh)['files'])} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
