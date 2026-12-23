"""Independent (Python) verification of the B3 protocol v2 freeze.

Everything the v1 verifier checked, against this directory: the SHA-256 of
every frozen file exactly as run_b3.ps1 -Freeze computes it (UTF-8 text
with CR removed) equals FREEZE.sha256 and the manifest lists exactly the
frozen set; seeds.csv equals the frozen seed rule (b3_seeds.py) and the hash
recorded in PROTOCOL.md; the B3 GAUSS files are byte-copies of the frozen B2
harness (up to the listed include renames); the frozen B2 study verifies.

Amendment A1 additions: the stopped v1 study stays independently
verifiable and untouched (its own verify_b3_freeze.py prints B3_FREEZE_OK
at the v1 freeze hash, and every git-tracked file under
../tvp_boundary_inference_b3/ -- protocol, freeze, authorization, results,
STOP and run state -- equals V1_EVIDENCE.sha256, with exactly that file
set); every harness file A1 does not amend is identical to its v1 original;
and, until the v2 driver starts a session, the fresh v2 results namespace
holds nothing but its README (and the driver's first-preflight files). Prints the
v2 freeze hash (SHA-256 of FREEZE.sha256, same normalization).

    python -I -B verify_b3_freeze.py   # B3V2_FREEZE_OK <hash> ... or B3V2_FREEZE_FAIL <reason>
"""

import hashlib
import json
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
B2DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b2"))
V1DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b3"))
sys.path.insert(0, HERE)
import b3_seeds  # noqa: E402

FROZEN = ["PROTOCOL.md", "V1_EVIDENCE.sha256", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
          "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc",
          "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
          "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py"]
# A1 amends exactly these files; every other harness file must equal its v1 original.
AMENDED = {"PROTOCOL.md", "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py"}
SAME_AS_V1 = sorted(set(FROZEN) - AMENDED - {"V1_EVIDENCE.sha256"}) + [
    ".gitignore", "diag/d1_reproduction.csv", "diag/d2_law.csv", "diag/d3_uncertainty.csv", "diag/d4_nuisance.csv",
    "diag/diag_summary.json"]
V1_FREEZE_HASH = "b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26"
V1_REL = "dev/experiments/tvp_boundary_inference_b3/"
# The fresh namespace: its README, plus what run_b3.ps1 creates before this check in a first preflight.
RESULTS_ALLOWED = {"README.md", "preflight.csv", "run_log.txt", "logs", "gen", "work", "geq"}

B2_FREEZE_HASH = "0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe"
INC = [("#include b2_includes.inc", "#include b3_includes.inc"), ("#include b2_head.inc", "#include b3_head.inc")]
COPIES = {
    "b3_lib.src": ("b2_lib.src", []),
    "b3_cell.inc": ("b2_cell.inc", []),
    "b3_head.inc": ("b2_head.inc", []),
    "b3_includes.inc": ("b2_includes.inc", [("#include b2_lib.src", "#include b3_lib.src")]),
    "b3_mout.template.e": ("b2_mout.template.e", INC),
    "b3_mwarp.template.e": ("b2_mwarp.template.e", INC),
}


def norm_text(path):
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8-sig").replace("\r", "")


def norm_hash(path):
    return hashlib.sha256(norm_text(path).encode("utf-8")).hexdigest()


def read_manifest(path):
    listed = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line.rstrip("\r\n"))
            if not m:
                raise ValueError("malformed manifest line %r in %s" % (line, os.path.basename(path)))
            listed[m.group(2)] = m.group(1)
    return listed


def v1_tracked():
    """Git-tracked files of the v1 directory, relative to it."""
    out = subprocess.run(["git", "ls-files", "-z", "--", "."], cwd=V1DIR, capture_output=True)
    if out.returncode != 0:
        raise ValueError("git ls-files failed in the v1 directory")
    return sorted(p for p in out.stdout.decode("utf-8").split("\0") if p)


def fail(msg):
    print("B3V2_FREEZE_FAIL %s" % msg)
    return 1


def main():
    mf = os.path.join(HERE, "FREEZE.sha256")
    if not os.path.exists(mf):
        return fail("FREEZE.sha256 missing")
    try:
        listed = read_manifest(mf)
        v1ev = read_manifest(os.path.join(HERE, "V1_EVIDENCE.sha256"))
        tracked = v1_tracked()
    except (ValueError, OSError) as e:
        return fail(str(e))
    if sorted(listed) != sorted(FROZEN):
        return fail("manifest differs from the frozen set: %s" % sorted(set(listed) ^ set(FROZEN)))
    for f in FROZEN:
        h = norm_hash(os.path.join(HERE, f))
        if h != listed[f]:
            return fail("%s hash %s != manifest %s" % (f, h, listed[f]))
    if norm_text(os.path.join(HERE, "seeds.csv")) != b3_seeds.text():
        return fail("seeds.csv differs from the frozen seed rule (b3_seeds.py)")
    proto = norm_text(os.path.join(HERE, "PROTOCOL.md"))
    m = re.search(r"`seeds\.csv` SHA-256 `([0-9a-f]{64})`", proto)
    if not m or m.group(1) != norm_hash(os.path.join(HERE, "seeds.csv")):
        return fail("PROTOCOL.md does not record the current seeds.csv hash")
    for b3f, (b2f, subs) in COPIES.items():
        want = norm_text(os.path.join(B2DIR, b2f))
        for a, b in subs:
            if want.count(a) != 1:
                return fail("%s: substitution source %r occurs %d times" % (b2f, a, want.count(a)))
            want = want.replace(a, b)
        if norm_text(os.path.join(HERE, b3f)) != want:
            return fail("%s is not the byte-copy of frozen B2 %s (up to the documented include renames)" % (b3f, b2f))
    # A1: unamended files equal v1; v1 itself untouched and verifying.
    for f in SAME_AS_V1:
        if norm_hash(os.path.join(HERE, f)) != norm_hash(os.path.join(V1DIR, f)):
            return fail("%s differs from its v1 original (A1 does not amend it)" % f)
    if tracked != sorted(v1ev):
        return fail("v1 tracked file set differs from V1_EVIDENCE.sha256: %s" % sorted(set(tracked) ^ set(v1ev))[:5])
    for f in tracked:
        if norm_hash(os.path.join(V1DIR, f)) != v1ev[f]:
            return fail("v1 evidence file %s changed" % f)
    if norm_hash(os.path.join(V1DIR, "FREEZE.sha256")) != V1_FREEZE_HASH:
        return fail("v1 FREEZE.sha256 is not at the v1 freeze hash %s" % V1_FREEZE_HASH[:12])
    out = subprocess.run([sys.executable, "-I", "-B", "verify_b3_freeze.py"], cwd=V1DIR, capture_output=True, text=True)
    if "B3_FREEZE_OK %s" % V1_FREEZE_HASH not in out.stdout:
        return fail("stopped v1 study does not verify at %s: %s" % (V1_FREEZE_HASH[:12], out.stdout.strip()))
    if "b2_freeze=%s" % B2_FREEZE_HASH[:12] not in out.stdout:
        return fail("frozen B2 study does not verify at %s (via v1): %s" % (B2_FREEZE_HASH[:12], out.stdout.strip()))
    try:
        with open(os.path.join(V1DIR, "results", "run_state.json"), encoding="utf-8-sig") as fh:
            v1state = json.load(fh)
    except (OSError, ValueError) as e:
        return fail("v1 run_state.json unreadable: %s" % e)
    if v1state.get("stopped") is not True or not os.path.exists(os.path.join(V1DIR, "results", "STOP.txt")):
        return fail("v1 is no longer recorded as stopped (run_state.json / STOP.txt)")
    # Fresh namespace: until the v2 driver has started a session (run_state.json), results/ holds only its README (and first-preflight files).
    rd = os.path.join(HERE, "results")
    if not os.path.isdir(rd):
        return fail("results/ (the v2 namespace) is missing")
    if not os.path.exists(os.path.join(rd, "run_state.json")):
        extra = sorted(set(os.listdir(rd)) - RESULTS_ALLOWED)
        if extra:
            return fail("results/ is not the fresh v2 namespace before any v2 session: %s" % extra[:5])
    print("B3V2_FREEZE_OK %s files=%d seeds=%d copies=%d same_as_v1=%d v1_evidence=%d v1_freeze=%s b2_freeze=%s"
          % (norm_hash(mf), len(FROZEN), len(b3_seeds.seed_rows()), len(COPIES), len(SAME_AS_V1), len(v1ev),
             V1_FREEZE_HASH[:12], B2_FREEZE_HASH[:12]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
