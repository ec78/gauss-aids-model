"""Independent (Python) verification of the B3 freeze.

Recomputes the SHA-256 of every frozen file exactly as run_b3.ps1 -Freeze
does (UTF-8 text with CR removed), compares it with FREEZE.sha256 and checks
that the manifest lists exactly the frozen set; checks seeds.csv against
the frozen seed rule (b3_seeds.py) and the hash recorded in PROTOCOL.md;
checks copy fidelity (every B3 GAUSS file that DECISION.md 6.1 makes a
byte-copy of the frozen B2 harness equals its B2 original, up to the listed
include-name substitutions only); and checks that the frozen B2 study still
verifies at its recorded freeze hash. Prints the B3 freeze hash (SHA-256 of
FREEZE.sha256, same normalization).

    python -I -B verify_b3_freeze.py   # B3_FREEZE_OK <hash> ... or B3_FREEZE_FAIL <reason>
"""

import hashlib
import os
import re
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
B2DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b2"))
sys.path.insert(0, HERE)
import b3_seeds  # noqa: E402

FROZEN = ["PROTOCOL.md", "DECISION.md", "budget.json", "budget.md", "b3_budget.py", "b3_diag.py", "test_b3.py",
          "seeds.csv", "b3_seeds.py", "b3_lib.src", "b3_includes.inc", "b3_cell.inc", "b3_head.inc",
          "b3_inve.template.e", "b3_mout.template.e", "b3_mwarp.template.e", "b3_moracle.template.e", "b3_replay.template.e",
          "run_b3.ps1", "analyze_b3.py", "test_analyze_b3.py", "test_run_b3_guards.ps1", "verify_b3_freeze.py"]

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


def fail(msg):
    print("B3_FREEZE_FAIL %s" % msg)
    return 1


def main():
    mf = os.path.join(HERE, "FREEZE.sha256")
    if not os.path.exists(mf):
        return fail("FREEZE.sha256 missing")
    listed = {}
    with open(mf, encoding="utf-8") as fh:
        for line in fh:
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line.rstrip("\r\n"))
            if not m:
                return fail("malformed manifest line %r" % line)
            listed[m.group(2)] = m.group(1)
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
    out = subprocess.run([sys.executable, "-I", "-B", "verify_b2_freeze.py"], cwd=B2DIR, capture_output=True, text=True)
    if "B2_FREEZE_OK %s" % B2_FREEZE_HASH not in out.stdout:
        return fail("frozen B2 study does not verify at %s: %s" % (B2_FREEZE_HASH[:12], out.stdout.strip()))
    print("B3_FREEZE_OK %s files=%d seeds=%d copies=%d b2_freeze=%s" % (norm_hash(mf), len(FROZEN), len(b3_seeds.seed_rows()),
                                                                     len(COPIES), B2_FREEZE_HASH[:12]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
