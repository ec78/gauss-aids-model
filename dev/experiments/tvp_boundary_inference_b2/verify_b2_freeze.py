"""Independent (Python) verification of the B2 freeze and seed manifest.

Recomputes the SHA-256 of every frozen file exactly as run_b2.ps1 -Freeze
does (UTF-8 text with CR removed), compares it with FREEZE.sha256, checks
that the manifest lists exactly the frozen set, regenerates the plan-B seed
table from the frozen seed rule (b2_budget.seed_table) and compares it with
seeds.csv row by row, checks the seed-table hashes recorded in PROTOCOL.md,
and prints the freeze hash (SHA-256 of FREEZE.sha256, same normalization).

    python -I verify_b2_freeze.py      # prints B2_FREEZE_OK <hash> or B2_FREEZE_FAIL <reason>
"""

import csv
import hashlib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b2_budget as bb  # noqa: E402

FROZEN = ["PROTOCOL.md", "DESIGN.md", "seeds.csv", "seeds_smoke.csv", "b2_budget.py", "test_b2_budget.py",
          "b2_lib.src", "b2_includes.inc", "b2_cell.inc", "b2_kcell.inc", "b2_head.inc", "b2_gates.e",
          "b2_inve.template.e", "b2_gout.template.e", "b2_mout.template.e", "b2_mwarp.template.e", "b2_crn.template.e",
          "b2_replay.template.e", "b2_kobs.template.e", "b2_karm.template.e", "b2_ksim.template.e",
          "run_b2.ps1", "analyze_b2.py", "test_analyze_b2.py", "test_run_b2_guards.ps1", "verify_b2_freeze.py"]


def norm_hash(path):
    with open(path, "rb") as fh:
        txt = fh.read().decode("utf-8-sig")   # .NET ReadAllText drops a UTF-8 BOM too
    return hashlib.sha256(txt.replace("\r", "").encode("utf-8")).hexdigest()


def fail(msg):
    print("B2_FREEZE_FAIL %s" % msg)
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
        return fail("manifest lists %s, frozen set is %s" % (sorted(set(listed) ^ set(FROZEN)), "the documented 26 files"))
    for f in FROZEN:
        h = norm_hash(os.path.join(HERE, f))
        if h != listed[f]:
            return fail("%s hash %s != manifest %s" % (f, h, listed[f]))
    want = bb.seed_table(bb.PLANS["B"])
    with open(os.path.join(HERE, "seeds.csv"), newline="", encoding="utf-8") as fh:
        got = list(csv.DictReader(fh))
    if len(got) != len(want) or any({k: str(v) for k, v in w.items()} != g for w, g in zip(want, got)):
        return fail("seeds.csv differs from b2_budget.seed_table(PLANS['B'])")
    with open(os.path.join(HERE, "PROTOCOL.md"), encoding="utf-8") as fh:
        proto = fh.read()
    for f in ("seeds.csv", "seeds_smoke.csv"):
        m = re.search(r"`%s` SHA-256 `([0-9a-f]{64})`" % re.escape(f), proto)
        if not m or m.group(1) != norm_hash(os.path.join(HERE, f)):
            return fail("PROTOCOL.md does not record the current %s hash" % f)
    print("B2_FREEZE_OK %s files=%d seeds=%d" % (norm_hash(mf), len(FROZEN), len(got)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
