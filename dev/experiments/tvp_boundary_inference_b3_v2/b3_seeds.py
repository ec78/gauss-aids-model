"""B3 frozen seed table (B3-W/O, DECISION.md section 6.1).

seed = 80,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 +
stream*1,000 + r with cell 1 (E), hyp 2 (gamma null), slots 1-4, r 1..200
and streams 1 outer_state, 2 outer_obs, 3 boot_state, 4 boot_obs (the rule
is b3_budget.seed, reused unchanged). The warp (mwarp) and oracle (moracle)
draws of unit r share streams 3 and 4 by design (common random numbers).

    python -I -B b3_seeds.py --write seeds.csv    # write the table
    python -I -B b3_seeds.py --check seeds.csv    # B3_SEEDS_OK / B3_SEEDS_FAIL
"""

import argparse
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b3_budget as bb  # noqa: E402

SLOTS = (1, 2, 3, 4)
R = 200
STREAMS = {1: "outer_state", 2: "outer_obs", 3: "boot_state", 4: "boot_obs"}
HEADER = ["cell", "slot", "hyp", "r"] + [STREAMS[s] for s in sorted(STREAMS)]


def seed_rows():
    rows = []
    for slot in SLOTS:
        for r in range(1, R + 1):
            rows.append(["E", slot, 2, r] + [bb.seed(slot, s, r) for s in sorted(STREAMS)])
    return rows


def text():
    return "".join(",".join(str(v) for v in row) + "\n" for row in [HEADER] + seed_rows())


def main(argv=None):
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write")
    g.add_argument("--check")
    a = ap.parse_args(argv)
    if a.write:
        with open(a.write, "w", newline="", encoding="ascii") as fh:
            fh.write(text())
        return 0
    with open(a.check, newline="", encoding="ascii") as fh:
        got = fh.read().replace("\r", "")
    if got != text():
        print("B3_SEEDS_FAIL %s differs from the frozen seed rule" % a.check)
        return 1
    print("B3_SEEDS_OK rows=%d" % len(seed_rows()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
