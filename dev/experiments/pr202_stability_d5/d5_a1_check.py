"""PR-202 D5 prerequisite 3 (protocol section 8.2): compare d5_a1_integrity.e
output with the BASE column of the seed list of record for H1 = seeds
31-200, both models (340 fits). Same parser as D1's d1_a1_check.py.
Exit 1 on any difference or any seed outside 31-200.

Usage (from this directory):
    python -I d5_a1_check.py out/a1_console.txt ../convergence-anderson/anderson_sweep_output.txt
"""
import re
import sys

BUCKET = {"never-converged": 0, "converged-but-wrong": 1, "converged-correctly": 2}
LO, HI = 31, 200


def main(console, record):
    mine = {}
    for line in open(console):
        if line.startswith("A1ROW,"):
            q, s, c, it, b = map(int, line.strip().split(",")[1:])
            if not LO <= s <= HI:
                print(f"A1 FAIL: seed {s} outside H1")
                return 1
            mine[(q, s)] = (c, it, b)
    ref = {}
    pat = re.compile(r"^seed\s+(\S+)\s+model(Iterated AIDS \(linear\)|QUAIDS)\s+BASE conv\s+(\S+)\s+iters\s+(\S+)\s+bucket(\S+)")
    for line in open(record):
        m = pat.match(line)
        if m:
            s = int(float(m.group(1)))
            q = 0 if m.group(2).startswith("Iterated") else 1
            if LO <= s <= HI:
                ref[(q, s)] = (int(float(m.group(3))), int(float(m.group(4))), BUCKET[m.group(5)])
    bad = [(k, mine.get(k), ref[k]) for k in sorted(ref) if mine.get(k) != ref[k]]
    print(f"A1: {len(ref)} reference fits (H1 seeds 31-200, both models), {len(mine)} re-run fits")
    for b in bad:
        print("A1 MISMATCH", b)
    if len(mine) != 340 or len(ref) != 340 or bad:
        print("A1 FAIL")
        return 1
    counts = {}
    for (q, _), (_, _, b) in mine.items():
        counts[(q, b)] = counts.get((q, b), 0) + 1
    for q, name in ((0, "AIDS"), (1, "QUAIDS")):
        print(f"  {name}: never-converged {counts.get((q, 0), 0)}, bucket-wrong {counts.get((q, 1), 0)}, "
              f"bucket-correct {counts.get((q, 2), 0)}")
    print("A1 PASS: every BASE converged flag, iteration count and bucket reproduced")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
