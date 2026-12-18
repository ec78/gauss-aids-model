"""PR-202 D1 step A1: compare d1_a1_integrity.e output with the BASE column
of the seed list of record (dev seeds 1-30 only). Exit 1 on any difference.
Usage: python -I d1_a1_check.py out/a1_console.txt ../convergence-anderson/anderson_sweep_output.txt"""
import re, sys

BUCKET = {"never-converged": 0, "converged-but-wrong": 1, "converged-correctly": 2}
mine = {}
for line in open(sys.argv[1]):
    if line.startswith("A1ROW,"):
        q, s, c, it, b = map(int, line.strip().split(",")[1:])
        mine[(q, s)] = (c, it, b)
ref = {}
pat = re.compile(r"^seed\s+(\S+)\s+model(Iterated AIDS \(linear\)|QUAIDS)\s+BASE conv\s+(\S+)\s+iters\s+(\S+)\s+bucket(\S+)")
for line in open(sys.argv[2]):
    m = pat.match(line)
    if m:
        s = int(float(m.group(1)))
        q = 0 if m.group(2).startswith("Iterated") else 1
        if s <= 30:
            ref[(q, s)] = (int(float(m.group(3))), int(float(m.group(4))), BUCKET[m.group(5)])
bad = [(k, mine.get(k), ref[k]) for k in sorted(ref) if mine.get(k) != ref[k]]
print(f"A1: {len(ref)} reference fits (dev seeds 1-30, both models), {len(mine)} re-run fits")
for b in bad:
    print("A1 MISMATCH", b)
if len(mine) != 60 or len(ref) != 60 or bad:
    print("A1 FAIL")
    sys.exit(1)
print("A1 PASS: every BASE converged flag, iteration count and bucket reproduced")
