"""PR-202 D5 interim look (protocol section 8.3): after the first 20 seeds of
H1 AIDS (31-50), for integrity and runtime ONLY. It prints no detection,
false-alarm, population or status statistic, and reads no label column.

    python -I d5_interim.py > out/interim.txt     (from this directory)

Exit 1 on an integrity problem or if the projected D5 wall time exceeds the
8 h cap.
"""
import csv
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
from d5_lib import parse_file, guard_seed, check_constants, IntegrityError

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = list(range(31, 51))
CAP_HOURS = 8.0
N_JOBS = 2 * (170 + 200)          # H1 + H2, both models
N_DET = 12


def main():
    problems = []
    wall = {}
    with open(os.path.join(HERE, "out", "H1", "runlog_m0.csv")) as fh:
        for row in csv.reader(fh):
            if row:
                wall[int(row[1])] = (row[2], float(row[3]))
    for s in SEEDS:
        guard_seed("H1", s)
        path = os.path.join(HERE, "out", "H1", f"m0_s{s}.txt")
        try:
            r = parse_file(path, "H1", 0, s)
        except (IntegrityError, OSError) as e:
            problems.append(f"seed {s}: {e}")
            continue
        if not check_constants(r):
            problems.append(f"seed {s}: constants differ from the protocol")
        if r["rngCd"] != 1 or r["rngMs"] != 1:
            problems.append(f"seed {s}: caller RNG stream changed by a call")
        a1 = r["arms"][0]
        if a1["converged"] != r["converged"] or a1["iterations"] != r["iterations"]:
            problems.append(f"seed {s}: multi-start arm 1 differs from the caller fit (conv/iter)")
        if s not in wall or wall[s][0] != "0":
            problems.append(f"seed {s}: run log missing or nonzero exit")
    secs = [wall[s][1] for s in SEEDS if s in wall]
    print(f"Interim look, H1 AIDS seeds {SEEDS[0]}-{SEEDS[-1]}: {len(SEEDS) - len(problems)} files without integrity problems")
    for p in problems:
        print("  INTEGRITY: " + p)
    if secs:
        mean = statistics.mean(secs)
        print(f"Wall per seed (process incl. startup): mean {mean:.1f} s, median {statistics.median(secs):.1f} s, "
              f"max {max(secs):.1f} s, total {sum(secs):.0f} s")
        # QUAIDS was about 5/3 x AIDS per converged seed in D1 (protocol section 8.3)
        proj = (mean * (N_JOBS / 2 + N_DET / 2) + mean * 5 / 3 * (N_JOBS / 2 + N_DET / 2)) / 3600
        print(f"Projected D5 wall (AIDS mean, QUAIDS x5/3): {proj:.2f} h (cap {CAP_HOURS:.0f} h)")
        if proj > CAP_HOURS:
            problems.append("projection exceeds the 8 h cap -- stop for feasibility (protocol section 9)")
            print("  FEASIBILITY: projection exceeds the cap")
    print("INTERIM OK" if not problems else "INTERIM STOP")
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())
