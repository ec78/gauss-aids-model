"""D-C2.3 double-entry check of the Stock-Yogo (2005) n = 1 tables in
src/quaidsutil.src _quaidsStockYogo() (2SLS maximal size, L = 1..30; 2SLS
relative bias, L = 3..30).

Inputs, all in this directory:
  entry_*_2sls_n1.csv           independent entry made for this stage
  cragg_*_2sls_n1.csv           N = 1 rows of sy_size / sy_bias in the cragg R
                                package's R/sysdata.rda (github.com/beniaminogreen/cragg)
  ivreg2transcription_*.csv     an independent transcription of ivreg2's
                                s_cdsy() table (econlab/inference.py in
                                github.com/Joey2627/econ-data-lab)

Checks:
  (1) the two outside sources against each other, cell by cell;
  (2) the GAUSS table against the outside sources;
  (3) the independent entry against the outside sources (reported only:
      it is what exposed the errors in the first entry).

Run from the repository root:  python -I dev/experiments/dc2_exogenous/stock_yogo/compare_stock_yogo.py
Exit status 1 if (2) finds a cell where the GAUSS value equals neither outside
source, or a cell where the outside sources agree and GAUSS differs.
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))


def load(name, with_header=True):
    path = os.path.join(HERE, name)
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    if with_header:
        rows = rows[1:]
        return {int(r[0]): [float(x) for x in r[1:5]] for r in rows}
    return rows


def entry(name, k0):
    rows = load(name, with_header=False)
    return {k0 + i: [float(x) for x in r] for i, r in enumerate(rows)}


def gauss_table():
    src = open(os.path.join(ROOT, "src", "quaidsutil.src"), encoding="utf-8").read()
    out = {}
    for var, k0 in (("ts", 1), ("tb", 3)):
        m = re.search(r"\b" + var + r"\s*=\s*\{(.*?)\};", src, re.S)
        rows = [r.split() for r in m.group(1).split(",")]
        out[var] = {k0 + i: [float(x) for x in r] for i, r in enumerate(rows)}
    return out["ts"], out["tb"]


def main():
    g_size, g_bias = gauss_table()
    tables = [
        ("size (L = 1..30; 10/15/20/25%)", g_size, load("cragg_size_2sls_n1.csv"),
         load("ivreg2transcription_size_2sls_n1.csv"), entry("entry_size_2sls_n1.csv", 1), range(1, 31)),
        ("relative bias (L = 3..30; 5/10/20/30%)", g_bias, load("cragg_bias_2sls_n1.csv"),
         load("ivreg2transcription_bias_2sls_n1.csv"), entry("entry_bias_2sls_n1.csv", 3), range(3, 31)),
    ]
    bad = 0
    total = 0
    for title, g, c, t, e, Ls in tables:
        print(f"== {title}")
        if sorted(g) != list(Ls):
            print(f"  FAIL GAUSS rows {sorted(g)[:1]}..{sorted(g)[-1:]} do not cover L = {Ls.start}..{Ls.stop - 1}")
            bad += 1
        for L in Ls:
            for j in range(4):
                total += 1
                gv, cv, tv, ev = g[L][j], c[L][j], t[L][j], e[L][j]
                if cv != tv:
                    status = "OK  " if gv in (cv, tv) else "FAIL"
                    print(f"  {status} sources differ L={L} col {j + 1}: cragg {cv}, ivreg2 transcription {tv}; GAUSS {gv}")
                    bad += gv not in (cv, tv)
                elif gv != cv:
                    print(f"  FAIL L={L} col {j + 1}: GAUSS {gv}, both sources {cv}")
                    bad += 1
                if ev != cv or ev != tv:
                    print(f"  note independent entry L={L} col {j + 1}: {ev} (sources {cv} / {tv})")
    print(f"{total} cells checked; {'OK' if not bad else str(bad) + ' FAIL'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
