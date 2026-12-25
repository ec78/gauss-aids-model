"""dc2_analyze.py -- D-C2.4 analysis of the D-C2.2 endogeneity-test size and
power study (protocol dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1,
sections 8, 9.1, 9.3 and 11.4).

    python -I dc2_analyze.py --mode final      # once, over all outputs
    python -I dc2_analyze.py --mode interim    # after cell 101: counts,
                                               # runtime, integrity only
    python -I dc2_analyze.py --mode det-check  # G-DET comparison (run by
                                               # run_dc2.ps1 -Mode det)

Inputs: <out>/cells/cNNN.csv, <out>/run_log.txt, <out>/determinism/.
Outputs (final): <out>/summary.json, <out>/tables.md (and
<out>/power_curves.png if matplotlib is available). Interim:
<out>/interim.txt.

Refusals (exit code 2, before any number is computed): any input path
under an ``out_smoke`` directory (smoke output, section 11.1), and any row
whose seed is not block P's seed for its cell and replication
(30,000,000 + 10,000*c + r, 1 <= r <= R_c; section 7.2).

Conventions (section 8.1): a replication rejects at level a iff its
p-value is < a; rates and the exact Clopper-Pearson 95% interval use the
AVAILABLE count; the sensitivity bounds use the number of replications run
(unavailable counted as non-rejections / as rejections).
"""

import argparse
import json
import math
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
FREEZE_COMMIT = "f0769dff6ba3d0d53314679aaa1dd9ed984125f4"
SEED_BASE = 30_000_000
LEVELS = (0.01, 0.05, 0.10)
BAND = (0.03, 0.07)
AVAIL_MAX_UNAVAIL = 0.05
VARIANTS = ("V1", "V2", "V3")
BINDING = ("V1", "V2")
REASONS = ("TRAPPED", "NC-IV", "NC-AUX", "NO-SYM", "NOT-PD")
TIMING_COLS = ("secIV", "secEX", "secAux")
DET_CELLS = (101, 136, 143, 201, 380)
RHO_MULT = (0.025, 0.05, 0.1, 0.2, 1.0)
T_LEVELS = (250, 1000, 3000)
IV_NAMES = {1: "S", 2: "M", 3: "W", 4: "V"}
MODEL_NAMES = {1: "LA-AIDS", 2: "iterated AIDS", 3: "QUAIDS"}
COLUMNS = (
    "cell,seed,r,model,T,ivLevel,mu2,rhoScale,rhoMult,convIV,iterIV,finalErrIV,"
    "symValidIV,statV1,pV1,availV1,reasonV1,statV3,pV3,availV3,reasonV3,convEX,"
    "iterEX,symValidEX,endogTestValid,convAux,iterAux,finalErrAux,symValidAux,"
    "statV2,pV2,availV2,reasonV2,ivPartialF,ivRobustF,ivPartialRsq,secIV,secEX,secAux"
).split(",")
# Columns the interim look may read: no statistic and no p-value.
INTERIM_COLS = [c for c in COLUMNS if not c.startswith(("stat", "pV"))]


class Refused(Exception):
    """An input the protocol forbids the analysis to use."""


# ----------------------------------------------------------------- cells --

def cell_info(c):
    """(blk, m, ti, il, k) for cell c; blk 1 size, 2 small T, 3 power."""
    if 101 <= c <= 136:
        x = c - 101
        return 1, x // 12 + 1, (x % 12) // 4 + 1, x % 4 + 1, 0
    if 141 <= c <= 143:
        return 2, c - 140, 0, 1, 0
    if 201 <= c <= 380:
        x = c - 201
        return 3, x // 60 + 1, (x % 60) // 20 + 1, (x % 20) // 5 + 1, x % 5 + 1
    raise ValueError(f"invalid cell {c}")


def all_cells():
    return list(range(101, 137)) + list(range(141, 144)) + list(range(201, 381))


def cell_r(c):
    return 1000 if cell_info(c)[0] == 3 else 2000


def size_cell(m, ti, il):
    return 100 + 12 * (m - 1) + 4 * (ti - 1) + il


def power_cell(m, ti, il, k):
    return 200 + 60 * (m - 1) + 20 * (ti - 1) + 5 * (il - 1) + k


def gated(c):
    blk, m, ti, il, k = cell_info(c)
    return blk == 1 and il in (1, 2)


# ------------------------------------------------------------ refusals --

def refuse_path(path):
    parts = re.split(r"[\\/]+", os.path.abspath(path))
    if any(p.lower() == "out_smoke" for p in parts):
        raise Refused(f"REFUSED: {path} is smoke output (out_smoke/); never analysed (section 11.1)")


def check_seeds(df, c):
    """Every row must be block P's seed for cell c (section 7.2)."""
    r = df["r"].astype(np.int64)
    seed = df["seed"].astype(np.int64)
    cells = df["cell"].astype(np.int64)
    bad = (cells != c) | (r < 1) | (r > cell_r(c)) | (seed != SEED_BASE + 10_000 * c + r)
    if bad.any():
        i = int(np.flatnonzero(bad.to_numpy())[0])
        raise Refused(f"REFUSED: cell {c} row {i + 1}: seed {seed.iloc[i]} / r {r.iloc[i]} is outside block P "
                      f"for this cell (section 7.2)")


def check_r_sequence(df, c):
    """A study cell file holds r = 1..n in order, no duplicate or gap
    (review nit 15; the determinism files hold r = 1 and r = R instead)."""
    r = df["r"].astype(np.int64).to_numpy()
    if not np.array_equal(r, np.arange(1, len(r) + 1)):
        raise Refused(f"REFUSED: cell {c}: replications are not r = 1..{len(r)} in order (duplicate, gap or reordering)")


def read_cell(path, c, usecols=None):
    refuse_path(path)
    df = pd.read_csv(path, dtype=str, keep_default_na=False, usecols=usecols)
    need = usecols if usecols is not None else COLUMNS
    if list(df.columns) != list(need):
        raise Refused(f"REFUSED: {path}: unexpected columns")
    check_seeds(df, c)
    return df


# GAUSS sprintf("%.17g") prints a denormal (0 < |x| < 2.2251e-308) as
# "+DEN"/"-DEN" (found in pV3 at the final analysis; RESULTS.md). It is
# read as +-5e-324, the smallest positive double: every comparison with a
# level (0.01, 0.05, 0.10) or any normal number gives the same answer for
# any value in that interval, so no result depends on the choice.
DEN_TOKENS = {"+DEN": 5e-324, "-DEN": -5e-324}


def num(s):
    return pd.to_numeric(s.replace("NA", np.nan).replace(DEN_TOKENS), errors="raise")


# ------------------------------------------------------------ statistics --

def cp_interval(x, n, conf=0.95):
    """Exact Clopper-Pearson interval for x successes out of n."""
    if n <= 0:
        return (math.nan, math.nan)
    a = 1 - conf
    lo = 0.0 if x == 0 else float(stats.beta.ppf(a / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(stats.beta.ppf(1 - a / 2, x + 1, n - x))
    return (lo, hi)


def band_label(lo, hi, assessable):
    """Section 8.1: pass iff the CP interval overlaps [3%, 7%]; clean iff
    it lies inside. Not assessable overrides both."""
    if not assessable:
        return "not assessable", False
    passes = lo <= BAND[1] and hi >= BAND[0]
    clean = lo >= BAND[0] and hi <= BAND[1]
    return ("pass" if passes else "fail"), clean


def variant_summary(df, v, r_run):
    avail = num(df[f"avail{v}"]).fillna(0).astype(int) == 1
    p = num(df[f"p{v}"])
    reasons = df[f"reason{v}"]
    n_av = int(avail.sum())
    unav = r_run - n_av
    out = {"R": r_run, "available": n_av, "unavailable": unav,
           "unavailRate": unav / r_run if r_run else math.nan,
           "reasons": {k: int((reasons[~avail] == k).sum()) for k in REASONS}}
    other = int(unav - sum(out["reasons"].values()))
    if other:
        out["reasons"]["other"] = other
    for a in LEVELS:
        rej = int(((p < a) & avail).sum())
        lo, hi = cp_interval(rej, n_av)
        key = f"{int(round(a * 100))}"
        out[f"rej{key}"] = rej
        out[f"rate{key}"] = rej / n_av if n_av else math.nan
        out[f"cp{key}"] = [lo, hi]
        out[f"boundLo{key}"] = rej / r_run if r_run else math.nan
        out[f"boundHi{key}"] = (rej + unav) / r_run if r_run else math.nan
    return out


def ks_uniform(p):
    p = p[~np.isnan(p)]
    if len(p) == 0:
        return math.nan
    return float(stats.kstest(p, "uniform").statistic)


# ------------------------------------------------------------- run log --

def parse_run_log(path):
    info = {"harness": {}, "integrity": [], "gidEvents": [], "interruptions": [], "gdet": None, "decisions": [],
            "sourceTests": [], "cellSec": {}, "closed": [], "gdetLine": None, "gdetRerun": False}
    if not os.path.exists(path):
        return info
    with open(path, encoding="ascii", errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            m = re.search(r"HARNESS mode=(\d) cell=(\d+) rows=(\d+) gidViolations=(\d+) (.*) DONE", ln)
            if m and m.group(1) == "1":
                kv = dict(re.findall(r"(\w+)=(\S+)", m.group(5)))
                info["harness"][int(m.group(2))] = {"rows": int(m.group(3)), "gidViolations": int(m.group(4)), **kv}
            # integrity failures (s9.2): runner INTEGRITY events and G-DET FAIL
            # (not INTEGRITY-RERUN lines, not the harness's G-ID detail line)
            if re.search(r"\bINTEGRITY c=\d+ ", ln) or re.match(r"G-DET FAIL\b", ln):
                info["integrity"].append(ln)
            if "INTEGRITY G-ID" in ln:
                info["gidEvents"].append(ln)
            # the run is closed (final analysis allowed, review item 7) by
            # STOPPED-REVISION or the remainder decision; a G-DET line closes
            # it only if the latest one is PASS (added below; review R2-2)
            if re.match(r"\S+ (DECISION remaining cells never run|STOPPED-REVISION)\b", ln):
                info["closed"].append(ln)
            if re.match(r"G-DET (PASS|FAIL)\b", ln):
                info["gdetLine"] = ln
                info["gdetRerun"] = False
            elif re.match(r"\S+ INTEGRITY-RERUN c=\d+ mode=study manifest=\S+ \(gdet-rerun", ln):
                info["gdetRerun"] = True
            if "INTERRUPTION" in ln:
                info["interruptions"].append(ln)
            if re.match(r"G-DET PASS\b", ln):
                info["gdet"] = "PASS"
            elif re.match(r"G-DET FAIL\b", ln):
                info["gdet"] = "FAIL"
            if "DECISION" in ln:
                info["decisions"].append(ln)
            if "SOURCE-TESTS" in ln:
                info["sourceTests"].append(ln)
            m = re.search(r"CELL-COMPLETE c=(\d+) sec=([0-9.eE+-]+) rows=\d+ mode=study", ln)
            if m:
                info["cellSec"][int(m.group(1))] = float(m.group(2))
    if info["gdet"] == "PASS":
        info["closed"].append(info["gdetLine"])
    return info


def gid_ok(h):
    """Per-cell G-ID from the harness line (section 8.2 tolerances)."""
    def f(key):
        v = h.get(key, "NA")
        return math.nan if v == "NA" else float(v)
    ok = h["gidViolations"] == 0
    for key, tol in (("v1HandRelMax", 1e-10), ("auxMismatchMax", 0.0), ("laV1V2RelMax", 1e-8)):
        v = f(key)
        if not math.isnan(v) and v > tol:
            ok = False
    return ok


# --------------------------------------------------------------- modes --

def load_cells(out, usecols=None):
    cdir = os.path.join(out, "cells")
    refuse_path(cdir)
    cells = {}
    if not os.path.isdir(cdir):
        return cells
    for fn in sorted(os.listdir(cdir)):
        m = re.fullmatch(r"c(\d{3})\.csv", fn)
        if not m:
            continue
        c = int(m.group(1))
        cell_info(c)
        cells[c] = read_cell(os.path.join(cdir, fn), c, usecols=usecols)
        check_r_sequence(cells[c], c)
    return cells


def mode_interim(out):
    """Counts, runtime and integrity only; never reads a statistic or a
    p-value column (section 9.3)."""
    cells = load_cells(out, usecols=INTERIM_COLS)
    log = parse_run_log(os.path.join(out, "run_log.txt"))
    lines = ["D-C2.4 INTERIM LOOK (integrity and runtime only; no rejection rate, section 9.3)", ""]
    for c, df in sorted(cells.items()):
        sec = sum(num(df[k]).sum() for k in TIMING_COLS)
        lines.append(f"cell {c}: rows {len(df)} of {cell_r(c)}; seeds in block P: yes; "
                     f"harness G-ID line: {'ok' if c in log['harness'] and gid_ok(log['harness'][c]) else 'MISSING/FAIL'}; "
                     f"available V1/V2/V3: {int((df['availV1'] == '1').sum())}/{int((df['availV2'] == '1').sum())}/"
                     f"{int((df['availV3'] == '1').sum())}; fit seconds {sec:.1f}; "
                     f"logged cell seconds {log['cellSec'].get(c, float('nan')):.1f}")
    lines.append(f"integrity lines in run_log: {len(log['integrity'])}; interruptions: {len(log['interruptions'])}")
    proj = []
    if os.path.exists(os.path.join(out, "run_log.txt")):
        with open(os.path.join(out, "run_log.txt"), encoding="ascii", errors="replace") as fh:
            proj = [ln for ln in fh if "PROJECTION" in ln]
    if proj:
        lines.append("last projection: " + proj[-1].strip())
    txt = "\n".join(lines) + "\n"
    with open(os.path.join(out, "interim.txt"), "w", encoding="ascii") as fh:
        fh.write(txt)
    print(txt)
    return txt


def det_compare(a, b):
    """Rows of b (determinism rerun) against the same r in a (study
    output): every column except the timing columns must be identical
    text. Returns a list of differences."""
    cols = [c for c in COLUMNS if c not in TIMING_COLS]
    diffs = []
    ai = a.set_index("r")
    for _, row in b.iterrows():
        r = row["r"]
        if r not in ai.index:
            diffs.append(f"r={r}: missing in study output")
            continue
        for col in cols:
            if col == "r":
                continue
            if ai.loc[r, col] != row[col]:
                diffs.append(f"r={r} {col}: {ai.loc[r, col]} != {row[col]}")
    return diffs


def mode_det_check(out):
    log = parse_run_log(os.path.join(out, "run_log.txt"))
    if log["closed"]:
        raise Refused("REFUSED: det-check on a closed run (G-DET PASS, the remainder decision or STOPPED-REVISION "
                      "is logged)")
    if log["gdet"] == "FAIL" and not log["gdetRerun"]:
        raise Refused("REFUSED: the last G-DET FAIL is pending; its cells must be rerun first "
                      "(run_dc2.ps1 -Mode study -StudyRun -RerunCells ...; section 8.2)")
    res = {}
    for c in DET_CELLS:
        fa = os.path.join(out, "cells", f"c{c:03d}.csv")
        fb = os.path.join(out, "determinism", f"c{c:03d}.csv")
        if not (os.path.exists(fa) and os.path.exists(fb)):
            res[c] = ["missing file"]
            continue
        a = read_cell(fa, c)
        b = read_cell(fb, c)
        want = {"1", str(len(a))}
        if set(b["r"]) != want:
            res[c] = [f"determinism rows r={sorted(b['r'])} expected {sorted(want)}"]
            continue
        res[c] = det_compare(a, b)
    bad = {c: d for c, d in res.items() if d}
    msg = "G-DET PASS cells=" + ",".join(str(c) for c in DET_CELLS) if not bad else \
        "G-DET FAIL " + "; ".join(f"c={c}: {d[0]}" for c, d in bad.items())
    with open(os.path.join(out, "run_log.txt"), "a", encoding="ascii") as fh:
        fh.write(msg + "\n")
    print(msg)
    return msg, bad


def git_compat(commit="HEAD"):
    # Pathspecs from the repository top (":/", "top"), not from this
    # directory: a cwd-relative "." would be this directory only and the
    # exclude would then match nothing (found at the run start).
    try:
        r = subprocess.run(["git", "diff", "--quiet", FREEZE_COMMIT, commit, "--", ":/",
                            ":(exclude,top)dev/experiments/dc2_size_power_d4/"],
                           cwd=HERE, capture_output=True, text=True)
        return "PASS" if r.returncode == 0 else "FAIL"
    except OSError:
        return "NOT CHECKED"


def summarise(cells, log):
    per = {}
    for c, df in sorted(cells.items()):
        blk, m, ti, il, k = cell_info(c)
        r_run = len(df)
        d = {"cell": c, "block": blk, "model": m, "T": int(num(df["T"]).iloc[0]), "ivLevel": il,
             "rhoMult": float(num(df["rhoMult"]).iloc[0]), "rhoScale": float(num(df["rhoScale"]).iloc[0]),
             "mu2": float(num(df["mu2"]).iloc[0]), "R": r_run, "Rprotocol": cell_r(c),
             "gated": gated(c)}
        for v in VARIANTS:
            s = variant_summary(df, v, r_run)
            if blk in (1, 2):
                complete = r_run == cell_r(c)
                assessable = complete and s["available"] > 0 and s["unavailRate"] <= AVAIL_MAX_UNAVAIL
                lab, clean = band_label(s["cp5"][0], s["cp5"][1], assessable)
                s["label"] = lab
                s["clean"] = clean
                s["assessable"] = assessable
                av = num(df[f"avail{v}"]).fillna(0) == 1
                s["ksUniform"] = ks_uniform(num(df[f"p{v}"])[av].to_numpy(dtype=float))
            d[v] = s
        # V1 - V2 statistic difference (iterated models; reported for all)
        both = (num(df["availV1"]).fillna(0) == 1) & (num(df["availV2"]).fillna(0) == 1)
        dv = (num(df["statV1"]) - num(df["statV2"]))[both].to_numpy(dtype=float)
        if len(dv):
            d["V1minusV2"] = {"n": int(len(dv)), "mean": float(dv.mean()), "sd": float(dv.std(ddof=1)) if len(dv) > 1 else 0.0,
                              "maxAbs": float(np.abs(dv).max()),
                              "q05": float(np.quantile(dv, .05)), "q50": float(np.quantile(dv, .5)),
                              "q95": float(np.quantile(dv, .95))}
        # paired V1 / V3 at 5% (both available)
        b13 = (num(df["availV1"]).fillna(0) == 1) & (num(df["availV3"]).fillna(0) == 1)
        r1 = num(df["pV1"]) < .05
        r3 = num(df["pV3"]) < .05
        d["pairedV1V3"] = {"n": int(b13.sum()), "both": int((b13 & r1 & r3).sum()),
                           "onlyV1": int((b13 & r1 & ~r3).sum()), "onlyV3": int((b13 & ~r1 & r3).sum()),
                           "neither": int((b13 & ~r1 & ~r3).sum())}
        d["meanPartialF"] = float(num(df["ivPartialF"]).mean())
        t = sum(num(df[k]).fillna(0) for k in TIMING_COLS)
        d["fitSeconds"] = float(t.sum())
        d["slowReplications"] = [int(x) for x in num(df["r"])[t > 60]]
        d["convEXrate"] = float((num(df["convEX"]) == 1).mean())
        h = log["harness"].get(c)
        d["gidOk"] = bool(h is not None and gid_ok(h) and h["rows"] == r_run)
        per[c] = d

    # G-SIZE per model (sections 8.2, 8.3)
    gsize = {}
    for m in (1, 2, 3):
        rows = []
        ok = True
        for v in BINDING:
            for ti in (1, 2, 3):
                for il in (1, 2):
                    c = size_cell(m, ti, il)
                    lab = per[c][v]["label"] if c in per else "not assessable"
                    if c not in per:
                        rows.append({"variant": v, "cell": c, "label": lab, "note": "not run"})
                    elif lab != "pass":
                        s = per[c][v]
                        rows.append({"variant": v, "cell": c, "label": lab, "rate5": s["rate5"], "cp5": s["cp5"],
                                     "unavailRate": s["unavailRate"]})
                    ok = ok and lab == "pass"
        gsize[m] = {"holds": ok, "failingPairs": rows}

    # paired comparison flag: no interpretation where a size cell is outside the band
    for c, d in per.items():
        if d["block"] == 3:
            sc = size_cell(d["model"], cell_info(c)[2], d["ivLevel"])
            flag = sc not in per or per[sc]["V1"]["label"] != "pass" or per[sc]["V3"]["label"] != "pass"
            d["pairedV1V3"]["noInterpretation"] = bool(flag)
    return per, gsize


def fmt(x, d=4):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    return f"{x:.{d}f}"


def tables_md(per, gsize, gates, log):
    L = ["# D-C2.4 tables (generated by dc2_analyze.py --mode final)", "",
         "Rates are among available replications (section 9.1); CP = exact Clopper-Pearson 95% interval; "
         "bounds use all replications run (unavailable as non-rejection / rejection).", ""]
    L += ["## Gates", ""]
    for k, v in gates.items():
        L.append(f"- {k}: {v}")
    for m in (1, 2, 3):
        L.append(f"- G-SIZE {MODEL_NAMES[m]}: {'holds' if gsize[m]['holds'] else 'FAILS'}")
        for fp in gsize[m]["failingPairs"]:
            L.append(f"  - {fp}")
    L += ["", "## Size cells (5% level; V1, V2 binding in gated cells; V3 reported)", "",
          "| cell | model | T | IV | gated | variant | avail/R | rate 5% | CP 95% | label | clean | 1% | 10% | bounds 5% | unavail reasons | KS |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c, d in per.items():
        if d["block"] not in (1, 2):
            continue
        for v in VARIANTS:
            s = d[v]
            rs = ", ".join(f"{k} {n}" for k, n in s["reasons"].items() if n)
            L.append(f"| {c} | {MODEL_NAMES[d['model']]} | {d['T']} | {IV_NAMES[d['ivLevel']]} | {'yes' if d['gated'] else 'no'} | {v} | "
                     f"{s['available']}/{s['R']} | {fmt(s['rate5'])} | [{fmt(s['cp5'][0])}, {fmt(s['cp5'][1])}] | {s['label']} | "
                     f"{'yes' if s['clean'] else 'no'} | {fmt(s['rate1'])} | {fmt(s['rate10'])} | "
                     f"[{fmt(s['boundLo5'])}, {fmt(s['boundHi5'])}] | {rs} | {fmt(s['ksUniform'], 3)} |")
    L += ["", "## Power cells (5% level; descriptive)", "",
          "| cell | model | T | IV | rhoMult | V1 rate [CP] | V2 rate [CP] | V3 rate [CP] | V1&V3 both/onlyV1/onlyV3/neither | interpret V1 vs V3 |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for c, d in per.items():
        if d["block"] != 3:
            continue
        cells = []
        for v in VARIANTS:
            s = d[v]
            cells.append(f"{fmt(s['rate5'], 3)} [{fmt(s['cp5'][0], 3)}, {fmt(s['cp5'][1], 3)}]")
        pv = d["pairedV1V3"]
        L.append(f"| {c} | {MODEL_NAMES[d['model']]} | {d['T']} | {IV_NAMES[d['ivLevel']]} | {d['rhoMult']} | "
                 + " | ".join(cells)
                 + f" | {pv['both']}/{pv['onlyV1']}/{pv['onlyV3']}/{pv['neither']} | {'no (size cell outside band)' if pv['noInterpretation'] else 'yes'} |")
    L += ["", "## Power curves (V1 / V3 rate at 5% against rhoMult)", ""]
    for m in (1, 2, 3):
        for ti in (1, 2, 3):
            for il in (1, 2, 3, 4):
                pts = []
                for k in range(1, 6):
                    c = power_cell(m, ti, il, k)
                    if c in per:
                        pts.append(f"{RHO_MULT[k - 1]}: {fmt(per[c]['V1']['rate5'], 3)}/{fmt(per[c]['V3']['rate5'], 3)}")
                if pts:
                    L.append(f"- {MODEL_NAMES[m]}, T {T_LEVELS[ti - 1]}, {IV_NAMES[il]}: " + "; ".join(pts))
    L += ["", "## V1 - V2 statistic difference (both available)", "",
          "| cell | model | n | mean | sd | max abs | q05 | q50 | q95 |", "|---|---|---|---|---|---|---|---|---|"]
    for c, d in per.items():
        x = d.get("V1minusV2")
        if x and d["model"] in (2, 3):
            L.append(f"| {c} | {MODEL_NAMES[d['model']]} | {x['n']} | {x['mean']:.3g} | {x['sd']:.3g} | {x['maxAbs']:.3g} | "
                     f"{x['q05']:.3g} | {x['q50']:.3g} | {x['q95']:.3g} |")
    L += ["", "## First-stage strength (mean classical partial F against 1 + mu2)", "",
          "| IV level | T | mean partial F | 1 + mu2 | cells |", "|---|---|---|---|---|"]
    grp = {}
    for c, d in per.items():
        grp.setdefault((d["ivLevel"], d["T"]), []).append((d["meanPartialF"], d["mu2"], c))
    for (il, tt), v in sorted(grp.items()):
        L.append(f"| {IV_NAMES[il]} | {tt} | {np.mean([x[0] for x in v]):.2f} | {1 + v[0][1]:.1f} | {len(v)} |")
    tot = sum(d["fitSeconds"] for d in per.values())
    slow = [(c, r) for c, d in per.items() for r in d["slowReplications"]]
    L += ["", "## Runtime", "", f"- fit seconds (sum of secIV + secEX + secAux): {tot:.1f}",
          f"- logged cell seconds: {sum(log['cellSec'].values()):.1f}",
          f"- replications over 60 s: {slow if slow else 'none'}"]
    return "\n".join(L) + "\n"


def json_clean(x):
    """Strict JSON: NaN and +-Inf become null (review nit 17)."""
    if isinstance(x, dict):
        return {k: json_clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [json_clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return x if math.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def verdict_inputs(gsize, gid, log, compat):
    """Per model, the section 8.3 pass conditions the script can check
    (review nit 16). A model is a pass CANDIDATE iff G-SIZE (V1 and V2),
    G-ID, G-DET, G-COMPAT (git diff) and the recorded full source-test run
    all hold; the pass itself also needs the independent review with no
    unresolved blocking finding, which RESULTS.md records."""
    src = bool(log["sourceTests"]) and "PASS" in log["sourceTests"][-1]
    out = {}
    for m, g in gsize.items():
        conds = {"G-SIZE": g["holds"], "G-ID": gid, "G-DET": log["gdet"] == "PASS",
                 "G-COMPAT": compat == "PASS", "source tests recorded PASS": src}
        out[MODEL_NAMES[m]] = {**conds, "passCandidate": all(conds.values()),
                               "note": "pass also needs the independent review (s8.3, s12)"}
    return out


def mode_final(out):
    log = parse_run_log(os.path.join(out, "run_log.txt"))
    if not log["closed"]:
        raise Refused("REFUSED: --mode final runs once, after the run is closed (a latest G-DET line that is PASS, a logged "
                      "'DECISION remaining cells never run', or STOPPED-REVISION in run_log.txt); no efficacy "
                      "look mid-study (section 9.3)")
    cells = load_cells(out)
    per, gsize = summarise(cells, log)
    missing = [c for c in all_cells() if c not in per]
    # Conservative: any logged G-ID event fails the gate even if the cell was
    # fixed and rerun under s9.3; RESULTS.md then reports the event, the fix
    # and the rerun cell's G-ID line (README, review nit 13).
    gid = all(d["gidOk"] for d in per.values()) and not log["gidEvents"]
    compat = git_compat()
    gates = {"G-ID": "holds" if gid else "FAILS",
             "G-ID events logged (history)": len(log["gidEvents"]),
             "G-DET": log["gdet"] or "not run",
             "G-COMPAT (git diff, now)": compat,
             "run_source_tests on the run commit": "recorded: " + log["sourceTests"][-1] if log["sourceTests"] else "not recorded in run_log",
             "integrity failures logged": len(log["integrity"]),
             "interruptions logged": len(log["interruptions"]),
             "cells not run": missing if missing else "none",
             "decisions": log["decisions"] if log["decisions"] else "none"}
    summary = {"protocol": "dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1", "freezeCommit": FREEZE_COMMIT,
               "gates": gates, "gSize": {MODEL_NAMES[m]: g for m, g in gsize.items()},
               "verdictInputs": verdict_inputs(gsize, gid, log, compat),
               "cells": {str(c): d for c, d in per.items()}}
    with open(os.path.join(out, "summary.json"), "w", encoding="ascii") as fh:
        json.dump(json_clean(summary), fh, indent=1, allow_nan=False)
    md = tables_md(per, gsize, gates, log)
    with open(os.path.join(out, "tables.md"), "w", encoding="utf-8") as fh:
        fh.write(md)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(3, 3, figsize=(12, 10), sharey=True)
        for m in (1, 2, 3):
            for ti in (1, 2, 3):
                ax = axes[m - 1][ti - 1]
                for il in (1, 2, 3, 4):
                    for v, ls in (("V1", "-"), ("V3", "--")):
                        xs, ys = [], []
                        for k in range(1, 6):
                            c = power_cell(m, ti, il, k)
                            if c in per:
                                xs.append(RHO_MULT[k - 1])
                                ys.append(per[c][v]["rate5"])
                        if xs:
                            ax.plot(xs, ys, ls, marker="o", label=f"{IV_NAMES[il]} {v}")
                ax.set_xscale("log")
                ax.set_title(f"{MODEL_NAMES[m]}, T {T_LEVELS[ti - 1]}")
        if axes[0][0].get_legend_handles_labels()[0]:
            axes[0][0].legend(fontsize=7)
        fig.savefig(os.path.join(out, "power_curves.png"), dpi=100)
        plt.close(fig)
    except ImportError:
        pass
    print(f"G-SIZE: " + ", ".join(f"{MODEL_NAMES[m]} {'holds' if g['holds'] else 'FAILS'}" for m, g in gsize.items()))
    print(f"wrote {os.path.join(out, 'summary.json')} and tables.md")
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=("final", "interim", "det-check"))
    ap.add_argument("--out", default=os.path.join(HERE, "out"))
    a = ap.parse_args(argv)
    try:
        refuse_path(a.out)
        if a.mode == "interim":
            mode_interim(a.out)
        elif a.mode == "det-check":
            mode_det_check(a.out)
        else:
            mode_final(a.out)
    except Refused as e:
        print(str(e))
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
