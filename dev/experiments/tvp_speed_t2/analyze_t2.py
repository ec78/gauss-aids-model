"""analyze_t2.py -- TVP speed stage T2 analysis (dev/TVP_SPEED_PROTOCOL.md,
FROZEN v0.2, sections 5, 6, 7 and 8).

    python -B -I analyze_t2.py [--results DIR] [--smoke]

Reads results/runs.csv, gates.csv, load.csv, anchor_gates.csv and
run_state.json (written by run_t2.ps1) and writes results/cells.csv (one
row per cell: every gate, r and the outlier flag) and results/analysis.md.
A pure function of those files: rerunning it reproduces the same output.

Independence: every gate is recomputed here from runs.csv (best-found LL,
categories, E1-E4, EA) and compared with the driver's gates.csv; any
disagreement is reported and the exit code is 5.

Environmental stop (protocol section 7, R1/S3): while the state records an
unresumed environmental stop, resumption is mandatory. Unless route (a)
(the driver logged a failed resume attempt at least 14 calendar days after
the stop began) or route (b) (results/OWNER_NO_RESUME.md with a line
"Decision date: YYYY-MM-DD", on or after the stop) applies, this script
reads no results file other than run_state.json, prints no timing and
exits 4.

Analysis step only (protocol section 7; review C2): in study mode this script
refuses -- reading nothing but run_state.json, printing no timing -- unless
the study is finished (N2, N3 and ANCHOR3 done, and N4 and ANCHOR4 done or
N4 EXCLUDED), halted for good (a gate, budget or integrity-limit stop), or
an environmental stop was declared unresumable under route (a) or (b). An
integrity stop is NOT terminal: section 7 requires the affected stage's
rerun, so it is treated as running (re-check R1). This keeps route (b) (no
timing read since N2 began, S3) available. The restriction follows the
state's mode, never the flag: --smoke on a study-mode state is refused
(re-check R2); smoke-mode states are unrestricted.

Route (b) also requires results/OWNER_NO_RESUME.md to be tracked by git,
committed, and unmodified against HEAD (review nit 5).

Exit codes: 0 analysed; 4 environmental stop pending; 5 driver/analysis
gate mismatch; 6 study still running or integrity rerun pending (analysis step not
reached), or --smoke given for a study-mode state;
7 a cell's ratio is undefined (zero BFGS median CMLMT seconds).
"""
import argparse
import csv
import datetime as dt
import math
import os
import re
import sys
import json
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- frozen constants (protocol sections 3, 6, 8) ------------------------
MATERIAL_GM = 1.50
CELL_FLOOR = 1.00
TOL_PER_OBS = 1e-6
Q_AGREE = 1e-3
B_AGREE = 1e-5
ENV_DEADLINE_DAYS = 14
PHASEC_ANCHOR_BEST = {3: -6841.8654840494210, 4: -5093.0797856105437}
N1_STAGES = {2: ["N2"], 3: ["N3", "ANCHOR3"], 4: ["N4", "ANCHOR4"]}
EXPECTED_CELLS = {"N2": 72, "N3": 36, "ANCHOR3": 3, "N4": 12, "ANCHOR4": 3}
EXPECTED_CELLS_SMOKE = {"N2": 3, "N3": 3, "ANCHOR3": 3, "N4": 3, "ANCHOR4": 3}
ANCHOR_STAGES = ("ANCHOR3", "ANCHOR4")

OUT_MATERIAL = "MATERIAL GAIN"
OUT_BELOW = "GAIN BELOW THRESHOLD"
OUT_NOTEQ = "NOT EQUIVALENT"
OUT_INCOMPLETE = "INCOMPLETE (no claim)"
OUT_EXCLUDED = "EXCLUDED"


# ---- small helpers -------------------------------------------------------
def fnum(s):
    if s is None:
        return None
    s = str(s).strip()
    if s in ("", "."):
        return None
    return float(s)


def tbool(s):
    s = str(s).strip().lower()
    if s == "true":
        return True
    if s == "false":
        return False
    return None


def median(v):
    v = sorted(v)
    n = len(v)
    if n == 0:
        return None
    return v[(n - 1) // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def gmean(v):
    v = list(v)
    if not v:
        return None
    return math.exp(sum(math.log(x) for x in v) / len(v))


def read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def read_state(rdir):
    p = os.path.join(rdir, "run_state.json")
    if not os.path.exists(p):
        return {}
    with open(p, encoding="utf-8-sig") as fh:
        return json.load(fh)


def parse_time(s):
    return dt.datetime.strptime(str(s)[:19], "%Y-%m-%dT%H:%M:%S")


class AnalysisError(Exception):
    """A result the frozen analysis cannot compute (exit 7)."""


def git_committed(path):
    """True iff path is tracked by git, has a commit, and is unmodified against HEAD."""
    d, f = os.path.split(os.path.abspath(path))
    run = lambda *a: subprocess.run(["git", "-C", d, *a], capture_output=True, text=True)
    if run("ls-files", "--error-unmatch", "--", f).returncode != 0:
        return False
    if not run("log", "-1", "--format=%H", "--", f).stdout.strip():
        return False
    return run("diff", "--quiet", "HEAD", "--", f).returncode == 0


STUDY_ORDER = ["N2", "N3", "ANCHOR3", "N4", "ANCHOR4"]


def study_state(state):
    """'finished', 'halted' or 'running' (protocol section 7, review C2).
    An integrity stop is not terminal (its stage must be rerun), so it
    counts as running (re-check R1)."""
    if state.get("stopped"):
        if state.get("stop_kind") == "integrity":
            return "running"
        return "halted"
    done = state.get("stages_done") or []
    if isinstance(done, str):
        done = [done]
    n4 = state.get("n4_decision")
    if all(s in done for s in STUDY_ORDER[:3]) and n4 is not None:
        if not n4.get("included") or all(s in done for s in STUDY_ORDER[3:]):
            return "finished"
    return "running"


def fmt(x, f="{:.4f}"):
    return "" if x is None else f.format(x)


# ---- environmental-stop rule (section 7, R1/S3) --------------------------
def env_stop_status(state, rdir, committed=None):
    """Returns (pending, route, detail). pending True = resumption mandatory,
    no analysis. route 'a' or 'b' when INCOMPLETE on that ground applies."""
    es = state.get("env_stop")
    if not es:
        return False, None, ""
    started = parse_time(es["started"])
    attempts = es.get("attempts") or []
    if isinstance(attempts, dict):
        attempts = [attempts]
    for a in attempts:
        if (parse_time(a["time"]) - started) >= dt.timedelta(days=ENV_DEADLINE_DAYS):
            return False, "a", (f"route (a): the stop began {es['started']}; a resume attempt on {a['time']} "
                                f"(at least {ENV_DEADLINE_DAYS} days later) found the condition '{a.get('condition')}' still holding")
    p = os.path.join(rdir, "OWNER_NO_RESUME.md")
    if os.path.exists(p) and (committed or git_committed)(p):
        with open(p, encoding="utf-8-sig") as fh:
            m = re.search(r"^Decision date:\s*(\d{4}-\d{2}-\d{2})\s*$", fh.read(), re.M)
        if m and dt.datetime.strptime(m.group(1), "%Y-%m-%d").date() >= started.date():
            return False, "b", (f"route (b): owner decision not to resume, dated {m.group(1)}, committed in "
                                f"results/OWNER_NO_RESUME.md (stop began {es['started']})")
    return True, None, (f"environmental stop began {es['started']} before job {es.get('job_id')} "
                        f"(condition '{es.get('condition')}'); resumption is mandatory")


# ---- cells from runs.csv -------------------------------------------------
def latest_rows(runs):
    """Rows of each stage's highest run_index (integrity reruns) and, per
    cell, of its highest attempt (load-outlier redo / resume rerun)."""
    top = {}
    for r in runs:
        top[r["stage"]] = max(top.get(r["stage"], 0), int(r["run_index"]))
    by_cell = {}
    for r in runs:
        if int(r["run_index"]) != top[r["stage"]]:
            continue
        by_cell.setdefault(r["cell_id"], []).append(r)
    out = {}
    first = {}
    for cid, rows in by_cell.items():
        att = max(int(r["attempt"]) for r in rows)
        out[cid] = [r for r in rows if int(r["attempt"]) == att]
        a0 = min(int(r["attempt"]) for r in rows)
        if a0 != att:
            first[cid] = [r for r in rows if int(r["attempt"]) == a0]
    return out, top, first


def category(rc, ll, ll_true, best, tol):
    if rc == 0:
        if ll_true is not None and ll < ll_true - tol:
            return "CONV-FAILC3"
        if ll < best - tol:
            return "CONV-LOCAL"
        return "CONV-GLOBAL"
    if rc == 2:
        return "CAPPED"
    return f"OTHER-RC({rc:g})"


ENDPOINT_FIELDS = ("rc", "iters", "n_obj_eval", "fct", "llfit", "maxgrad", "qfit_sum")


def build_cells(rows_by_cell, smoke):
    cells = {}
    for cid, rows in rows_by_cell.items():
        r0 = rows[0]
        kind = "anchor" if r0["stage"] in ANCHOR_STAGES else "dgp"
        arms = {"SHIP": [r for r in rows if r["arm"] == "SHIP"], "BFGS": [r for r in rows if r["arm"] == "BFGS"]}
        rep1 = {a: next((r for r in v if int(r["rep"]) == 1), None) for a, v in arms.items()}
        tobs = int(r0["tobs"])
        c = {
            "cell_id": cid, "stage": r0["stage"], "n1": int(r0["n1"]), "tobs": tobs, "harm": int(r0["harm"]),
            "seed_study": r0["seed_study"], "seed_used": r0["seed_used"], "qmult": r0["qmult"], "kind": kind,
            "group": f"{r0['stage']}|{r0['n1']}|{tobs}|{r0['seed_used']}|{r0['harm']}",
            "attempt": int(r0["attempt"]), "nfits": len(rows),
            "tol": TOL_PER_OBS * tobs, "tol_job": fnum(r0.get("tol")),
            "ll_true": fnum(r0.get("ll_true")) if kind == "dgp" else None,
            "complete": rep1["SHIP"] is not None and rep1["BFGS"] is not None,
        }
        if c["complete"]:
            s1, b1 = rep1["SHIP"], rep1["BFGS"]
            c.update(rc_S=fnum(s1["rc"]), rc_B=fnum(b1["rc"]), it_S=fnum(s1["iters"]), it_B=fnum(b1["iters"]),
                     ll_S=fnum(s1["llfit"]), ll_B=fnum(b1["llfit"]),
                     nobj_S=fnum(s1["n_obj_eval"]), nobj_B=fnum(b1["n_obj_eval"]))
            # E3 proxy from runs.csv: every repetition's endpoint fields equal (the
            # job's own byte-level Qfit/bFinal check is gates.csv's E3, combined below).
            c["E3_runs"] = all(len({tuple(r[f] for f in ENDPOINT_FIELDS) for r in v}) == 1 for v in arms.values())
            c["bfgs_rc0_lls"] = [fnum(r["llfit"]) for r in arms["BFGS"] if fnum(r["rc"]) == 0]
            ms = median([fnum(r["cmlmt_s"]) for r in arms["SHIP"]])
            mb = median([fnum(r["cmlmt_s"]) for r in arms["BFGS"]])
            c["med_cmlmt_S"], c["med_cmlmt_B"] = ms, mb
            if not mb or not ms:
                raise AnalysisError(f"{cid}: median CMLMT seconds SHIP {ms} / BFGS {mb}; the ratio r is undefined")
            c["r"] = ms / mb
            cs = median([fnum(r["chain_s"]) for r in arms["SHIP"]])
            cb = median([fnum(r["chain_s"]) for r in arms["BFGS"]])
            c["r_chain"] = cs / cb if cb else None
            c["r_eval"] = c["nobj_S"] / c["nobj_B"] if c["nobj_B"] else None
            c["ref_s"] = fnum(r0.get("ref_s"))
        cells[cid] = c
    # Group best-found LL and categories (section 6).
    groups = {}
    for c in cells.values():
        if c["complete"]:
            groups.setdefault(c["group"], []).append(c)
    for g, cs in groups.items():
        best = max(max(c["ll_S"], c["ll_B"]) for c in cs)
        if cs[0]["kind"] == "anchor" and not smoke:
            best = max(best, PHASEC_ANCHOR_BEST[cs[0]["n1"]])
        for c in cs:
            c["best"] = best
            c["group_size"] = len(cs)
            c["group_full"] = len(cs) == 3
            c["cat_S"] = category(c["rc_S"], c["ll_S"], c["ll_true"], best, c["tol"])
            c["cat_B"] = category(c["rc_B"], c["ll_B"], c["ll_true"], best, c["tol"])
            c["E1"] = c["rc_S"] == c["rc_B"] and c["cat_S"] == c["cat_B"]
            c["E2"] = abs(c["ll_B"] - c["ll_S"]) <= c["tol"]
            if c["kind"] == "anchor":
                c["E4"], c["E4_note"] = None, "anchor"
            elif c["cat_S"] == "CONV-FAILC3":
                c["E4"], c["E4_note"] = c["E1"], "SHIP CONV-FAILC3: E1 governs (reported)"
            else:
                c["E4"] = all(ll >= c["ll_true"] - c["tol"] for ll in c["bfgs_rc0_lls"])
                c["E4_note"] = ""
    return cells


def attach_driver(cells, gates, load):
    """Driver gate rows (latest per cell), the E3 byte check and outlier flags."""
    g = {}
    for r in gates:
        if r["cell_id"] not in g or int(r["run_index"]) >= int(g[r["cell_id"]]["run_index"]):
            g[r["cell_id"]] = r
    mism = []
    for cid, c in cells.items():
        d = g.get(cid)
        c["driver"] = d
        c["outlier_first"] = tbool(d["outlier_first"]) if d else None
        c["redone"] = tbool(d["redone"]) if d else None
        c["outlier_redo"] = tbool(d["outlier_redo"]) if d else None
        c["flagged"] = c["outlier_redo"] is True
        c["Q_agree"] = (fnum(d["dq_rel"]) <= Q_AGREE) if d and d["dq_rel"] not in ("", None) else None
        c["B_agree"] = (fnum(d["db_abs"]) <= B_AGREE) if d and d["db_abs"] not in ("", None) else None
        if not c["complete"]:
            continue
        if c["kind"] == "anchor":
            c["E3"] = None
        else:
            de3 = tbool(d["E3"]) if d else None
            c["E3"] = bool(c["E3_runs"]) and (de3 is not False)
        if c.get("tol_job") is not None and abs(c["tol_job"] - c["tol"]) > 1e-12 * c["tol"]:
            mism.append(f"{cid}: job tol {c['tol_job']} != 1e-6 * tobs")
        if d is None or d.get("cat_SHIP", "") == "":
            continue
        for key, mine in (("cat_SHIP", c["cat_S"]), ("cat_BFGS", c["cat_B"])):
            if d[key] != mine:
                mism.append(f"{cid}: {key} driver {d[key]} != analysis {mine}")
        for key in ("E1", "E2", "E4"):
            dv = d[key]
            mine = c[key]
            if dv in ("n/a", "") and mine is None:
                continue
            if tbool(dv) != mine:
                mism.append(f"{cid}: {key} driver {dv} != analysis {mine}")
        if c["kind"] == "dgp" and tbool(d["E3"]) is not None and tbool(d["E3"]) != c["E3"]:
            mism.append(f"{cid}: E3 driver {d['E3']} != analysis {c['E3']} (runs.csv endpoint fields)")
        if c["redone"] and c["attempt"] < 2:
            mism.append(f"{cid}: driver redid the cell but runs.csv has no later attempt")
        if (int(d["attempt_used"]) if d.get("attempt_used") else c["attempt"]) != c["attempt"]:
            mism.append(f"{cid}: driver attempt_used {d['attempt_used']} != latest runs.csv attempt {c['attempt']}")
    return mism


def cell_passes(c):
    """True/False once gated; None while ungated. E2, E3, the rc half of E1
    and E4 (where SHIP is not CONV-FAILC3) do not depend on the group's
    best-found LL, so they fail a cell at once (the driver stops there); the
    category half of E1 needs the full group (three starts)."""
    if not c["complete"]:
        return None
    if (not c["E2"]) or c["E3"] is False or c["rc_S"] != c["rc_B"] or (c["cat_S"] != "CONV-FAILC3" and c["E4"] is False):
        return False
    if not c.get("group_full"):
        return None
    return bool(c["E1"] and c["E4"] is not False)


def ea_status(cells, stage):
    cs = [c for c in cells.values() if c["stage"] == stage and c["complete"] and c.get("group_full")]
    if len(cs) < 3:
        return None
    return all(c["rc_B"] == 0 and c["cat_B"] == "CONV-GLOBAL" for c in cs)


# ---- outcomes (section 8) ------------------------------------------------
def outcomes(cells, state, expected, env_route, env_detail):
    res = {}
    stop_kind = state.get("stop_kind") if state.get("stopped") else None
    stop_reason = state.get("stop_reason") if state.get("stopped") else None
    n4 = state.get("n4_decision")
    for n1, stages in N1_STAGES.items():
        cs = [c for c in cells.values() if c["stage"] in stages]
        dgp = [c for c in cs if c["kind"] == "dgp"]
        o = {"n1": n1, "cells_run": len(cs), "cells_expected": sum(expected[s] for s in stages), "gm": None,
             "min_r": None, "note": ""}
        if n1 == 4 and n4 and not n4.get("included"):
            o["outcome"] = OUT_EXCLUDED
            o["note"] = f"N4 inclusion rule: {n4.get('reasons')} (free memory {n4.get('free_gb')} GB, single reading)"
            res[n1] = o
            continue
        fails = [c["cell_id"] for c in cs if cell_passes(c) is False]
        ea_fail = [s for s in stages if s in ANCHOR_STAGES and ea_status(cells, s) is False]
        if fails or ea_fail:
            o["outcome"] = OUT_NOTEQ
            o["note"] = "gate failures: " + ", ".join(fails + [f"EA {s}" for s in ea_fail])
            res[n1] = o
            continue
        missing = []
        for s in stages:
            got = [c for c in cs if c["stage"] == s and cell_passes(c) is True]
            if len(got) < expected[s]:
                missing.append(f"{s} {len(got)}/{expected[s]} cells gated")
            if s in ANCHOR_STAGES and ea_status(cells, s) is None:
                missing.append(f"EA {s} not evaluated")
        if missing:
            o["outcome"] = OUT_INCOMPLETE
            why = []
            if env_route:
                why.append(env_detail)
            if stop_kind:
                why.append(f"study stopped ({stop_kind}): {stop_reason}")
            if n1 == 4 and not n4:
                why.append("the N4 decision was never reached")
            o["note"] = "; ".join(missing + why)
            res[n1] = o
            continue
        rs = [c["r"] for c in dgp]
        o["gm"] = gmean(rs)
        o["min_r"] = min(rs)
        o["outcome"] = OUT_MATERIAL if (o["gm"] >= MATERIAL_GM and o["min_r"] >= CELL_FLOOR) else OUT_BELOW
        res[n1] = o
    return res


CELL_COLS = ["cell_id", "stage", "n1", "tobs", "harm", "seed_study", "seed_used", "qmult", "attempt", "cat_S", "cat_B",
             "rc_S", "rc_B", "it_S", "it_B", "ll_S", "ll_B", "ll_true", "best", "tol", "E1", "E2", "E3", "E4", "E4_note",
             "Q_agree", "B_agree", "med_cmlmt_S", "med_cmlmt_B", "r", "r_first_attempt", "r_eval", "r_chain", "ref_s", "outlier_first",
             "redone", "outlier_redo", "flagged"]


def write_cells(rdir, cells):
    with open(os.path.join(rdir, "cells.csv"), "w", newline="", encoding="ascii") as fh:
        w = csv.writer(fh)
        w.writerow(CELL_COLS)
        for cid in sorted(cells):
            c = cells[cid]
            w.writerow(["" if c.get(k) is None else (repr(c[k]) if isinstance(c[k], float) else c[k]) for k in CELL_COLS])


def analyse(rdir, smoke=False):
    state = read_state(rdir)
    pending, route, detail = env_stop_status(state, rdir)
    md_path = os.path.join(rdir, "analysis.md")
    if pending:
        with open(md_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("# T2 analysis (generated by analyze_t2.py -- do not edit)\n\n"
                     f"**ENVIRONMENTAL STOP PENDING.** {detail} (protocol section 7, R1). "
                     "No results file was read and no outcome is computed.\n")
        print(f"ENVIRONMENTAL STOP PENDING: {detail}. No results read.")
        return 4
    is_study = state.get("mode") in ("study", None)
    if smoke and is_study:
        msg = ("REFUSED: --smoke given for a study-mode results directory; the restriction follows the state's "
               "mode (re-check R2). No results file was read.")
        with open(md_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("# T2 analysis (generated by analyze_t2.py -- do not edit)\n\n" + msg + "\n")
        print(msg)
        return 6
    if is_study and not route:
        phase = study_state(state)
        if phase == "running":
            pend = " An integrity stop is pending its stage rerun (-IntegrityRerun), so it is not terminal." if state.get("stop_kind") == "integrity" and state.get("stopped") else ""
            msg = ("STUDY STILL RUNNING: the analysis step is reached only when the study is finished, halted, or "
                   "an environmental stop was declared unresumable (protocol section 7)." + pend + " No results file was read.")
            with open(md_path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write("# T2 analysis (generated by analyze_t2.py -- do not edit)\n\n" + msg + "\n")
            print(msg)
            return 6
    expected = EXPECTED_CELLS_SMOKE if smoke else EXPECTED_CELLS
    runs = read_csv(os.path.join(rdir, "runs.csv"))
    gates = read_csv(os.path.join(rdir, "gates.csv"))
    load = read_csv(os.path.join(rdir, "load.csv"))
    rows_by_cell, top, first_rows = latest_rows(runs)
    try:
        cells = build_cells(rows_by_cell, smoke)
        for cid, rows in first_rows.items():
            # Section 5 item 4: the first attempt's timing of a redone cell is reported only.
            ms = median([fnum(r["cmlmt_s"]) for r in rows if r["arm"] == "SHIP"])
            mb = median([fnum(r["cmlmt_s"]) for r in rows if r["arm"] == "BFGS"])
            if cid in cells and ms and mb:
                cells[cid]["r_first_attempt"] = ms / mb
    except AnalysisError as ex:
        print(f"ANALYSIS ERROR: {ex}")
        return 7
    mism = attach_driver(cells, gates, load)
    outs = outcomes(cells, state, expected, route, detail)
    write_cells(rdir, cells)

    L = ["# T2 analysis (generated by analyze_t2.py -- do not edit)", ""]
    L.append(f"Mode: {state.get('mode', '?')}{' (SMOKE: not study evidence)' if smoke or state.get('mode') == 'smoke' else ''}. "
             f"Run index per stage: {', '.join(f'{k} {v}' for k, v in sorted(top.items())) or 'none'}. "
             f"Budget used: {fmt((state.get('budget_used_s') or 0) / 60.0, '{:.1f}')} of 300 min.")
    if state.get("stopped"):
        L.append(f"Study halted ({state.get('stop_kind')}): {state.get('stop_reason')}")
    else:
        L.append("No stop rule fired.")
    if route:
        L.append(f"Environmental stop declared unresumable: {detail}.")
    n4 = state.get("n4_decision")
    if n4:
        L.append(f"N4 decision ({n4.get('time')}): {'INCLUDED' if n4.get('included') else 'EXCLUDED'}; free memory "
                 f"{n4.get('free_gb')} GB (single reading); N4 projection {n4.get('n4_proj_min')} min; ANCHOR4 projection "
                 f"{n4.get('a4_proj_min')} min; remaining budget {n4.get('remaining_min')} min."
                 + (f" Reasons: {n4.get('reasons')}" if n4.get("reasons") else ""))
    else:
        L.append("N4 decision: not reached.")
    L += ["", "## Outcome per n1 (protocol section 8)", "",
          "| n1 | outcome | cells gated / expected | geometric mean r | min r | note |", "|---|---|---|---|---|---|"]
    for n1, o in sorted(outs.items()):
        ng = len([c for c in cells.values() if c["n1"] == n1 and cell_passes(c) is not None])
        L.append(f"| {n1} | **{o['outcome']}** | {ng} / {o['cells_expected']} | {fmt(o['gm'])} | {fmt(o['min_r'])} | {o['note']} |")
    L += ["", f"Threshold: geometric mean of per-cell DGP ratios r >= {MATERIAL_GM:.2f} and no DGP cell r < {CELL_FLOOR:.2f}; "
          "r = median(SHIP CMLMT-call s) / median(BFGS CMLMT-call s), the latest attempt (load-outlier redo) of each cell.", ""]
    if mism:
        L += ["## DRIVER / ANALYSIS GATE MISMATCH", ""] + [f"- {m}" for m in mism] + [""]

    L += ["## Per-cell ratio distribution (reported)", "",
          "| stage | tobs | H | start | cells | r min | r median | r max | geo-mean r | eval ratio median | whole-chain geo-mean | flagged |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    keyf = lambda c: (c["stage"], c["tobs"], c["harm"], c["qmult"])
    for k in sorted({keyf(c) for c in cells.values() if c["complete"]}, key=lambda k: (k[0], k[1], k[2], float(k[3]))):
        cs = [c for c in cells.values() if c["complete"] and keyf(c) == k and c.get("r")]
        if not cs:
            continue
        rs = [c["r"] for c in cs]
        L.append(f"| {k[0]} | {k[1]} | {'oracle' if k[2] == 1 else 'static'} | {k[3]}x | {len(cs)} | {fmt(min(rs))} | "
                 f"{fmt(median(rs))} | {fmt(max(rs))} | {fmt(gmean(rs))} | {fmt(median([c['r_eval'] for c in cs]))} | "
                 f"{fmt(gmean([c['r_chain'] for c in cs if c.get('r_chain')]))} | {sum(1 for c in cs if c['flagged'])} |")
    L += ["", "## Reported, not gated (protocol section 8)", "",
          "| n1 | DGP geo-mean r | non-outlier cells geo-mean r (cells) | evaluation ratio geo-mean | whole-chain geo-mean | anchor r (1x / 10x / 0.1x) | Q-agree | B-agree |",
          "|---|---|---|---|---|---|---|---|"]
    for n1 in sorted(N1_STAGES):
        dg = [c for c in cells.values() if c["n1"] == n1 and c["kind"] == "dgp" and c["complete"] and c.get("r")]
        an = {c["qmult"]: c for c in cells.values() if c["n1"] == n1 and c["kind"] == "anchor" and c["complete"]}
        if not dg and not an:
            continue
        no = [c["r"] for c in dg if c["outlier_first"] is not True]
        allc = dg + list(an.values())
        L.append(f"| {n1} | {fmt(gmean([c['r'] for c in dg]))} | {fmt(gmean(no))} ({len(no)}) | "
                 f"{fmt(gmean([c['r_eval'] for c in dg if c.get('r_eval')]))} | {fmt(gmean([c['r_chain'] for c in dg if c.get('r_chain')]))} | "
                 f"{' / '.join(fmt(an[q]['r']) if q in an and an[q].get('r') else '-' for q in ('1', '10', '0.1'))} | "
                 f"{sum(1 for c in allc if c['Q_agree'])}/{len(allc)} | {sum(1 for c in allc if c['B_agree'])}/{len(allc)} |")
    L += ["", "## Categories and gates", "", "| stage | cells | SHIP categories | BFGS categories | E1 | E2 | E3 | E4 | EA |", "|---|---|---|---|---|---|---|---|---|"]
    for s in ["N2", "N3", "ANCHOR3", "N4", "ANCHOR4"]:
        cs = [c for c in cells.values() if c["stage"] == s and c["complete"] and c.get("group_full")]
        if not cs:
            continue
        cnt = lambda key: ", ".join(f"{v} {sum(1 for c in cs if c[key] == v)}" for v in sorted({c[key] for c in cs}))
        ok = lambda key: f"{sum(1 for c in cs if c[key] is True)}/{len(cs)}" if any(c[key] is not None for c in cs) else "n/a"
        ea = ea_status(cells, s) if s in ANCHOR_STAGES else None
        L.append(f"| {s} | {len(cs)} | {cnt('cat_S')} | {cnt('cat_B')} | {ok('E1')} | {ok('E2')} | {ok('E3')} | {ok('E4')} | "
                 f"{'n/a' if s not in ANCHOR_STAGES else ('PASS' if ea else ('FAIL' if ea is False else 'not evaluated'))} |")
    rep = [c for c in cells.values() if c["complete"] and c.get("group_full") and c["cat_S"] != "CONV-GLOBAL"]
    if rep:
        L += ["", "Cells where SHIP is not CONV-GLOBAL (reported, protocol section 6):", ""]
        L += [f"- {c['cell_id']}: SHIP {c['cat_S']}, BFGS {c['cat_B']}, E1 {c['E1']}" for c in sorted(rep, key=lambda c: c["cell_id"])]
    L += ["", "## Load record", ""]
    ev = {}
    for r in load:
        ev[r["event"]] = ev.get(r["event"], 0) + 1
    L.append("Events in load.csv: " + (", ".join(f"{k} {v}" for k, v in sorted(ev.items())) or "none") + ".")
    redos = sorted(c["cell_id"] for c in cells.values() if c["redone"])
    L.append(f"Load-outlier redos: {len(redos)}{(' (' + ', '.join(redos) + ')') if redos else ''}; flagged cells (redo also an outlier): "
             f"{sum(1 for c in cells.values() if c['flagged'])}.")
    if redos:
        L += ["", "First-attempt timing of redone cells (reported only; the redo's timing enters r, section 5 item 4):", "",
              "| cell | r first attempt | r used (redo) | redo also an outlier |", "|---|---|---|---|"]
        L += [f"| {cid} | {fmt(cells[cid].get('r_first_attempt'))} | {fmt(cells[cid].get('r'))} | {cells[cid]['flagged']} |" for cid in redos]
    stops = state.get("env_stops") or []
    if isinstance(stops, dict):
        stops = [stops]
    L.append(f"Environmental stops resumed: {len(stops)}" + ("" if not stops else " (" + "; ".join(f"{s.get('started')} to {s.get('cleared')}" for s in stops) + ")") + ".")
    with open(md_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    for n1, o in sorted(outs.items()):
        print(f"n1={n1}: {o['outcome']}")
    if mism:
        print("DRIVER/ANALYSIS GATE MISMATCH:\n  " + "\n  ".join(mism))
        return 5
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--smoke", action="store_true", help="smoke stand-in grid (3 cells per stage); never study evidence")
    a = ap.parse_args(argv)
    return analyse(a.results, a.smoke)


if __name__ == "__main__":
    sys.exit(main())
