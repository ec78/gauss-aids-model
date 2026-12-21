"""PR-202 D5 analysis, run ONCE over all outputs (protocol
dev/PR202_STABILITY_D2_PROTOCOL.md v1, sections 6, 8.3 and 10).

Computes gates G1-G4 and the G6 description from the per-seed outputs of
run_d5.ps1 / d5_g6.e, plus every "separately reported" item of section 10,
and the 200-seed sweep artifact of design section 7.5 (seeds 1-200 = dev
run 1-30 + H1 31-200). G5 is evidence outside the outputs (git diff, the
source suite) and is recorded in RESULTS.md from out/g5_*.txt.

    python -I d5_analyze.py          (from this directory)

Writes (refuses to overwrite) out/analysis/:
  d5_summary.json, d5_tables.md, sweep_200.csv, sweep_200_report.md
Exit 1 on an integrity error (never on a gate failure: a gate failure is a
result).
"""
import csv
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
from d5_lib import (SETS, MODELS, CRIT_TOL, G2_CEILING, DEV_L, IntegrityError, load_set, parse_file,
                    population, signals, clopper_pearson, check_constants, bit_identical)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
ANA = os.path.join(OUT, "analysis")
STATUS_LABELS = {0: "0 ok", 1: "1 NOT-CONVERGED", 2: "2 INVALID-RESULT", 3: "3 INVALID-CRITERION", 4: "4 DOMINATED",
                 5: "5 MULTIPLE-SOLUTIONS", 6: "6 CAUTION", 7: "7 NOT-ITERATED", 8: "8 PROBE-FAILED"}


def rate(x, n):
    lo, hi = clopper_pearson(x, n)
    return {"x": x, "n": n, "rate": (x / n if n else None), "cp95": [lo, hi]}


def fmt_rate(r):
    if not r["n"]:
        return f"{r['x']}/0"
    return f"{r['x']}/{r['n']} = {100 * r['rate']:.1f}% (CP95 {100 * r['cp95'][0]:.1f}-{100 * r['cp95'][1]:.1f}%)"


def read_runlog(mode, q):
    path = os.path.join(OUT, mode, f"runlog_m{q}.csv")
    out = {}
    if os.path.exists(path):
        with open(path) as fh:
            for row in csv.reader(fh):
                if row:
                    out[int(row[1])] = (row[2], float(row[3]))
    return out


def read_a1(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("A1ROW,"):
                q, s, c, it, b = map(int, line.strip().split(",")[1:])
                out[(q, s)] = (c, it, b)
    return out


def integrity(sets, a1):
    """Integrity checks over every held-out record. Returns a list of problems."""
    probs = []
    for mode, recs in sets.items():
        for (q, s), r in recs.items():
            tag = f"{mode} m{q} seed {s}"
            if not check_constants(r):
                probs.append(f"{tag}: constants differ from protocol section 4.5")
            if r["rngCd"] != 1 or r["rngMs"] != 1:
                probs.append(f"{tag}: caller RNG changed by a call")
            a = r["arms"][0]
            if a["converged"] != r["converged"] or a["iterations"] != r["iterations"]:
                probs.append(f"{tag}: multi-start arm 1 conv/iter differs from the caller fit")
            if r["applicable"] != 1 or r["outsideEvidence"] != 0 or r["cApplicable"] != 1 or r["cOutsideEvidence"] != 0:
                probs.append(f"{tag}: applicable/outsideEvidence not 1/0 at the evidence configuration")
            if r["startStable"] not in (0, 1):
                probs.append(f"{tag}: startStable not 0/1")
            if mode == "H1":
                ref = a1.get((q, s))
                mine = (int(r["converged"]), int(r["iterations"]), int(r["bucket"]))
                if ref != mine:
                    probs.append(f"{tag}: caller fit {mine} differs from A1 {ref}")
    return probs


def g1_block(recs):
    """G1 for one set and one model."""
    sw = [r for r in recs if r["pop"] == "SW"]
    uo = [r for r in recs if r["pop"] == "UO"]
    undetected = [int(r["seed"]) for r in sw if r["startStable"] == 1]
    conv = [r for r in recs if r["converged"] == 1 and r["bsErr"] is not None]
    bw = [r for r in conv if r["bsErr"] > 1.0]
    bc = [r for r in conv if r["bsErr"] <= 1.0]
    per = []
    for r in sw:
        per.append({"seed": int(r["seed"]), "startStable": int(r["startStable"]), "status": int(r["status"]),
                    "label": r["msLabel"], "signals": signals(r), "probeGap": r["probeGap"],
                    "pfErr": r["pfErr"], "bsErr": r["bsErr"]})
    sig_counts = {}
    for p in per:
        for sg in p["signals"]:
            sig_counts[sg] = sig_counts.get(sg, 0) + 1
    return {
        "pass": len(undetected) == 0,
        "SW_detected": rate(sum(1 for r in sw if r["startStable"] == 0), len(sw)),
        "SW_undetected_seeds": undetected,
        "SW_signal_counts": sig_counts,
        "SW_seeds": per,
        "UO_detected": rate(sum(1 for r in uo if r["startStable"] == 0), len(uo)),
        "UO_seeds": [{"seed": int(r["seed"]), "startStable": int(r["startStable"]), "label": r["msLabel"],
                      "probeGap": r["probeGap"], "bsErr": r["bsErr"], "pfErr": r["pfErr"]} for r in uo],
        "bucket_wrong_flagged": rate(sum(1 for r in bw if r["startStable"] == 0), len(bw)),
        "bucket_correct_flagged": rate(sum(1 for r in bc if r["startStable"] == 0), len(bc)),
    }


def quantiles(xs):
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return None
    q = statistics.quantiles(xs, n=20, method="inclusive") if len(xs) > 1 else [xs[0]] * 19
    return {"n": len(xs), "min": xs[0], "p05": q[0], "p25": q[4], "median": statistics.median(xs),
            "p75": q[14], "p95": q[18], "max": xs[-1]}


def analyze(out_dir=OUT, a1_path=None):
    sets = {m: load_set(out_dir, m) for m in ("H1", "H2")}
    dev = load_set(out_dir, "dev")
    det = load_set(out_dir, "det")
    a1 = read_a1(a1_path or os.path.join(out_dir, "a1_console.txt"))
    for recs in list(sets.values()) + [dev, det]:
        for r in recs.values():
            r["pop"] = population(r)
    probs = integrity(sets, a1)
    lm = [(m, q, s) for m, recs in sets.items() for (q, s), r in recs.items() if r["pop"] == "LM"]

    res = {"integrity_problems": probs, "label_missing": lm, "critTol": CRIT_TOL, "gates": {}, "reported": {}}

    # ---------------- G1 ----------------
    g1 = {}
    for m in ("H1", "H2"):
        for q in (0, 1):
            recs = [r for (qq, _), r in sorted(sets[m].items()) if qq == q]
            g1[f"{m} {MODELS[q]}"] = g1_block(recs)
    res["gates"]["G1"] = {"pass": all(b["pass"] for b in g1.values()), "blocks": g1}

    # ---------------- G2 ----------------
    g2 = {}
    for q in (0, 1):
        cc = {m: [r for (qq, _), r in sorted(sets[m].items()) if qq == q and r["pop"] == "CC"] for m in ("H1", "H2")}
        allcc = cc["H1"] + cc["H2"]
        fa = sum(1 for r in allcc if r["startStable"] == 0)
        pooled = rate(fa, len(allcc))
        g2[MODELS[q]] = {
            "pass": pooled["n"] > 0 and pooled["rate"] <= G2_CEILING,
            "pooled": pooled,
            "per_set": {m: rate(sum(1 for r in cc[m] if r["startStable"] == 0), len(cc[m])) for m in cc},
            "flagged_seeds": [{"set": r["mode"], "seed": int(r["seed"]), "status": int(r["status"]),
                               "label": r["msLabel"], "signals": signals(r), "probeGap": r["probeGap"]}
                              for r in allcc if r["startStable"] == 0],
        }
    res["gates"]["G2"] = {"pass": all(b["pass"] for b in g2.values()), "ceiling": G2_CEILING, "models": g2}

    # ---------------- G3 ----------------
    g3 = {}
    for q in (0, 1):
        nc = [r for m in ("H1", "H2") for (qq, _), r in sorted(sets[m].items()) if qq == q and r["pop"] == "NC"]
        bad = [(r["mode"], int(r["seed"])) for r in nc
               if not (r["status"] == 1 and r["cStatus"] == 1 and r["startStable"] == 0)]
        g3[MODELS[q]] = {"n": len(nc), "failures": bad}
    res["gates"]["G3"] = {"pass": all(not b["failures"] for b in g3.values()), "models": g3}

    # ---------------- G4 ----------------
    g4 = []
    for (q, s), r in sorted(det.items()):
        src = "H1" if s <= 200 else "H2"
        diffs = bit_identical(sets[src][(q, s)], r)
        rng = r["rngCd"] == 1 and r["rngMs"] == 1 and sets[src][(q, s)]["rngCd"] == 1 and sets[src][(q, s)]["rngMs"] == 1
        g4.append({"model": MODELS[q], "seed": s, "identical": not diffs, "diffs": diffs, "rngUnchanged": rng})
    res["gates"]["G4"] = {"pass": len(g4) == 12 and all(x["identical"] and x["rngUnchanged"] for x in g4),
                          "reruns": g4,
                          "rng_all_calls_unchanged": all(r["rngCd"] == 1 and r["rngMs"] == 1
                                                         for recs in sets.values() for r in recs.values())}

    # ---------------- G6 ----------------
    g6 = {}
    for q in (0, 1):
        path = os.path.join(out_dir, "g6", f"m{q}_s0.txt")
        if os.path.exists(path):
            r = parse_file(path, "g6", q, 0)
            g6[MODELS[q]] = {k: r[k] for k in ("converged", "iterations", "finalErr", "status", "startStable",
                                               "nConverged", "nValid", "nClusters", "dominated", "critUser",
                                               "critBest", "critGap", "bestSource", "probeRun", "probeValid",
                                               "probeNEligible", "probeCrit", "probeGap", "outsideEvidence",
                                               "cStatus", "cTailRatio", "cIterFrac", "cHistoryCaution",
                                               "cIterFracCaution", "tFit", "tCheap", "tMulti", "rngCd", "rngMs")}
            g6[MODELS[q]]["msLabel"] = r["msLabel"]
            g6[MODELS[q]]["cdLabel"] = r["cdLabel"]
            g6[MODELS[q]]["arms"] = r["arms"]
        else:
            g6[MODELS[q]] = None
    res["gates"]["G6"] = {"binding": False, "models": g6}

    # ---------------- separately reported ----------------
    rep = {}
    for q in (0, 1):
        allr = [r for m in ("H1", "H2") for (qq, _), r in sorted(sets[m].items()) if qq == q]
        pops = {}
        for pop in ("NC", "SW", "UO", "CC", "LM"):
            pr = [r for r in allr if r["pop"] == pop]
            cheap = {}
            multi = {}
            for r in pr:
                cheap[STATUS_LABELS[int(r["cStatus"])]] = cheap.get(STATUS_LABELS[int(r["cStatus"])], 0) + 1
                multi[STATUS_LABELS[int(r["status"])]] = multi.get(STATUS_LABELS[int(r["status"])], 0) + 1
            per_set = {m: sum(1 for r in pr if r["mode"] == m) for m in ("H1", "H2")}
            pops[pop] = {
                "n": len(pr), "per_set": per_set,
                "cheap_status": cheap, "multi_status": multi,
                "cheap_caution": sum(1 for r in pr if r["cStatus"] != 0),
                "probeGap": quantiles([r["probeGap"] for r in pr]) if pop in ("CC", "UO", "SW") else None,
                "probe_failed": sum(1 for r in pr if r["probeRun"] == 1 and r["probeValid"] == 0),
                "probe_run": sum(1 for r in pr if r["probeRun"] == 1),
                "tMulti": quantiles([r["tMulti"] for r in pr]),
            }
        cc = [r for r in allr if r["pop"] == "CC"]
        pops["CC"]["in_margin_0.0344_0.12"] = sorted((r["mode"], int(r["seed"]), r["probeGap"]) for r in cc
                                                     if r["probeGap"] is not None and DEV_L < r["probeGap"] <= CRIT_TOL)
        rep[MODELS[q]] = pops
    res["reported"]["populations"] = rep

    # ---------------- cost ----------------
    cost = {}
    tot = 0.0
    over900 = []
    for m in ("H1", "H2", "det", "dev"):
        for q in (0, 1):
            log = read_runlog(m, q)
            secs = [v[1] for v in log.values()]
            tot_m = sum(secs)
            if m in ("H1", "H2", "det"):
                tot += tot_m
            over900 += [(m, MODELS[q], s, v[1]) for s, v in log.items() if v[1] > 900]
            cost[f"{m} {MODELS[q]}"] = {"jobs": len(secs), "wall_s": round(tot_m, 1),
                                        "median_s": (round(statistics.median(secs), 2) if secs else None),
                                        "max_s": (round(max(secs), 2) if secs else None)}
    for q in (0, 1):
        for conv in (0, 1):
            ts = [r["tMulti"] for m in ("H1", "H2") for (qq, _), r in sets[m].items()
                  if qq == q and r["converged"] == conv]
            cost[f"tMulti {MODELS[q]} converged={conv}"] = quantiles(ts)
    cost["held_out_plus_det_wall_h"] = round(tot / 3600, 3)
    cost["seeds_over_900s"] = over900
    res["reported"]["cost"] = cost
    return res, sets, dev


def write_sweep(dev, sets, path_csv, path_md):
    """Design section 7.5 sweep artifact: seeds 1-200, both models."""
    cols = ["model", "seed", "set", "converged", "iterations", "baseBucket", "bsErr", "pfErr", "population",
            "cheapStatus", "cheapLabel", "multiStatus", "multiLabel", "startStable", "dominated", "nClusters",
            "nValid", "critGap", "probeValid", "probeGap", "tMulti"]
    rows = []
    for q in (0, 1):
        for s in range(1, 201):
            r = dev[(q, s)] if s <= 30 else sets["H1"][(q, s)]
            rows.append([MODELS[q], s, "dev" if s <= 30 else "H1", int(r["converged"]), int(r["iterations"]),
                         ["never-converged", "converged-but-wrong", "converged-correctly"][int(r["bucket"])],
                         r["bsErr"], r["pfErr"], r["pop"], int(r["cStatus"]), r["cdLabel"], int(r["status"]),
                         r["msLabel"], int(r["startStable"]), r["dominated"], r["nClusters"], r["nValid"],
                         r["critGap"], r["probeValid"], r["probeGap"], r["tMulti"]])
    with open(path_csv, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(cols)
        for row in rows:
            wr.writerow(["." if v is None else (repr(v) if isinstance(v, float) else v) for v in row])
    lines = ["# PR-202 D5: 200-seed sweep with stability columns (design section 7.5)", "",
             "Seeds 1-200, `_quaidsSyntheticDGP(3000, seed, q, 1)`, `maxiter = 100`, `err = 1e-4`, "
             "`homogenous = 1`, `relax = 1` (the Milestone 12 sweep configuration). Seeds 1-30 come from the "
             "D5 equivalence run (dev), 31-200 from H1. Per-seed rows: `sweep_200.csv`.", ""]
    for q in (0, 1):
        sub = [r for r in rows if r[0] == MODELS[q]]
        lines += [f"## {MODELS[q]}", "", "| sweep bucket | n | startStable = 1 | startStable = 0 | cheap NO-CAUTION |",
                  "|---|---:|---:|---:|---:|"]
        for b in ("never-converged", "converged-but-wrong", "converged-correctly"):
            br = [r for r in sub if r[5] == b]
            lines.append(f"| {b} | {len(br)} | {sum(1 for r in br if r[13] == 1)} | {sum(1 for r in br if r[13] == 0)} | "
                         f"{sum(1 for r in br if r[9] == 0)} |")
        lines += ["", "| population (protocol section 6) | n | startStable = 1 | startStable = 0 |", "|---|---:|---:|---:|"]
        for p in ("NC", "SW", "UO", "CC", "LM"):
            pr = [r for r in sub if r[8] == p]
            lines.append(f"| {p} | {len(pr)} | {sum(1 for r in pr if r[13] == 1)} | {sum(1 for r in pr if r[13] == 0)} |")
        lines += ["", "| multi-start status | n |", "|---|---:|"]
        for st in sorted({r[11] for r in sub}):
            lines.append(f"| {STATUS_LABELS[st]} | {sum(1 for r in sub if r[11] == st)} |")
        lines.append("")
    with open(path_md, "w") as fh:
        fh.write("\n".join(lines))


def tables(res):
    L = ["# PR-202 D5 analysis tables (generated by d5_analyze.py)", ""]
    L.append(f"Integrity problems: {len(res['integrity_problems'])}; label-missing seeds: {res['label_missing']}")
    for p in res["integrity_problems"]:
        L.append(f"- {p}")
    g = res["gates"]
    L += ["", f"## G1 detection: {'PASS' if g['G1']['pass'] else 'FAIL'}", "",
          "| set, model | SW detected | undetected SW seeds | signals (SW seeds showing each) | UO detected | bucket-wrong flagged | bucket-correct flagged |",
          "|---|---|---|---|---|---|---|"]
    for k, b in g["G1"]["blocks"].items():
        L.append(f"| {k} | {fmt_rate(b['SW_detected'])} | {b['SW_undetected_seeds'] or 'none'} | "
                 f"{b['SW_signal_counts']} | {fmt_rate(b['UO_detected'])} | {fmt_rate(b['bucket_wrong_flagged'])} | "
                 f"{fmt_rate(b['bucket_correct_flagged'])} |")
    for k, b in g["G1"]["blocks"].items():
        L += ["", f"### {k}: SW seeds", "", "| seed | startStable | status | signals | probeGap | pfErr | bsErr |",
              "|---:|---:|---|---|---:|---:|---:|"]
        for p in b["SW_seeds"]:
            L.append(f"| {p['seed']} | {p['startStable']} | {p['label']} | {', '.join(p['signals'])} | "
                     f"{p['probeGap'] if p['probeGap'] is None else round(p['probeGap'], 4)} | {p['pfErr']:.3f} | {p['bsErr']:.3f} |")
        L += ["", f"{k}: UO seeds (known limitation, not gated): "
              + (", ".join(f"{u['seed']} (startStable {u['startStable']}, {u['label']}, gap "
                           f"{'.' if u['probeGap'] is None else round(u['probeGap'], 4)})" for u in b["UO_seeds"]) or "none")]
    L += ["", f"## G2 false alarm (ceiling {100 * g['G2']['ceiling']:.0f}%, point estimate): "
              f"{'PASS' if g['G2']['pass'] else 'FAIL'}", "",
          "| model | H1 u H2 (gated) | H1 | H2 |", "|---|---|---|---|"]
    for k, b in g["G2"]["models"].items():
        L.append(f"| {k} | {fmt_rate(b['pooled'])} {'PASS' if b['pass'] else 'FAIL'} | {fmt_rate(b['per_set']['H1'])} | "
                 f"{fmt_rate(b['per_set']['H2'])} |")
    for k, b in g["G2"]["models"].items():
        L.append(f"- {k} flagged CC seeds: " + (", ".join(
            f"{f['set']} {f['seed']} ({f['label']}; {', '.join(f['signals'])}; gap "
            f"{'.' if f['probeGap'] is None else round(f['probeGap'], 4)})" for f in b["flagged_seeds"]) or "none"))
    L += ["", f"## G3 non-convergence: {'PASS' if g['G3']['pass'] else 'FAIL'}", ""]
    for k, b in g["G3"]["models"].items():
        L.append(f"- {k}: {b['n']} NC seeds; failures {b['failures'] or 'none'}")
    L += ["", f"## G4 determinism: {'PASS' if g['G4']['pass'] else 'FAIL'}", ""]
    for x in g["G4"]["reruns"]:
        L.append(f"- {x['model']} seed {x['seed']}: identical {x['identical']}, caller RNG unchanged {x['rngUnchanged']}"
                 + (f"; diffs {x['diffs']}" if x["diffs"] else ""))
    L.append(f"- caller RNG unchanged round every held-out call: {g['G4']['rng_all_calls_unchanged']}")
    L += ["", "## G6 real data (Blanciforti86; descriptive, not binding)", ""]
    for k, b in g["G6"]["models"].items():
        if b is None:
            L.append(f"- {k}: not run")
            continue
        L.append(f"- {k}: caller converged {b['converged']} in {b['iterations']} iterations; multi-start "
                 f"{b['msLabel']} (startStable {b['startStable']}, nValid {b['nValid']}, nClusters {b['nClusters']}, "
                 f"critGap {b['critGap']}, probeValid {b['probeValid']} with {b['probeNEligible']} eligible, "
                 f"probeGap {b['probeGap']}); cheap {b['cdLabel']} (tailRatio {b['cTailRatio']}, iterFrac {b['cIterFrac']}); "
                 f"wall fit {b['tFit']} s, cheap {b['tCheap']} s, multi {b['tMulti']} s")
    L += ["", "## Separately reported (not gated)", ""]
    for k, pops in res["reported"]["populations"].items():
        L += [f"### {k}", "", "| population | n (H1/H2) | cheap-tier status | multi-start status | probe failed / run | probeGap distribution |",
              "|---|---|---|---|---|---|"]
        for p, d in pops.items():
            pg = d["probeGap"]
            pgs = "-" if not pg else (f"min {pg['min']:.4g}, p25 {pg['p25']:.4g}, median {pg['median']:.4g}, "
                                      f"p75 {pg['p75']:.4g}, p95 {pg['p95']:.4g}, max {pg['max']:.4g} (n {pg['n']})")
            L.append(f"| {p} | {d['n']} ({d['per_set']['H1']}/{d['per_set']['H2']}) | {d['cheap_status']} | "
                     f"{d['multi_status']} | {d['probe_failed']}/{d['probe_run']} | {pgs} |")
        L += ["", f"CC seeds with probeGap in (0.0344, 0.12]: {len(pops['CC']['in_margin_0.0344_0.12'])} "
                  f"{[(m, s, round(x, 4)) for m, s, x in pops['CC']['in_margin_0.0344_0.12']]}", ""]
    c = res["reported"]["cost"]
    L += ["## Cost (descriptive)", "", "| run | jobs | wall s | median s/job | max s/job |", "|---|---:|---:|---:|---:|"]
    for k, v in c.items():
        if isinstance(v, dict) and "jobs" in v:
            L.append(f"| {k} | {v['jobs']} | {v['wall_s']} | {v['median_s']} | {v['max_s']} |")
    for k, v in c.items():
        if k.startswith("tMulti") and v:
            L.append(f"- {k}: median {v['median']:.2f} s, p95 {v['p95']:.2f} s, max {v['max']:.2f} s (n {v['n']})")
    L.append(f"- held-out + determinism wall: {c['held_out_plus_det_wall_h']} h; seeds over 900 s: {c['seeds_over_900s'] or 'none'}")
    return "\n".join(L) + "\n"


def main():
    os.makedirs(ANA, exist_ok=True)
    targets = [os.path.join(ANA, f) for f in ("d5_summary.json", "d5_tables.md", "sweep_200.csv", "sweep_200_report.md")]
    if any(os.path.exists(t) for t in targets):
        print("D5 analysis outputs already exist -- the analysis runs once. STOP.")
        return 1
    try:
        res, sets, dev = analyze()
    except IntegrityError as e:
        print(f"D5 ANALYSIS INTEGRITY ERROR: {e}")
        return 1
    with open(targets[0], "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    txt = tables(res)
    with open(targets[1], "w") as fh:
        fh.write(txt)
    write_sweep(dev, sets, targets[2], targets[3])
    print(txt)
    return 1 if res["integrity_problems"] else 0


if __name__ == "__main__":
    sys.exit(main())
