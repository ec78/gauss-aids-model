"""Assertions for test_runner_smoke.ps1 (run that first). Smoke block only.
Protocol dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md v2.3; review P3 findings
2, 3, 4, 12 and nit 18 are sections 12-16.

    python -I check_runner_smoke.py

Prints one PASS/FAIL line per check and ALL N CHECKS PASSED / N CHECKS FAILED.
"""
import csv
import glob
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import a2_lib as L  # noqa: E402
import a2_analyze as A  # noqa: E402

results = []


def check(name, cond):
    results.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name)


def p(*a):
    return os.path.join(HERE, *a)


def rd(path):
    """Console captures: PowerShell 5's *> writes UTF-16 LE with a BOM."""
    with open(path, "rb") as fh:
        b = fh.read()
    if b[:2] in (bytes([255, 254]), bytes([254, 255])):
        return b.decode("utf-16", errors="replace")
    return b.decode("utf-8", errors="replace")


def rows(path):
    with open(path, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def reps(root, name="k2_b1.txt"):
    return {int(x["rep"]["r"]): x for x in L.parse_block(p(root, "smoke", name), "smoke")[1]}


def same(a, b, skip_wb=False):
    d = L.bit_identical(a, b)
    if skip_wb:
        d = [x for x in d if not x.startswith(("WB", "WBV"))]
    return not d


summary = {(r["scenario"], r["step"]): int(r["exitCode"]) for r in rows(p("outtest_summary.csv"))}

# 1. clean
c2 = reps("outtest_clean")
check("clean: k2 block complete, r 1..5", sorted(c2) == [1, 2, 3, 4, 5])
check("clean: every caller rndseed check unchanged", all(x["rep"]["rngMvp"] == 1 and x["rep"]["rngCov"] == 1 and x["rep"]["rngWb"] == 1 for x in c2.values()))
check("clean: one segment, no aborts", len(rows(p("outtest_clean", "smoke", "aborts.csv"))) == 0)
c8 = reps("outtest_clean", "k8_b1.txt")
check("clean: k8 (D22) has 100 clusters and the CR flag", all(x["rep"]["nClust"] == 100 and x["rep"]["swAvailable"] == x["rep"]["swAvailCR"] for x in c8.values()))
pb1 = L.parse_pb(p("outtest_clean", "smoke", "pb", "k2_r1.txt"), "smoke")
check("clean: PB k2 r1 has 20 replicates and RNG unchanged", len(pb1[1]) == 20 and pb1[2] == 1)

# 2. reproduced abort in the MVP fit of r 3
am = reps("outtest_abortmvp")
ab = rows(p("outtest_abortmvp", "smoke", "aborts.csv"))
check("abortmvp: aborts.csv records (main, k 2, r 3, phase 1, 91)", [(a["part"], a["k"], a["r"], a["phase"], a["code"]) for a in ab] == [("main", "2", "3", "1", "91")])
rl = rows(p("outtest_abortmvp", "smoke", "runlog.csv"))
check("abortmvp: job DIED, isolated rerun DIED (reproduced), continuation DONE", [(r["kind"], r["result"]) for r in rl] == [("job", "DIED"), ("iso", "DIED"), ("job", "DONE")])
x3 = am[3]["rep"]
check("abortmvp: r 3 recorded ok = 0, status 91 ABORT, forced, no WB fit (status 99)", x3["ok"] == 0 and x3["status"] == 91 and x3["forcedMvp"] == 1 and x3["wbStatus"] == 99)
check("abortmvp: r 1, 2, 4, 5 equal the clean run on the compared fields", all(same(am[r], c2[r]) for r in (1, 2, 4, 5)))
check("abortmvp: block file complete with r 1..5", sorted(am) == [1, 2, 3, 4, 5])

# 3. reproduced abort in the WB fit of r 2
aw = reps("outtest_abortwb")
check("abortwb: aborts.csv records (main, 2, r 2, phase 2, 91)", [(a["r"], a["phase"], a["code"]) for a in rows(p("outtest_abortwb", "smoke", "aborts.csv"))] == [("2", "2", "91")])
check("abortwb: r 2 main-fit record equal to clean (written before the WB fit)", same(aw[2], c2[2], skip_wb=True))
check("abortwb: r 2 WB failed replicate (wbOk 0, status 91)", aw[2]["rep"]["wbOk"] == 0 and aw[2]["rep"]["wbStatus"] == 91)
check("abortwb: other replications equal the clean run", all(same(aw[r], c2[r]) for r in (1, 3, 4, 5)))

# 4. hang -> per-fit watchdog -> TIMEOUT
hg = reps("outtest_hang")
rlh = rows(p("outtest_hang", "smoke", "runlog.csv"))
check("hang: job TIMEOUT, isolated rerun TIMEOUT, continuation DONE", [(r["kind"], r["result"]) for r in rlh] == [("job", "TIMEOUT"), ("iso", "TIMEOUT"), ("job", "DONE")])
check("hang: r 4 recorded status 92 TIMEOUT, ok = 0", hg[4]["rep"]["status"] == 92 and hg[4]["rep"]["ok"] == 0)
check("hang: other replications equal the clean run", all(same(hg[r], c2[r]) for r in (1, 2, 3, 5)))

# 5. PB abort at replicate 5 (stream replay)
pa = L.parse_pb(p("outtest_pbabort", "smoke", "pb", "k2_r1.txt"), "smoke")
check("pbabort: aborts.csv records b 5 as 91 in both PB jobs (the hook keys on b)", [(a["part"], a["r"], a["unit"], a["code"]) for a in rows(p("outtest_pbabort", "smoke", "aborts.csv"))] == [("pb", "5", "r1", "91"), ("pb", "5", "r2", "91")])
check("pbabort: replicate 5 ok = 0 status 91, 20 replicates, RNG unchanged", pa[1][4]["ok"] == 0 and pa[1][4]["status"] == 91 and len(pa[1]) == 20 and pa[2] == 1)
diff_pb = [b for b in range(20) if b != 4 and any(u != v for c, u, v in zip(L.PB_COLS, pa[3][b], pb1[3][b]) if not L.excluded(c))]
check("pbabort: replicates 1-4 and 6-20 identical to the clean PB (identical resamples after the replay)", diff_pb == [])
check("pbabort: PB r 2 also complete", len(L.parse_pb(p("outtest_pbabort", "smoke", "pb", "k2_r2.txt"), "smoke")[1]) == 20)

# 6. resume after the runner was killed
rs = reps("outtest_resume", "k8_b1.txt")
parts = glob.glob(p("outtest_resume", "smoke", "partial", "k8_main_b1.*.txt"))
check("resume: a partial file was collected from the stopped segment", len(parts) == 1)
pr = {int(x["rep"]["r"]): x for x in L.parse_block(parts[0], "smoke", require_done=False)[1]} if parts else {}
check("resume: the partial file has at least 2 whole replications", len(pr) >= 2)
check("resume: the rerun block equals the clean k8 block on the compared fields", sorted(rs) == [1, 2, 3, 4, 5] and all(same(rs[r], c8[r]) for r in rs))
check("resume: the earlier copy is kept (wall times of the partial rows)", all(rs[r]["_tokens"]["MAIN"] == pr[r]["_tokens"]["MAIN"] for r in pr))
check("resume: console reports RESUME OK", "RESUME OK" in rd(p("outtest_logs", "resume.restart.console.txt")))

# 7. integrity accounting
ig = rows(p("outtest_integ", "smoke", "integrity.csv"))
check("integ: fail1 exit 3 (non-reproducing abort = integrity failure)", summary[("integ", "fail1")] == 3)
check("integ: blocked while the failure is open", summary[("integ", "blocked")] != 0 and "open integrity failure" in rd(p("outtest_logs", "integ.blocked.console.txt")))
check("integ: retire moved the design with REASON.txt", summary[("integ", "retire")] == 0 and os.path.exists(p("outtest_integ", "smoke", "retired_1_k2", "REASON.txt")))
check("integ: clean rerun after retire equals the clean block", summary[("integ", "rerun")] == 0 and all(same(reps("outtest_integ")[r], c2[r]) for r in c2))
check("integ: fail2 exit 3; two entries recorded", summary[("integ", "fail2")] == 3 and len(ig) == 2)
check("integ: then STOPPED-INTEGRITY, the runner refuses", summary[("integ", "stopped")] != 0 and "STOPPED-INTEGRITY" in rd(p("outtest_logs", "integ.stopped.console.txt")))

# 8. seed guards
check("guard: runner refuses a block outside the mode", summary[("guard", "runner")] != 0 and "SEED GUARD" in rd(p("outtest_logs", "guard.runner.console.txt")))
check("guard: the job refuses r 6..10 in smoke before generating data", "SEED GUARD" in rd(p("outtest_logs", "guard.job.console.txt")) and not os.path.exists(p("outtest_guard", "smoke", "k2_bad.txt")))

# 9. study modes refused now
check("study: dev without -StudyRun refused", summary[("study", "nostudyrun")] != 0 and "pass -StudyRun" in rd(p("outtest_logs", "study.nostudyrun.console.txt")))
check("study: conf -StudyRun refused without a verifying pre-run manifest", summary[("study", "noprerun")] != 0 and "pre-run manifest does not verify" in rd(p("outtest_logs", "study.noprerun.console.txt")))
check("study: test options refused outside smoke", summary[("study", "testopt")] != 0 and "smoke only" in rd(p("outtest_logs", "study.testopt.console.txt")))
check("study: no protocol-block output directory was created", not any(os.path.exists(p("out", m)) for m in ("dev", "conf", "det", "rev")))

# 10. the analysis reads the GAUSS outputs
res = A.analyze(p("outtest_abortmvp"), "smoke", designs=[2])
d2 = res["designs"][2]
check("analysis: ABORT replication counted as unavailable (C3) and as a miss", d2["availability"]["n_abort"] == 1 and d2["gates"]["n_unavailable"] == 1)
check("analysis: WB not attempted for the ABORT replication (4 attempted)", d2["wb"]["n_attempted"] == 4)
check("analysis: smoke verdict label, real covariance (no stand-in note)", res["verdict"] == "NOT A STUDY RESULT (smoke)" and not res["stand_in_covariance"])
res = A.analyze(p("outtest_clean"), "smoke", designs=[2, 8])
check("analysis: clean smoke k2 + k8 + PB analysed", 8 in res["designs"] and res["designs"][2]["pb"]["n_reps"] == 2)

# 11. the real P2 covariance (SWAP_IN.md step 5)
HC, CR = ("seSwHc", "seNvHc", "seIg", "seH1Hc"), ("seSwCr", "seNvCr", "seH1Cr")


def pos(v):
    return v is not None and math.isfinite(v) and v > 0


check("p2: every clean row has covImpl = 1 and dgpImpl = 1", all(x["rep"]["covImpl"] == 1 and x["rep"]["dgpImpl"] == 1 for x in list(c2.values()) + list(c8.values())))
check("p2: k2 (unclustered) ok rows: HC SEs finite and > 0 for all 90 targets, CR SEs missing",
      all(all(pos(tt[c]) for tt in x["tgt"] for c in HC) and all(tt[c] is None for tt in x["tgt"] for c in CR) for x in c2.values() if x["rep"]["ok"] == 1))
check("p2: k8 (D22) ok rows: all 7 SEs finite and > 0 for all 90 targets",
      all(all(pos(tt[c]) for tt in x["tgt"] for c in HC + CR) for x in c8.values() if x["rep"]["ok"] == 1))
check("p2: at least 4 of 5 replications ok on k2 and on k8", sum(x["rep"]["ok"] == 1 for x in c2.values()) >= 4 and sum(x["rep"]["ok"] == 1 for x in c8.values()) >= 4)

# 12. stale isolated-rerun file on resume (finding 2): the restarted rerun ran
#     again under a fresh name and timed out (92), not DIED on the old file (91)
ab = rows(p("outtest_isostale", "smoke", "aborts.csv"))
check("isostale: restart records r 4 phase 1 as 92 TIMEOUT (not 91)", [(a["r"], a["phase"], a["code"]) for a in ab] == [("4", "1", "92")])
isos = sorted(os.path.basename(f) for f in glob.glob(p("outtest_isostale", "smoke", "iso", "k2_main_b1_u4_p1.a*.txt")))
check("isostale: the interrupted attempt's file is kept and the rerun wrote a new one (a1, a2)", isos == ["k2_main_b1_u4_p1.a1.txt", "k2_main_b1_u4_p1.a2.txt"])
check("isostale: no integrity entry, restart exit 0, r 4 status 92 in the block", summary[("isostale", "restart")] == 0 and len(rows(p("outtest_isostale", "smoke", "integrity.csv"))) == 0
      and reps("outtest_isostale")[4]["rep"]["status"] == 92)
check("isostale: a refuse-to-overwrite job is a harness error in the runner", "refusing to overwrite" in open(p("run_a2.ps1"), encoding="utf-8").read())

# 13. abort in the job, timeout in the isolated rerun (finding 12)
ik = rows(p("outtest_kindmix", "smoke", "integrity.csv"))
check("kindmix: exit 3, one integrity failure: different outcome = non-reproducing", summary[("kindmix", "k2")] == 3 and len(ik) == 1 and "ended TIMEOUT" in ik[0]["reason"] and "non-reproducing" in ik[0]["reason"])
check("kindmix: nothing recorded as a reproduced abort", len(rows(p("outtest_kindmix", "smoke", "aborts.csv"))) == 0)

# 14. one failure, several designs retired (finding 4)
check("retmulti: -Retire 2,3 exit 0, both designs moved with REASON.txt", summary[("retmulti", "retire")] == 0
      and all(os.path.exists(p("outtest_retmulti", "smoke", f"retired_1_k{kk}", "REASON.txt")) for kk in (2, 3)))
check("retmulti: the entry is retired", [r["state"] for r in rows(p("outtest_retmulti", "smoke", "integrity.csv"))] == ["retired"])
r3new = reps("outtest_retmulti", "k3_b1.txt")
r3old = {int(x["rep"]["r"]): x for x in L.parse_block(p("outtest_retmulti", "smoke", "retired_1_k3", "k3_b1.txt"), "smoke")[1]}
check("retmulti: k 3 rerun in full (exit 0) and equal to the retired copy", summary[("retmulti", "rerun3")] == 0 and sorted(r3new) == [1, 2, 3, 4, 5] and all(same(r3new[r], r3old[r]) for r in r3new))

# 15. abort inside the covariance (nit 18)
ac = reps("outtest_abortcov")
check("abortcov: aborts.csv records r 3 phase 1 code 91 detail cov", [(a["r"], a["phase"], a["code"], a["detail"]) for a in rows(p("outtest_abortcov", "smoke", "aborts.csv"))] == [("3", "1", "91", "cov")])
check("abortcov: r 3 ok = 0 status 91, the others equal the clean run", ac[3]["rep"]["ok"] == 0 and ac[3]["rep"]["status"] == 91 and all(same(ac[r], c2[r]) for r in (1, 2, 4, 5)))

# 16. stand-in job guard (finding 3)
gd, gs = rd(p("outtest_logs", "implguard.dev.console.txt")), rd(p("outtest_logs", "implguard.smoke.console.txt"))
check("implguard: a dev job with _a2CovImpl() = 0 stops at the stand-in guard, before the seed guard and any output",
      "stand-in covariance or DGP (_a2CovImpl() = 0" in gd and "is not an allowed job" not in gd and not glob.glob(p("outtest_implguard", "dev", "k2_bad_*.txt")))
check("implguard: the same job in smoke passes the stand-in guard (then the seed guard stops r 6..10)", "stand-in" not in gs and "SEED GUARD" in gs)

nf = sum(1 for _, ok in results if not ok)
print(f"ALL {len(results)} CHECKS PASSED" if nf == 0 else f"{nf} CHECKS FAILED")
sys.exit(1 if nf else 0)
