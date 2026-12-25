"""fake_tgauss.py -- a stand-in for tgauss.exe used ONLY by selftest/test_run_t2.ps1
to exercise run_t2.ps1's control flow (stage order, N4 decision, load-outlier
redo, environmental stop and resume, crash resume, gate/budget/integrity stops,
reserve mapping) without GAUSS and without any study data. It never simulates
or fits anything: every number it prints is synthetic.

Invoked as: fake_tgauss.cmd -b -x <script>. Behaviour per job id (the generated
script's file name without .e) comes from the JSON file named by T2_FAKE_SPEC:
  ref        {id: [seconds per call, ...]}   reference-probe time (default 1.0)
  slow_first [id, ...]                       SHIP CMLMT seconds 6.0 on the first call (else 2.0); BFGS 1.0
  dll        {id: x}                         BFGS LL = SHIP LL + x (gate failure test)
  error      [id, ...]                       omit T2_DONE (GAUSS error)
  inadmissible ["n1:tobs:seed", ...]          screen reports these seeds inadmissible
  kill_driver {id: n_runs}                   print n_runs fits, then terminate the driver
                                             (pid T2_DRIVER_PID) to simulate a crash, on the
                                             calls listed in kill_calls {id: [call, ...]}
                                             (default [1])
  resume_diff [id, ...]                      second call: change one endpoint (iterations)
  load_flag_after id                         after this job, create the file T2_FAKE_LOAD_FLAG
Call counts persist in <spec>.counts.json.
"""
import json
import os
import re
import signal
import sys


def main():
    args = sys.argv[1:]
    script = args[args.index("-x") + 1]
    with open(script, encoding="utf-8", errors="replace") as fh:
        txt = fh.read()
    spec_path = os.environ.get("T2_FAKE_SPEC", "")
    spec = {}
    if spec_path and os.path.exists(spec_path):
        with open(spec_path, encoding="utf-8-sig") as fh:
            spec = json.load(fh)
    name = os.path.basename(script)
    jid = name[:-2] if name.endswith(".e") else name
    counts_path = (spec_path + ".counts.json") if spec_path else None
    counts = {}
    if counts_path and os.path.exists(counts_path):
        with open(counts_path, encoding="utf-8") as fh:
            counts = json.load(fh)
    counts[jid] = counts.get(jid, 0) + 1
    call = counts[jid]
    if counts_path:
        with open(counts_path, "w", encoding="utf-8") as fh:
            json.dump(counts, fh)
    out = sys.stdout
    e = lambda x: f"{x: .16e}"

    if name == "quaidstvpfit_test.e":
        print("ALL 30 CHECKS PASSED")
        return 0
    if name == "quaidstvp_loglik_xcheck_test.e":
        print("ALL 12 CHECKS PASSED")
        return 0
    if "T2_EQ_DONE" in txt:
        print("T2_EQ_PASS " + e(1))
        print("T2_EQ_DONE")
        return 0
    if "T2_SCREEN_DONE" in txt:
        n1 = int(re.search(r"^n1 = (\d+);", txt, re.M).group(1))
        tobs = int(re.search(r"^tobs = (\d+);", txt, re.M).group(1))
        seeds = [int(s) for s in re.search(r"^seeds = \{([^}]*)\};", txt, re.M).group(1).split(",")]
        bad = set(spec.get("inadmissible", []))
        for sd in seeds:
            ok = 0 if f"{n1}:{tobs}:{sd}" in bad else 1
            print(f"T2_SCREEN n1= {n1} tobs= {tobs} seed= {sd} minw= 0.1 maxw= 0.6 admissible= {ok}")
        print("T2_SCREEN_DONE")
        return 0
    if "#include t2_job.inc" not in txt:
        print(f"fake_tgauss: unknown script {name}")
        return 1

    v = {k: float(m) for k, m in re.findall(r"^(\w+) = ([-0-9.e]+);", txt, re.M)}
    mode, n1, tobs, seed, qmult = int(v["mode"]), int(v["n1Cell"]), int(v["tobs"]), int(v["seed"]), v["qmult"]
    k = 2 * n1 + n1 * (n1 + 1) // 2
    refs = spec.get("ref", {}).get(jid, [])
    ref = refs[call - 1] if call - 1 < len(refs) else 1.0
    ll = 1000.0 + 0.001 * seed + n1
    llb = ll + spec.get("dll", {}).get(jid, 0.0)
    tol = 1e-6 * tobs
    iters_s = 20 + (1 if (jid in spec.get("resume_diff", []) and call == 2) else 0)
    ship_s = 6.0 if (jid in spec.get("slow_first", []) and call == 1) else 2.0
    print("T2_REF_SEC " + e(ref))
    print("T2_REF_LL " + e(693.1))
    print(f"T2_CONFIG mode= {mode} n1= {n1} tobs= {tobs} seed= {seed}")
    print("T2_MINW " + e(0.1))
    print("T2_MAXW " + e(0.6))
    if mode == 1:
        arms, reps = [0, 1, 1, 0, 0, 1], [1, 1, 2, 2, 3, 3]
    else:
        arms, reps = [0, 1], [1, 1]
    kill = spec.get("kill_driver", {}).get(jid)
    for i, (a, r) in enumerate(zip(arms, reps)):
        if kill is not None and call in spec.get("kill_calls", {}).get(jid, [1]) and i == kill:
            out.flush()
            os.kill(int(os.environ["T2_DRIVER_PID"]), signal.SIGTERM)
            return 1
        it = iters_s if a == 0 else 30
        sec = ship_s if a == 0 else 1.0
        llr = ll if a == 0 else llb
        print("T2_RUN_A " + " ".join(e(x) for x in (a, r, 0, it, 100 if a == 0 else 60, sec)))
        print("T2_RUN_B " + " ".join(e(x) for x in (sec + 0.01, sec + 0.02, llr, llr, 1e-3, 1e-4)))
    if jid in spec.get("error", []):
        print("error G0025 : Undefined symbol (fake)")
        return 0
    print("T2_TOL " + e(tol))
    print("T2_LLTRUE " + (e(ll - 1.0) if mode == 1 else "      .              "))
    print("T2_LL_SHIP " + e(ll))
    print("T2_LL_BFGS " + e(llb))
    print("T2_DQ_REL " + e(1e-6))
    print("T2_DB_ABS " + e(1e-8))
    print("T2_NREPS " + e(max(reps)))
    print("T2_DET_SHIP " + e(1))
    print("T2_DET_BFGS " + e(1))
    for tag in ("T2_QFIT_SHIP", "T2_QFIT_BFGS"):
        print(tag)
        for j in range(k):
            print(e(1e-6 * (j + 1)))
    for tag in ("T2_BFINAL_SHIP", "T2_BFINAL_BFGS"):
        print(tag)
        for j in range(n1 * (n1 + 3)):
            print(e(0.01 * (j + 1)))
    print("T2_DONE")
    if spec.get("load_flag_after") == jid and call == 1:
        with open(os.environ["T2_FAKE_LOAD_FLAG"], "w") as fh:
            fh.write("load")
    return 0


if __name__ == "__main__":
    sys.exit(main())
