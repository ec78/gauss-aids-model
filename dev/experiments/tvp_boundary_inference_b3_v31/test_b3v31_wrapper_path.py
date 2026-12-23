"""HF-1 production-path regression for the B3 v3.1 driver launch. Prints PASS/FAIL per check and "ALL N CHECKS PASSED".

Traverses the production driver branch end to end, exactly as run_stage does
after a passed gate: b3v3_supervisor.driver_args(stage, resume, cont,
production_config(stage)) -> b3v3_supervisor.launch_child(kind="driver")
-> powershell.exe -File b3v3_launch_driver.ps1 (driver branch: neither
-Canary nor -SelfTest) -> & run_b3.ps1 @a.

Safe by construction. Each case runs in a throwaway directory outside the
repository that holds a byte-copy of the wrapper under test, b3v3_host.py
(only its read-only child-facts query runs) and a stand-in run_b3.ps1 whose
param() block is the real v3.1 run_b3.ps1 param() block verbatim (same
parameters, ValidateSet and binding) and whose body only records what bound
and exits 0. The real run_b3.ps1 is never invoked; no GAUSS process, driver,
canary, supervisor session, host gate, fit or study runs, and nothing is
written to any real results/ directory.

Negative control: the frozen v3 wrapper (byte-copy) through the same path
must fail the way the locked v3 S0 session did (Stage bound "-Stage"), so
this regression catches the positional-splat defect.

    python -I -B test_b3v31_wrapper_path.py
"""

import inspect
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
V3DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b3_v3"))
sys.path.insert(0, HERE)
import b3v3_host as host  # noqa: E402
import b3v3_supervisor as sup  # noqa: E402

N = [0, 0]


def check(name, ok, info=""):
    N[0] += 1
    if ok:
        print("PASS %s" % name)
    else:
        N[1] += 1
        print("FAIL %s :: %s" % (name, str(info)[:600]))


def read_bytes(p):
    with open(p, "rb") as fh:
        return fh.read()


def param_block(path):
    text = read_bytes(path).decode("utf-8-sig").replace("\r", "")
    m = re.search(r"(?ms)^param\(\n.*?^\)\n", text)
    return m.group(0) if m else None


def snapshot(d):
    return sorted((os.path.relpath(os.path.join(a, f), d), os.path.getsize(os.path.join(a, f))) for a, _, fs in os.walk(d) for f in fs)


def gauss_procs():
    return sorted(pid for pid, (_, name) in host.process_table().items() if name.lower() in ("tgauss.exe", "gauss.exe"))


class NoPowerProbe:
    """launch_child reads only power_events_since from the probe; no host fact is set or changed."""
    name = "hf1-regression"

    def power_events_since(self, t0):
        return 0


STANDIN_BODY = '''# HF-1 regression stand-in (throwaway copy only): records the bound parameters and exits 0. Never runs GAUSS or a study.
$rec = [ordered]@{ marker = "B3V31_STANDIN_DRIVER"; path = $PSCommandPath; stage = $Stage; resume = [bool]$Resume; continue = [bool]$Continue;
    bound = @($PSBoundParameters.Keys | Sort-Object); unbound = @($args).Count }
[System.IO.File]::WriteAllText((Join-Path $env:B3V3_SUPERVISOR_DIR "standin_record.json"), ($rec | ConvertTo-Json -Depth 3))
exit 0
'''

ROOT = tempfile.mkdtemp(prefix="b3v31_wrap_")
real_driver = os.path.join(HERE, "run_b3.ps1")
pb = param_block(real_driver)
check("stand-in binding: the real v3.1 run_b3.ps1 param() block is extracted (Stage ValidateSet, Resume, Continue switches)",
      pb is not None and '[ValidateSet("S0", "S1", "S2", "S3", "S4")][string]$Stage = "S0"' in pb and "[switch]$Resume" in pb
      and "[switch]$Continue" in pb, pb)
check("stand-in binding: identical to the frozen v3 run_b3.ps1 param() block (the negative control binds the same way)",
      pb is not None and pb == param_block(os.path.join(V3DIR, "run_b3.ps1")))
check("the repository is outside the throwaway root (no case can resolve the real run_b3.ps1)",
      not os.path.normcase(HERE).startswith(os.path.normcase(ROOT)) and not os.path.normcase(ROOT).startswith(os.path.normcase(os.path.dirname(V3DIR))))
src = inspect.getsource(sup.run_stage)
check("run_stage launches the driver with driver_args() through launch_child (the path exercised here)",
      "args = driver_args(stage, resume, cont, cfg)" in src and 'launch_child(sdir, here, "driver", args, hb, probe, cfg, restarted)' in src)
check("production configuration carries no wrapper extras (driver branch, not -SelfTest/-Canary)", all(host.production_config(s)["wrapper_extra"] == []
                                                                                                      for s in host.STAGES))

real_results = [os.path.join(HERE, "results"), os.path.join(V3DIR, "results")]
results_before = [snapshot(d) for d in real_results]
gauss_before = gauss_procs()


def case(wrapper_src, stage, resume, cont):
    d = tempfile.mkdtemp(prefix="here_", dir=ROOT)
    shutil.copy2(wrapper_src, os.path.join(d, "b3v3_launch_driver.ps1"))
    shutil.copy2(os.path.join(HERE, "b3v3_host.py"), d)
    with open(os.path.join(d, "run_b3.ps1"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(pb + STANDIN_BODY)
    sdir = os.path.join(d, "supervisor", "hf1case")
    os.makedirs(sdir)
    cfg = host.production_config(stage)
    args = sup.driver_args(stage, resume, cont, cfg)
    hb = sup.Heartbeat(sdir, cfg["heartbeat_s"], NoPowerProbe())
    child = sup.launch_child(sdir, d, "driver", args, hb, NoPowerProbe(), cfg, None)

    def rd(name):
        p = os.path.join(sdir, name)
        return host.read_json(p) if os.path.exists(p) else None

    return {"dir": d, "sdir": sdir, "args": args, "child": child, "launch": rd("driver_launch.json"), "start": rd("driver_start.json"),
            "exit": rd("driver_exit.json"), "standin": rd("standin_record.json"), "wrapper_same": read_bytes(wrapper_src) == read_bytes(
                os.path.join(d, "b3v3_launch_driver.ps1"))}


# ---------------------------------------------------------------- fixed v3.1 wrapper: exact propagation
fixed = os.path.join(HERE, "b3v3_launch_driver.ps1")
for stage, resume, cont in (("S0", False, False), ("S1", True, False), ("S2", False, True), ("S3", False, False), ("S4", True, False)):
    r = case(fixed, stage, resume, cont)
    lbl = "v3.1 wrapper %s%s%s" % (stage, " -Resume" if resume else "", " -Continue" if cont else "")
    want_args = ["-Stage", stage] + (["-Resume"] if resume else []) + (["-Continue"] if cont else [])
    want_bound = sorted(["Stage"] + (["Resume"] if resume else []) + (["Continue"] if cont else []))
    s, ex, st = r["standin"] or {}, r["exit"] or {}, r["start"] or {}
    check("%s: supervisor argv tail is exactly %s (copy of the frozen wrapper)" % (lbl, " ".join(want_args)),
          r["wrapper_same"] and r["args"] == want_args and (r["launch"] or {}).get("argv", [])[-len(want_args):] == want_args
          and (r["launch"] or {}).get("argv", [])[6] == os.path.join(r["dir"], "b3v3_launch_driver.ps1"), r["launch"])
    check("%s: wrapper start record stage/resume/continue = %s/%s/%s" % (lbl, stage, resume, cont),
          st.get("stage") == stage and st.get("resume") is resume and st.get("continue") is cont, st)
    check("%s: run_b3.ps1 bound Stage=%s Resume=%s Continue=%s, bound keys %s, no positional leftovers" % (lbl, stage, resume, cont, want_bound),
          s.get("marker") == "B3V31_STANDIN_DRIVER" and s.get("stage") == stage and s.get("resume") is resume and s.get("continue") is cont
          and sorted(s.get("bound") or []) == want_bound and s.get("unbound") == 0, s)
    check("%s: the stand-in in the throwaway directory ran, not the real driver" % lbl,
          os.path.normcase(s.get("path") or "") == os.path.normcase(os.path.join(r["dir"], "run_b3.ps1")), s.get("path"))
    check("%s: wrapper exit record returned code 0 and the child exited 0" % lbl,
          ex.get("how") == "returned" and ex.get("code") == 0 and r["child"]["rc"] == 0, (ex, r["child"]["rc"]))

# ---------------------------------------------------------------- negative control: the frozen v3 wrapper (the locked defect)
with open(os.path.join(V3DIR, "results", "supervisor", "20261028T180000Z-S0-8ecf4048", "driver_exit.json"), encoding="utf-8-sig") as fh:
    locked_how = json.load(fh)["how"]
old = os.path.join(V3DIR, "b3v3_launch_driver.ps1")
for stage, resume, cont in (("S0", False, False), ("S1", True, False)):
    r = case(old, stage, resume, cont)
    lbl = "v3 wrapper (negative control) %s%s" % (stage, " -Resume" if resume else "")
    ex = r["exit"] or {}
    check("%s: same supervisor argv, but run_b3.ps1 never starts (Stage bound the literal \"-Stage\")" % lbl,
          r["wrapper_same"] and r["standin"] is None and "Cannot validate argument on parameter 'Stage'" in ex.get("how", "")
          and 'The argument "-Stage" does not belong to the set' in ex.get("how", ""), ex)
    check("%s: wrapper exit code 1, child rc 1" % lbl, ex.get("code") == 1 and r["child"]["rc"] == 1, (ex, r["child"]["rc"]))
    if stage == "S0":
        check("%s: failure text equals the locked v3 S0 session's driver_exit.json" % lbl, ex.get("how") == locked_how, (ex.get("how"), locked_how))

# ---------------------------------------------------------------- no earlier token authorizes v3.1 (refused before anything is written)
drv_text = read_bytes(real_driver).decode("utf-8-sig")
check("driver authorization is exact-line equality on 'AUTHORIZE B3V31 <stage>'",
      host.AUTH_TOKEN == "AUTHORIZE B3V31" and '$_.Trim() -eq "AUTHORIZE B3V31 $Stage"' in drv_text and "AUTHORIZE B3V3 $Stage" not in drv_text)
for tok in ("AUTHORIZE B3V3", "AUTHORIZE B3V2", "AUTHORIZE B3"):
    d = tempfile.mkdtemp(prefix="auth_", dir=ROOT)
    res = tempfile.mkdtemp(prefix="res_", dir=ROOT)
    with open(os.path.join(d, "AUTHORIZATION.txt"), "w") as fh:
        fh.write("%s S0\n" % tok)
    lines = []
    cfg = dict(host.production_config("S0"), wrapper_extra=["-SelfTest"])
    code, cls = sup.run_stage("S0", here=d, results=res, cfg=cfg, mode="test", log=lines.append)
    check("supervisor refuses S0 under '%s S0' (needs 'AUTHORIZE B3V31 S0'), nothing written" % tok,
          (code, cls) == (4, "refused") and "requires the line 'AUTHORIZE B3V31 S0'" in " ".join(lines) and os.listdir(res) == [], lines)

# ---------------------------------------------------------------- no GAUSS, no study, nothing written to real results
check("no GAUSS process appeared during the regression", [p for p in gauss_procs() if p not in gauss_before] == [], gauss_procs())
check("real v3.1 and v3 results/ directories unchanged", [snapshot(d) for d in real_results] == results_before)
tables = [os.path.join(a, f) for a, _, fs in os.walk(ROOT) for f in fs if f.endswith(".csv")]
check("no study table was written anywhere in the throwaway tree", tables == [], tables)
shutil.rmtree(ROOT, ignore_errors=True)
check("cleanup: throwaway directory removed", not os.path.exists(ROOT))

if N[1] == 0:
    print("ALL %d CHECKS PASSED" % N[0])
    sys.exit(0)
print("%d CHECKS FAILED" % N[1])
sys.exit(1)
