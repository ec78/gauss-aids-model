"""Stage D before/after evidence: run the stage D tests and guard scripts
against the base commit (177816f, before stage D), reproducibly.

  python -I dev/reviews/user_readiness_audit/stage_d_base/run_base_comparison.py [--base REV]
         [--worktree DIR] [--keep]

Needs git and C:\\gauss26\\tgauss.exe; set GAUSS26_CFG first if a private
GAUSS home is used (the stage D runs used C:\\tmp\\staged_gauss\\cfg). It
creates a detached worktree of BASE, copies the stage D test files from
this working tree into it, applies the adaptations below (the base lacks
helpers and fields that stage D adds), runs them, prints one line per test
and guard, and removes the worktree unless --keep is given.

Adaptations (the only edits to the copied tests):
  * tests/quaids_slutzky_legacy_test.e: calls to the new helper
    _quaidsSlutzkyEigObs( become calls to the test's own old closed form
    tEigOld(, which is what quaidsSlutzky() printed at BASE;
  * tests/quaids_stage_d_test.e: every block between HEAD-ONLY BEGIN and
    HEAD-ONLY END (checks that read qOut.weightNorm or the bootstrap
    bestB/bestV/bestSE fields, which do not exist at BASE) is removed;
  * every other copied file is unchanged.

Guard scripts: every Script/Expected pair in tests/run_source_tests.ps1
whose script does not exist at BASE (the guards stage D added) is run; at
BASE none should print its expected message.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))
TGAUSS = r"C:\gauss26\tgauss.exe"
BASE = "177816f52dbf339fb98c05af09dd4ada04ea0c2d"
TESTS = ["quaids_slutzky_legacy_test.e", "quaids_stage_d_test.e", "quaids_pubtable_test.e",
         "quaids_pubtable_names_test.e", "quaids_iv_regression_golden_test.e"]
FIXTURES = ["tests/fixtures/g0/g0_print_golden.txt", "tests/fixtures/g0/g0_print_golden.pre-o18.txt"]


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True, check=True).stdout


def exists_at(rev, rel):
    return subprocess.run(["git", "cat-file", "-e", f"{rev}:{rel}"], cwd=ROOT,
                          capture_output=True).returncode == 0


def adapt(name, text):
    if name == "quaids_slutzky_legacy_test.e":
        return text.replace("_quaidsSlutzkyEigObs(", "tEigOld(")
    if name == "quaids_stage_d_test.e":
        return re.sub(r"/\* HEAD-ONLY BEGIN.*?/\* HEAD-ONLY END \*/", "", text, flags=re.S)
    return text


def run(wt, script):
    try:
        r = subprocess.run([TGAUSS, "-b", "-x", script], cwd=os.path.join(wt, "tests"),
                           capture_output=True, text=True, timeout=1800)
        return r.stdout + r.stderr
    except subprocess.TimeoutExpired:
        return "TIMEOUT"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=BASE)
    ap.add_argument("--worktree", default=r"C:\tmp\staged_base")
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    wt = a.worktree
    if not os.path.isdir(wt):
        git("worktree", "add", "--detach", wt, a.base)
    for name in TESTS:
        with open(os.path.join(ROOT, "tests", name), encoding="utf-8", newline="") as fh:
            text = adapt(name, fh.read())
        with open(os.path.join(wt, "tests", name), "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
    for rel in FIXTURES:
        shutil.copyfile(os.path.join(ROOT, rel), os.path.join(wt, rel))
    runner = open(os.path.join(ROOT, "tests", "run_source_tests.ps1"), encoding="utf-8").read()
    pairs = re.findall(r'Script = "guard_error_cases\\([^"]+)"\s*\n\s*Expected = ["\']([^"\']+)["\']', runner)
    new = [(s, e) for s, e in pairs if not exists_at(a.base, f"tests/guard_error_cases/{s}")]
    for s, _ in new:
        shutil.copyfile(os.path.join(ROOT, "tests", "guard_error_cases", s),
                        os.path.join(wt, "tests", "guard_error_cases", s))
    print(f"base {a.base}; worktree {wt}")
    for name in TESTS:
        out = run(wt, name)
        lines = [l for l in out.splitlines() if l.startswith("FAIL") or "CHECKS" in l or l.startswith("error")]
        print(f"== {name}")
        for l in lines[:20]:
            print("   " + l)
    for s, e in new:
        out = run(wt, "guard_error_cases/" + s)
        print(("GUARD-OBSERVED     " if e in out else "GUARD-NOT-OBSERVED ") + s)
    if not a.keep:
        git("worktree", "remove", "--force", wt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
