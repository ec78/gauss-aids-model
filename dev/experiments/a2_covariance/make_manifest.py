"""A2 manifests (protocol dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md v2.3,
sections 10.1 step 4, 10.2 and 13.2). Modelled on
dev/experiments/pr202_stability_d5/make_manifest.py.

  python -I make_manifest.py --prerun          write PRERUN_MANIFEST.json (once; after A2-dev and
                                               its fixes, before the confirmatory run)
  python -I make_manifest.py --verify-prerun   exit 0 and print PRERUN OK iff every listed hash
                                               matches and the listed files are the current list
  python -I make_manifest.py --reissue "<reason>"
                                               integrity fix after confirmatory output (10.2): the
                                               current manifest is kept as PRERUN_MANIFEST.v<n>.json
                                               and a new version is written with the code diff
                                               recorded; needs the independent diff check noted in
                                               the reason
  python -I make_manifest.py --final           write MANIFEST.json + MANIFEST.sha256 after the run
                                               (every input and output, versions, git HEAD)

Pre-run content (10.1 step 4, explicitly): quaidsdirectcov.src; the P2 GAUSS
tests, Python replica and guard scripts; the GAUSS harness; the run script
with its frozen timeout values; a2_analyze.py and its unit tests; the A1
freeze manifest digest (which covers seeds.csv, a1_seeds.py and the manifest
script); git HEAD; GAUSS, Python and numpy versions.

Refuses to write while a2_interfaces.src has an A2_STANDIN marker or
_a2CovImpl() does not return 1, while any listed file is missing, untracked
or modified against HEAD, before the A1 freeze manifest verifies, or before
A2-dev is complete and closed (10.1 step 3: every dev block and the dev PB
DONE, no open integrity entry). --verify-prerun also requires
PRERUN_MANIFEST.json itself to be committed (10.1 step 4: "committed before
step 5") and the A1 freeze digest it recorded to equal the current
FREEZE_MANIFEST.sha256 (an A1 re-issue, 14, is not silently absorbed).
Hash rule: SHA-256 of the bytes after CRLF -> LF (= the git blob). No
timestamp.
"""
import glob
import hashlib
import json
import os
import platform
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import a2_lib as L  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
D = "dev/experiments/a2_covariance/"
A1 = "dev/experiments/a1_covariance/"
LM = "dev/prototypes/aids_direct_lm/"
PRERUN = os.path.join(HERE, "PRERUN_MANIFEST.json")

HARNESS = [D + f for f in ("README.md", "SWAP_IN.md", "a2_includes.inc", "a2_interfaces.src", "a2_lib.src",
                           "a2_block.template.e", "a2_pb.template.e", "a2_preflight.e", "run_a2.ps1",
                           "test_runner_smoke.ps1", "check_runner_smoke.py", "make_manifest.py", "test_make_manifest.py",
                           ".gitignore")]
ANALYSIS = [D + "a2_lib.py", D + "a2_analyze.py"]
ANALYSIS_TESTS = [D + "test_a2_analyze.py"]
FROZEN_LIMITS = {"per_fit_seconds": 1800, "per_replication_seconds": 3600, "main_block_job_seconds": 50 * 3600,
                 "pb_job_seconds": 199 * 1800, "isolated_rerun_seconds": 1800}


def p2_files():
    """P2: the covariance file, its GAUSS tests, Python replica and guard
    scripts (whatever P2 committed next to it; listed by pattern so the
    manifest names exactly what exists at --prerun time)."""
    pats = [LM + "quaidsdirectcov.src", LM + "quaidsdirectcov*_test.e", LM + "cov_reference/*",
            LM + "guard_error_cases/*cov*"]
    out = []
    for pt in pats:
        out += [os.path.relpath(f, ROOT).replace("\\", "/") for f in glob.glob(os.path.join(ROOT, pt)) if os.path.isfile(f)]
    return sorted(set(out))


def sha(rel):
    with open(os.path.join(ROOT, rel), "rb") as fh:
        return hashlib.sha256(fh.read().replace(b"\r\n", b"\n")).hexdigest()


def git(*args):
    p = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True)
    return p.returncode, p.stdout.strip()


def versions():
    import numpy
    p = subprocess.run([r"C:\gauss26\tgauss.exe", "-v"], capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=60)
    gv = next((ln.strip() for ln in (p.stdout + p.stderr).splitlines() if ln.startswith("GAUSS")), "unknown")
    return {"gauss": gv, "python": platform.python_version(), "numpy": numpy.__version__}


def groups():
    return {"p2_covariance": p2_files(), "harness": HARNESS, "analysis": ANALYSIS, "analysis_tests": ANALYSIS_TESTS}


def run_script_limits():
    """The frozen limits as written in run_a2.ps1 (checked against FROZEN_LIMITS)."""
    with open(os.path.join(HERE, "run_a2.ps1"), encoding="utf-8") as fh:
        t = fh.read()
    got = {"per_fit_seconds": re.search(r"\$PER_FIT = (\d+)", t), "main_block_job_seconds": re.search(r"\$BLOCK_LIMIT = (\d+) \* (\d+)", t),
           "pb_job_seconds": re.search(r"\$PB_LIMIT = (\d+) \* (\d+)", t)}
    return {"per_fit_seconds": int(got["per_fit_seconds"].group(1)),
            "main_block_job_seconds": int(got["main_block_job_seconds"].group(1)) * int(got["main_block_job_seconds"].group(2)),
            "pb_job_seconds": int(got["pb_job_seconds"].group(1)) * int(got["pb_job_seconds"].group(2))}


def out_dir():
    return os.path.join(HERE, "out")


def committed(rel):
    """True iff the file is tracked and unmodified against HEAD."""
    return git("ls-files", "--error-unmatch", rel)[0] == 0 and git("diff", "--quiet", "HEAD", "--", rel)[0] == 0


def a1_digest():
    p = os.path.join(ROOT, A1, "FREEZE_MANIFEST.sha256")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return fh.read().split()[0]


def preconditions():
    bad = []
    why = L.cov_impl_check(os.path.join(HERE, "a2_interfaces.src"))
    if why:
        bad.append(f"a2_interfaces.src: {why} (SWAP_IN.md)")
    bad += [f"A2-dev not closed: {b}" for b in L.dev_closed(out_dir())]
    if not p2_files():
        bad.append("no P2 covariance file (quaidsdirectcov.src) in the tree")
    lim = run_script_limits()
    for k, v in lim.items():
        if FROZEN_LIMITS[k] != v:
            bad.append(f"run_a2.ps1 limit {k} = {v}, frozen {FROZEN_LIMITS[k]}")
    rc, out = subprocess.run([sys.executable, "-I", os.path.join(ROOT, A1, "make_freeze_manifest.py"), "--verify"],
                             capture_output=True, text=True).returncode, ""
    if rc != 0:
        bad.append("the A1 freeze manifest does not verify")
    for g in groups().values():
        for f in g:
            if not os.path.exists(os.path.join(ROOT, f)):
                bad.append(f"missing: {f}")
            elif not committed(f):
                bad.append(f"untracked or modified against HEAD: {f}")
    return bad


def build(version, reason=None, previous=None):
    a1digest = a1_digest()
    gs = groups()
    man = {
        "stage": "A2 pre-run manifest (protocol 10.1 step 4)",
        "version": version,
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "git_head": git("rev-parse", "HEAD")[1],
        "a1_freeze_manifest_digest": a1digest,
        "frozen_limits": FROZEN_LIMITS,
        "versions": versions(),
        "groups": gs,
        "files": {f: sha(f) for g in gs.values() for f in g},
    }
    if reason:
        man["reissue"] = {"reason": reason, "previous_version": previous["version"],
                          "previous_git_head": previous["git_head"],
                          "changed": sorted(f for f in set(man["files"]) | set(previous["files"])
                                            if man["files"].get(f) != previous["files"].get(f)),
                          "code_diff_stat": git("diff", "--stat", previous["git_head"], "HEAD", "--",
                                                *sorted(set(man["files"]) | set(previous["files"])))[1]}
    return man


def write(man):
    with open(PRERUN, "w", newline="\n") as fh:
        json.dump(man, fh, indent=1)
        fh.write("\n")


def verify_prerun():
    if not os.path.exists(PRERUN):
        print("PRERUN FAILED: no PRERUN_MANIFEST.json")
        return 1
    with open(PRERUN, encoding="utf-8") as fh:
        man = json.load(fh)
    bad = [f for f, h in man["files"].items() if not os.path.exists(os.path.join(ROOT, f)) or sha(f) != h]
    listed = set(man["files"])
    current = {f for g in groups().values() for f in g}
    bad += [f"{f} (not listed)" for f in sorted(current - listed)]
    if run_script_limits() != {k: man["frozen_limits"][k] for k in run_script_limits()}:
        bad.append("run_a2.ps1 limits differ from the manifest")
    if man.get("a1_freeze_manifest_digest") != a1_digest():
        bad.append(f"A1 freeze digest {man.get('a1_freeze_manifest_digest')} recorded, current {a1_digest()} (an A1 re-issue)")
    if not committed(D + os.path.basename(PRERUN)):
        bad.append("PRERUN_MANIFEST.json is not committed (10.1 step 4)")
    for f in bad:
        print("CHANGED:", f)
    if bad:
        print("PRERUN FAILED")
        return 1
    print(f"PRERUN OK (version {man['version']}, {len(man['files'])} files)")
    return 0


def main(argv):
    if argv[:1] == ["--verify-prerun"]:
        return verify_prerun()
    if argv[:1] in (["--prerun"], ["--reissue"]):
        bad = preconditions()
        if bad:
            print("cannot write the pre-run manifest:\n  " + "\n  ".join(bad))
            return 1
        if argv[0] == "--prerun":
            if os.path.exists(PRERUN):
                print("PRERUN_MANIFEST.json exists -- it is written once (an integrity fix uses --reissue). STOP.")
                return 1
            write(build(1))
            print("wrote PRERUN_MANIFEST.json (version 1)")
            return 0
        if len(argv) != 2 or not argv[1].strip():
            print("--reissue needs a reason (the integrity failure, the fix, and the independent diff check)")
            return 1
        with open(PRERUN, encoding="utf-8") as fh:
            prev = json.load(fh)
        keep = os.path.join(HERE, f"PRERUN_MANIFEST.v{prev['version']}.json")
        if os.path.exists(keep):
            print(f"{os.path.basename(keep)} exists -- STOP.")
            return 1
        os.replace(PRERUN, keep)
        write(build(prev["version"] + 1, argv[1], prev))
        print(f"re-issued PRERUN_MANIFEST.json as version {prev['version'] + 1}; previous kept as {os.path.basename(keep)}")
        return 0
    if argv[:1] == ["--final"]:
        outs = []
        for dirpath, _, files in os.walk(os.path.join(HERE, "out")):
            outs += [os.path.relpath(os.path.join(dirpath, f), ROOT).replace("\\", "/") for f in files]
        gs = groups()
        gs["results"] = [D + "RESULTS.md", D + "PRERUN_MANIFEST.json"] + sorted(
            os.path.relpath(f, ROOT).replace("\\", "/") for f in glob.glob(os.path.join(HERE, "PRERUN_MANIFEST.v*.json")))
        gs["outputs"] = sorted(outs)
        man = {"stage": "A2 final manifest", "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
               "source_commit": git("rev-parse", "HEAD")[1], "versions": versions(), "groups": gs,
               "files": {f: sha(f) for g in gs.values() for f in g}}
        path = os.path.join(HERE, "MANIFEST.json")
        with open(path, "w", newline="\n") as fh:
            json.dump(man, fh, indent=1)
            fh.write("\n")
        with open(path, "rb") as fh:
            digest = hashlib.sha256(fh.read()).hexdigest()
        with open(os.path.join(HERE, "MANIFEST.sha256"), "w", newline="\n") as fh:
            fh.write(f"{digest}  MANIFEST.json\n")
        print(f"wrote MANIFEST.json ({len(man['files'])} files), sha256 {digest}")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
