"""verify_manifests.py -- run every freeze/pre-run manifest verifier in dev/
and record the result (A3 step 2: before and after the A3 run).

Usage (from this directory):  python -I verify_manifests.py <label>
Writes logs/manifest_verify_<label>.txt and prints a one-line summary per
verifier. Read-only: every command is a verify mode of an existing script.
A3 itself is exploratory and has no manifest of its own.
"""
import os, subprocess, sys, datetime

HERE = os.path.dirname(os.path.abspath(__file__))
DEV = os.path.normpath(os.path.join(HERE, "..", ".."))
CHECKS = [
    ("experiments/a1_covariance", "make_freeze_manifest.py", ["--verify"]),
    ("experiments/a2_covariance", "make_manifest.py", ["--verify-prerun"]),
    ("experiments/convergence-anderson", "make_freeze_manifest.py", ["--verify"]),
    ("experiments/dc2_exogenous", "reissue_frozen_manifests.py", ["verify"]),
    ("experiments/dc2_size_power_d2", "make_freeze_manifest.py", ["--verify"]),
    ("experiments/dc2_size_power_d2", "dc2_reissue_manifest.py", ["verify"]),
    ("experiments/dc2_size_power_d4", "make_prerun_manifest.py", ["--verify"]),
    ("experiments/pr202_stability_d2", "make_freeze_manifest.py", ["--verify"]),
    ("experiments/pr202_stability_d5", "make_manifest.py", ["--verify-prerun"]),
    ("experiments/pr202_stability_d5", "reissue_manifest.py", ["--verify"]),
    ("experiments/tvp_speed_t2", "make_freeze_manifest.py", ["--verify"]),
    ("experiments/tvp_speed_t2", "make_freeze_manifest.py", ["--prerun-verify"]),
    ("experiments/tvp_speed_t2/results", "make_final_manifest.py", ["--verify"]),
    ("experiments/tvp_boundary_inference_b2", "verify_b2_freeze.py", []),
    ("experiments/tvp_boundary_inference_b3", "verify_b3_freeze.py", []),
    ("experiments/tvp_boundary_inference_b3_v2", "verify_b3_freeze.py", []),
    ("experiments/tvp_boundary_inference_b3_v3", "verify_b3_freeze.py", []),
    ("experiments/tvp_boundary_inference_b3_v31", "verify_b3_freeze.py", []),
    ("prototypes/aids_direct_lm", "sym_analyze.py", ["verify-manifest"]),
    ("prototypes/aids_direct_lm", "sym_reissue_manifest.py", ["verify"]),
]

def main():
    label = sys.argv[1] if len(sys.argv) > 1 else "run"
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    out = os.path.join(HERE, "logs", "manifest_verify_%s.txt" % label)
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    lines = ["A3 manifest verification, label %s, %s, HEAD %s" % (label, datetime.datetime.now().isoformat(timespec="seconds"), head)]
    for d, script, args in CHECKS:
        cwd = os.path.join(DEV, d)
        p = subprocess.run([sys.executable, "-I", script] + args, cwd=cwd, capture_output=True, text=True)
        txt = (p.stdout + p.stderr).strip().splitlines()
        tail = txt[-1] if txt else ""
        lines.append("%-4s exit=%d  dev/%s/%s %s  | %s" % ("OK" if p.returncode == 0 else "FAIL", p.returncode, d, script, " ".join(args), tail))
        lines.append("      --- full output ---")
        lines.extend("      " + t for t in txt)
    # the strongest check: no tracked file outside this directory differs
    # from the A3 base commit, committed or not. The base is the branch's
    # merge base with origin/master (9ab6b83 for the study run; 314c85d after
    # the post-review rebase). ALLOWED are the status documents the A3 stage
    # updates at closure (dev/ROADMAP.md, PROJECT_STATUS.md): they are listed
    # separately and are not covered by any manifest.
    ALLOWED = {"dev/ROADMAP.md", "PROJECT_STATUS.md"}
    BASE = subprocess.run(["git", "merge-base", "HEAD", "origin/master"], cwd=HERE,
                          capture_output=True, text=True).stdout.strip() or "9ab6b8363b91ceae14b260d033ef4fb5477c4fc3"
    g = subprocess.run(["git", "diff", "--name-only", BASE, "--", os.path.join(DEV, ".."),
                        ":(top,exclude)dev/experiments/a3_comparison"], cwd=HERE, capture_output=True, text=True)
    u = subprocess.run(["git", "status", "--porcelain", "--", os.path.join(DEV, ".."),
                        ":(top,exclude)dev/experiments/a3_comparison"], cwd=HERE, capture_output=True, text=True)
    changed = [x for x in (g.stdout + u.stdout).splitlines() if x.strip()]
    allowed = sorted({x for x in changed if x.split()[-1] in ALLOWED})
    changed = [x for x in changed if x.split()[-1] not in ALLOWED]
    lines.append("INFO allowed status-document changes vs base %s: %s" % (BASE[:7], allowed))
    lines.append("%-4s git diff vs base %s outside dev/experiments/a3_comparison: %d changed/untracked path(s) %s"
                 % ("OK" if not changed and g.returncode == 0 else "FAIL", BASE[:7], len(changed), changed))
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    for l in lines:
        if not l.startswith("      "):
            print(l)

if __name__ == "__main__":
    main()
