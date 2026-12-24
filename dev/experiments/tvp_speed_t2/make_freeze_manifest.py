"""make_freeze_manifest.py -- TVP speed T2 freeze and pre-run manifests
(protocol dev/TVP_SPEED_PROTOCOL.md, section 9). Modelled on
dev/experiments/a1_covariance/make_freeze_manifest.py (PR-202 D2 / A1
conventions).

  python -I make_freeze_manifest.py --write          write FREEZE_MANIFEST.json + .sha256 (once)
  python -I make_freeze_manifest.py --verify         exit 0 and MANIFEST OK iff the freeze manifest
                                                     verifies (binding entries only)
  python -I make_freeze_manifest.py --list           print the freeze-manifest coverage
  python -I make_freeze_manifest.py --prerun-write   write PRERUN_MANIFEST.json + .sha256 (once;
                                                     requires --verify to pass first)
  python -I make_freeze_manifest.py --prerun-verify  exit 0 and MANIFEST OK iff --verify passes and
                                                     the pre-run manifest verifies
  python -I make_freeze_manifest.py --prerun-list    print the pre-run coverage (current tree)

Conventions: repository-relative paths (absolute for the installed CMLMT
files); SHA-256 of each file's bytes with CRLF normalized to LF (= the git
blob in an autocrlf checkout); no timestamp; versions and git HEAD recorded
(informational, not compared). Each --write mode refuses to overwrite and
requires every covered repository file to be tracked by git and unmodified
against HEAD.

Freeze manifest (section 9): the protocol, the design and the committed
pre-freeze review; the reused Phase C and S0 definitions; every src/ file in
the include chain of arm SHIP and the fixtures; the two P0 gate tests and
tests/fixtures/tvp_loglik/; the cfg override and sslib.pin.json; the installed
CMLMT cmlmt.src, cmlmtutil.src, cmlmt.sdf, cmlmt.dec, cmlmt.ext (binding) and
lib/cmlmt.lcg plus the TSMT catalog and the TSMT sources sslib uses
(informational: reported, never fail --verify); and this script.

Pre-run manifest (section 9): every git-tracked file under
dev/experiments/tvp_speed_t2/ except results/, the T1 pre-freeze review and
this script (both already in the freeze manifest) and the four manifest files
-- i.e. the T2 harness, analyze_t2.py and its tests, calibration/ and the
harness review record reviews/INDEPENDENT_HARNESS_REVIEW_T2.md -- plus the
freeze manifest's sidecar digest and the harness review's approved commit.
--prerun-write requires that record to contain "Approved commit: <40-hex SHA>"
and refuses if anything under the T2 directory other than calibration/ and
the record changed between that commit and HEAD (S2). --prerun-verify also
fails on any untracked or ignored file under the T2 directory outside
results/ (S1).
"""
import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
T2 = "dev/experiments/tvp_speed_t2"
MANIFEST_NAME, SIDECAR_NAME = "FREEZE_MANIFEST.json", "FREEZE_MANIFEST.sha256"
PRERUN_NAME, PRERUN_SIDECAR = "PRERUN_MANIFEST.json", "PRERUN_MANIFEST.sha256"
T1_REVIEW = "reviews/INDEPENDENT_PREFREEZE_REVIEW_T1.md"
HARNESS_REVIEW = "reviews/INDEPENDENT_HARNESS_REVIEW_T2.md"
# not in the pre-run manifest: the manifests themselves, and two files already in the freeze manifest
MANIFEST_FILES = {MANIFEST_NAME, SIDECAR_NAME, PRERUN_NAME, PRERUN_SIDECAR,
                  "make_freeze_manifest.py", T1_REVIEW}
PRERUN_EXCLUDED_DIRS = ("results/",)
REVIEW_CHANGE_EXEMPT = ("calibration/",)

CMLMT_DIR = r"C:\gauss26\pkgs\cmlmt"
TSMT_DIR = r"C:\gauss26\pkgs\tsmt"
TVP_LOGLIK = "tests/fixtures/tvp_loglik"

GROUPS = {
    "documents": ["dev/TVP_SPEED_PROTOCOL.md", "dev/TVP_SPEED_DESIGN.md",
                  f"{T2}/reviews/INDEPENDENT_PREFREEZE_REVIEW_T1.md"],
    "phase_c": ["dev/experiments/tvp_conv_study/conv_lib.src",
                "dev/experiments/tvp_conv_study/conv_chain.inc",
                "dev/experiments/tvp_conv_study/results/summary.csv",
                "dev/experiments/tvp_conv_study/FREEZE.sha256"],
    "s0": ["dev/experiments/tvp_speed_study/s0_lib.src"],
    "src_chain": ["src/quaids.sdf", "src/quaidsutil.src", "src/quaidsiv.src", "src/quaidselas.src",
                  "src/quaidsslutzky.src", "src/quaids.src",
                  "src/quaidstvp.src", "src/quaidstvpkalman.src", "src/quaidstvpmle.src",
                  "src/quaidstvpsmooth.src", "src/quaidstvpelas.src", "src/quaidstvpfit.src",
                  "tests/quaidsfixtures.src", "examples/example_data.src"],
    "p0_tests": ["tests/quaidstvpfit_test.e", "tests/quaidstvp_loglik_xcheck_test.e"],
    "environment": ["tests/gauss26_cfg_override/gauss.cfg", "sslib.pin.json"],
    "manifest_script": [f"{T2}/make_freeze_manifest.py"],
}
CMLMT_BINDING = [os.path.join(CMLMT_DIR, "src", f)
                 for f in ("cmlmt.src", "cmlmtutil.src", "cmlmt.sdf", "cmlmt.dec", "cmlmt.ext")]
CMLMT_INFO = ([os.path.join(CMLMT_DIR, "lib", "cmlmt.lcg"), os.path.join(TSMT_DIR, "lib", "tsmt.lcg")]
              + [os.path.join(TSMT_DIR, "src", f)
                 for f in ("tsmt.sdf", "tsmt.dec", "tsmt.ext", "cusum.src", "kalman_filter.src",
                           "tsmtgraphutil.src")])


def sha256_file(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read().replace(b"\r\n", b"\n")).hexdigest()


def sha256_raw(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def git(root, *args):
    p = subprocess.run(["git", "-C", root, *args], capture_output=True, text=True)
    return p.returncode, p.stdout.strip()


def tracked_under(root, rel_dir):
    rc, out = git(root, "ls-files", "--", rel_dir)
    if rc != 0:
        raise SystemExit(f"git ls-files failed for {rel_dir}")
    return sorted(l for l in out.splitlines() if l)


def groups_now(root=ROOT):
    g = {k: list(v) for k, v in GROUPS.items()}
    g["p0_tests"] = g["p0_tests"] + tracked_under(root, TVP_LOGLIK)
    return g


def covered(groups):
    return sorted({f for v in groups.values() for f in v})


def prerun_covered(root=ROOT):
    out = []
    for rel in tracked_under(root, T2):
        sub = rel[len(T2) + 1:]
        if sub in MANIFEST_FILES or sub.startswith(PRERUN_EXCLUDED_DIRS):
            continue
        out.append(rel)
    return out


def check_git(root, rels):
    missing, dirty = [], []
    for rel in rels:
        if not os.path.exists(os.path.join(root, rel)):
            missing.append(rel)
            continue
        rc, _ = git(root, "ls-files", "--error-unmatch", rel)
        rc2, _ = git(root, "diff", "--quiet", "HEAD", "--", rel)
        if rc != 0 or rc2 != 0:
            dirty.append(rel)
    if missing or dirty:
        raise SystemExit("cannot write the manifest:\n"
                         + "".join(f"  missing: {m}\n" for m in missing)
                         + "".join(f"  untracked or modified against HEAD: {d}\n" for d in dirty))


def versions(root):
    v = {"python": platform.python_version()}
    try:
        with open(os.path.join(root, "package.json"), encoding="utf-8") as fh:
            v["quaids_package_json"] = json.load(fh).get("version")
        with open(os.path.join(root, "sslib.pin.json"), encoding="utf-8") as fh:
            pin = json.load(fh)
        v["sslib_pin"] = f"{pin.get('pinnedTag')} ({pin.get('pinnedCommit')})"
        cp = os.path.join(CMLMT_DIR, "package.json")
        if os.path.exists(cp):
            with open(cp, encoding="utf-8") as fh:
                v["cmlmt_package_json"] = json.load(fh).get("version")
        rp = r"C:\gauss26\README.txt"
        if os.path.exists(rp):
            with open(rp, encoding="utf-8", errors="replace") as fh:
                v["gauss_readme_first_line"] = fh.readline().strip()
    except (OSError, ValueError) as e:  # informational only
        v["error"] = str(e)
    return v


def dump(man):
    return (json.dumps(man, indent=1) + "\n").encode("utf-8")


def write_pair(here, name, sidecar, man):
    mp, sp = os.path.join(here, name), os.path.join(here, sidecar)
    if os.path.exists(mp) or os.path.exists(sp):
        raise SystemExit(f"{name} exists -- it is written once (a re-issue follows protocol "
                         "section 9). STOP.")
    data = dump(man)
    with open(mp, "wb") as fh:
        fh.write(data)
    with open(sp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{hashlib.sha256(data).hexdigest()}  {name}\n")
    return hashlib.sha256(data).hexdigest()


def read_pair(here, name, sidecar):
    mp, sp = os.path.join(here, name), os.path.join(here, sidecar)
    if not os.path.exists(mp) or not os.path.exists(sp):
        return None, None, [f"{name} or its sidecar is missing"]
    with open(sp, encoding="utf-8") as fh:
        want = fh.read().split()[0]
    bad = [] if sha256_file(mp) == want else [f"{name} (sidecar digest)"]
    with open(mp, encoding="utf-8") as fh:
        return json.load(fh), want, bad


def check_files(root, listed, want):
    bad = [f"{f} (covered but not listed)" for f in sorted(set(want) - set(listed))]
    bad += [f"{f} (listed but not covered)" for f in sorted(set(listed) - set(want))]
    for rel, h in sorted(listed.items()):
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            bad.append(f"{rel} (missing)")
        elif sha256_file(p) != h:
            bad.append(rel)
    return bad


# ---- freeze manifest ----------------------------------------------------

def build_freeze(root=ROOT):
    groups = groups_now(root)
    rels = covered(groups)
    check_git(root, rels)
    for p in CMLMT_BINDING + CMLMT_INFO:
        if not os.path.exists(p):
            raise SystemExit(f"cannot write the manifest: installed CMLMT file missing: {p}")
    return {
        "stage": "TVP speed T2 freeze manifest (protocol section 9)",
        "protocol": "dev/TVP_SPEED_PROTOCOL.md",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "git_head": git(root, "rev-parse", "HEAD")[1],
        "git_head_note": "informational; --verify compares file hashes and the sidecar only",
        "versions": versions(root),
        "groups": {g: sorted(v) for g, v in sorted(groups.items())},
        "files": {rel: sha256_file(os.path.join(root, rel)) for rel in rels},
        "installed_cmlmt_binding": {p: sha256_file(p) for p in CMLMT_BINDING},
        "installed_informational": {p: sha256_file(p) for p in CMLMT_INFO},
    }


def verify_freeze(here=HERE, root=ROOT):
    """Returns (problems, informational notes). problems empty = MANIFEST OK."""
    man, _, bad = read_pair(here, MANIFEST_NAME, SIDECAR_NAME)
    if man is None:
        return bad, []
    bad += check_files(root, man["files"], covered(groups_now(root)))
    want_c = set(CMLMT_BINDING)
    got_c = man.get("installed_cmlmt_binding", {})
    bad += [f"{p} (CMLMT binding entry not listed)" for p in sorted(want_c - set(got_c))]
    for p, h in sorted(got_c.items()):
        if not os.path.exists(p):
            bad.append(f"{p} (installed CMLMT file missing)")
        elif sha256_file(p) != h:
            bad.append(f"{p} (installed CMLMT file changed)")
    info = []
    for p, h in sorted(man.get("installed_informational", {}).items()):
        if not os.path.exists(p) or sha256_file(p) != h:
            info.append(f"INFO: {p} differs from the freeze record (informational, not a failure)")
    return bad, info


# ---- pre-run manifest ---------------------------------------------------

def approved_commit(root=ROOT):
    """The commit named by the harness review record (S2)."""
    import re
    rel = f"{T2}/{HARNESS_REVIEW}"
    p = os.path.join(root, rel)
    if not os.path.exists(p):
        raise SystemExit(f"cannot write the pre-run manifest: {rel} (harness review record) is missing")
    with open(p, encoding="utf-8") as fh:
        m = re.findall(r"^Approved commit:\s*`?([0-9a-f]{40})`?\s*$", fh.read(), re.M)
    if len(m) != 1:
        raise SystemExit(f"cannot write the pre-run manifest: {rel} must contain exactly one line "
                         "'Approved commit: <40-hex SHA>'")
    sha = m[0]
    if git(root, "cat-file", "-e", sha + "^{commit}")[0] != 0:
        raise SystemExit(f"cannot write the pre-run manifest: approved commit {sha} not found")
    if git(root, "merge-base", "--is-ancestor", sha, "HEAD")[0] != 0:
        raise SystemExit(f"cannot write the pre-run manifest: approved commit {sha} is not an ancestor of HEAD")
    rc, out = git(root, "diff", "--name-only", sha, "HEAD", "--", T2)
    if rc != 0:
        raise SystemExit("git diff failed")
    changed = []
    for rel2 in (l for l in out.splitlines() if l):
        sub = rel2[len(T2) + 1:]
        if sub == HARNESS_REVIEW or sub.startswith(REVIEW_CHANGE_EXEMPT):
            continue
        changed.append(rel2)
    if changed:
        raise SystemExit("cannot write the pre-run manifest: changed since the approved commit "
                         f"{sha} (re-review first):\n  " + "\n  ".join(changed))
    return sha


def stray_files(root=ROOT):
    """Untracked or ignored files under the T2 directory outside results/ (S1)."""
    rc, out = git(root, "status", "--porcelain", "--untracked-files=all", "--ignored", "--", T2)
    if rc != 0:
        return ["git status failed"]
    bad = []
    for line in out.splitlines():
        if line[:2] in ("??", "!!"):
            rel = line[3:].strip().strip('"')
            if not rel.startswith(f"{T2}/results/"):
                bad.append(f"{rel} (untracked or ignored)")
    return bad


def build_prerun(here=HERE, root=ROOT):
    bad, _ = verify_freeze(here, root)
    if bad:
        raise SystemExit("cannot write the pre-run manifest: the freeze manifest does not verify:\n  "
                         + "\n  ".join(bad))
    stray = stray_files(root)
    if stray:
        raise SystemExit("cannot write the pre-run manifest:\n  " + "\n  ".join(stray))
    sha = approved_commit(root)
    rels = prerun_covered(root)
    if [r_ for r_ in rels if r_ != f"{T2}/{HARNESS_REVIEW}"] == []:
        raise SystemExit("cannot write the pre-run manifest: no harness files are tracked")
    check_git(root, rels)
    with open(os.path.join(here, SIDECAR_NAME), encoding="utf-8") as fh:
        fdig = fh.read().split()[0]
    return {
        "stage": "TVP speed T2 pre-run manifest (protocol section 9)",
        "protocol": "dev/TVP_SPEED_PROTOCOL.md",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "freeze_manifest_digest": fdig,
        "harness_review_approved_commit": sha,
        "git_head": git(root, "rev-parse", "HEAD")[1],
        "git_head_note": "informational; --prerun-verify compares file hashes and the sidecars only",
        "versions": versions(root),
        "files": {rel: sha256_file(os.path.join(root, rel)) for rel in rels},
    }


def verify_prerun(here=HERE, root=ROOT):
    bad, info = verify_freeze(here, root)
    man, _, b2 = read_pair(here, PRERUN_NAME, PRERUN_SIDECAR)
    bad += b2
    if man is None:
        return bad, info
    sp = os.path.join(here, SIDECAR_NAME)
    if os.path.exists(sp):
        with open(sp, encoding="utf-8") as fh:
            if fh.read().split()[0] != man.get("freeze_manifest_digest"):
                bad.append("freeze manifest digest recorded in the pre-run manifest does not match")
    bad += check_files(root, man["files"], prerun_covered(root))
    bad += stray_files(root)
    return bad, info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    for f in ("--write", "--verify", "--list", "--prerun-write", "--prerun-verify", "--prerun-list"):
        g.add_argument(f, action="store_true")
    a = ap.parse_args()
    if a.list:
        print("\n".join(covered(groups_now()) + CMLMT_BINDING + [p + "  (informational)" for p in CMLMT_INFO]))
        return 0
    if a.prerun_list:
        print("\n".join(prerun_covered()))
        return 0
    if a.write:
        man = build_freeze()
        d = write_pair(HERE, MANIFEST_NAME, SIDECAR_NAME, man)
        print(f"{MANIFEST_NAME} written: {len(man['files'])} repository files + "
              f"{len(CMLMT_BINDING)} binding + {len(CMLMT_INFO)} informational installed files; digest {d}")
        return 0
    if a.prerun_write:
        man = build_prerun()
        d = write_pair(HERE, PRERUN_NAME, PRERUN_SIDECAR, man)
        print(f"{PRERUN_NAME} written: {len(man['files'])} files; digest {d}")
        return 0
    bad, info = verify_prerun() if a.prerun_verify else verify_freeze()
    for line in info:
        print(line)
    if bad:
        print("MANIFEST MISMATCH:\n  " + "\n  ".join(bad))
        return 1
    print("MANIFEST OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
