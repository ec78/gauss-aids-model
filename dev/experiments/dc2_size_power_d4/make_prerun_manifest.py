"""make_prerun_manifest.py -- D-C2.4 pre-run manifest (protocol
dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1, section 11.3 step 2).

  python -I make_prerun_manifest.py --write    # write PRERUN_MANIFEST.json (clean tree only)
  python -I make_prerun_manifest.py --verify   # exit 0 and print PRERUN MANIFEST OK

The manifest records, before any study output exists:
  - SHA-256 of every harness file in this directory: the harness and its
    library (dc2_harness.e, dc2_lib.src, dc2_includes.inc), the runner, its
    decision library and their tests, the prerequisite scripts, the
    analysis script and its unit tests, and this script with its tests
    (HARNESS_FILES below);
  - the D-C2.2 v1 freeze manifest digest (FREEZE_MANIFEST.sha256 must hold
    the pinned v1 digest 0017b9c0...d89219 AND FREEZE_MANIFEST.json must
    hash to it);
  - git HEAD and the tool versions. The GAUSS version is DETECTED from the
    installed tgauss (the `tgauss -v` banner, run at below-normal priority;
    no job is run), not asserted (independent review, item 9).

Hash rule as make_freeze_manifest.py: SHA-256 of the file bytes with CRLF
normalized to LF (= git blob content in an autocrlf checkout; not a blob
id). Repository-relative paths, no timestamp.

--write refuses a dirty working tree (any staged, unstaged or untracked
change that git does not ignore, anywhere in the repository), so the
recorded HEAD is exactly the hashed content; the manifest is then
committed on its own, and the run commit is that commit (step 2: committed
before step 5).

--verify (run by run_dc2.ps1 before every study/det invocation): every
recorded hash matches; the freeze digest is the pinned v1 digest and
matches FREEZE_MANIFEST.json; every harness file in this directory
(*.e, *.src, *.inc, *.py, *.ps1) is in the manifest; the recorded HEAD is
an ancestor of (or equal to) the current HEAD; PRERUN_MANIFEST.json is
COMMITTED (tracked and identical to HEAD's copy) and the commits after the
recorded HEAD touch only PRERUN_MANIFEST.json and run outputs under out/
(review item 2); the installed GAUSS version equals the recorded one.
"""
import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
DIR_REL = "dev/experiments/dc2_size_power_d4"
FREEZE_REL = "dev/experiments/dc2_size_power_d2"
FREEZE_V1_DIGEST = "0017b9c0a49a99ab384721500bb626907dd8dbe7bb22b7a81ab71d31a7d89219"
FREEZE_COMMIT = "f0769dff6ba3d0d53314679aaa1dd9ed984125f4"
MANIFEST_NAME = "PRERUN_MANIFEST.json"
TGAUSS = r"C:\gauss26\tgauss.exe"
HARNESS_FILES = [
    "dc2_harness.e", "dc2_lib.src", "dc2_includes.inc",
    "run_dc2.ps1", "dc2_runner_lib.ps1", "test_run_dc2.ps1",
    "dc2_prereq.e", "dc2_guard_check.e",
    "dc2_analyze.py", "test_dc2_analyze.py",
    "make_prerun_manifest.py", "test_make_prerun_manifest.py",
]
CODE_EXT = (".e", ".src", ".inc", ".py", ".ps1")


class ManifestError(Exception):
    pass


def sha256(path):
    with open(path, "rb") as fh:
        data = fh.read().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def git(root, *args):
    r = subprocess.run(["git", "-C", root, *args], capture_output=True, text=True)
    if r.returncode != 0:
        raise ManifestError(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def dirty(root):
    """Porcelain status lines (staged, unstaged, untracked; ignored excluded)."""
    return [ln for ln in git(root, "status", "--porcelain", "--untracked-files=all").splitlines() if ln.strip()]


def freeze_digest(root, expected):
    side = os.path.join(root, FREEZE_REL, "FREEZE_MANIFEST.sha256")
    man = os.path.join(root, FREEZE_REL, "FREEZE_MANIFEST.json")
    with open(side, encoding="utf-8") as fh:
        recorded = fh.read().split()[0]
    actual = sha256(man)
    if recorded != expected or actual != expected:
        raise ManifestError(f"freeze manifest is not v1: sidecar {recorded}, FREEZE_MANIFEST.json {actual}, "
                            f"expected {expected}")
    return recorded


def parse_gauss_banner(text):
    """The 'GAUSS 26.1.4 (...) 64-bit' banner line, or '' if absent."""
    m = re.search(r"^GAUSS \d+\.\d+\.\d+[^\r\n]*", text, re.M)
    return m.group(0).strip() if m else ""


def detect_gauss(exe=TGAUSS):
    """Banner of the installed tgauss (`tgauss -v`; no job is run)."""
    flags = getattr(subprocess, "BELOW_NORMAL_PRIORITY_CLASS", 0)
    try:
        r = subprocess.run([exe, "-v"], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           timeout=120, creationflags=flags)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise ManifestError(f"cannot detect the GAUSS version from {exe}: {e}")
    line = parse_gauss_banner((r.stdout or "") + "\n" + (r.stderr or ""))
    if not line:
        raise ManifestError(f"cannot detect the GAUSS version: no banner from {exe} -v")
    return line


def versions(gauss_line):
    v = {"python": platform.python_version(), "gauss": gauss_line,
         "gauss_source": "detected: banner of tgauss -v"}
    for mod in ("numpy", "pandas", "scipy"):
        try:
            v[mod] = __import__(mod).__version__
        except ImportError:  # pragma: no cover
            v[mod] = "not installed"
    return v


def build(root, expected=FREEZE_V1_DIGEST, files=HARNESS_FILES, gauss=detect_gauss):
    hashes = {}
    for nm in files:
        p = os.path.join(root, DIR_REL, nm)
        if not os.path.exists(p):
            raise ManifestError(f"missing harness file: {DIR_REL}/{nm}")
        hashes[f"{DIR_REL}/{nm}"] = sha256(p)
    return {
        "manifest": "D-C2.4 pre-run manifest (protocol section 11.3 step 2)",
        "protocol": "dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md v1",
        "freeze_commit": FREEZE_COMMIT,
        "freeze_manifest_digest": freeze_digest(root, expected),
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (content = git blob content; not a blob id)",
        "git_head": git(root, "rev-parse", "HEAD").strip(),
        "versions": versions(gauss()),
        "files": dict(sorted(hashes.items())),
    }


def write(root, expected=FREEZE_V1_DIGEST, files=HARNESS_FILES, gauss=detect_gauss):
    d = dirty(root)
    if d:
        raise ManifestError("REFUSED: the working tree is dirty; commit or remove these first:\n  " + "\n  ".join(d))
    man = build(root, expected, files, gauss)
    path = os.path.join(root, DIR_REL, MANIFEST_NAME)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(man, indent=1) + "\n")
    return man


def committed_problems(root, git_head):
    """Review item 2: the manifest must be committed and unmodified, and the
    commits after the recorded HEAD may touch only the manifest itself and
    run outputs under out/."""
    rel = f"{DIR_REL}/{MANIFEST_NAME}"
    r = subprocess.run(["git", "-C", root, "ls-files", "--error-unmatch", rel], capture_output=True, text=True)
    if r.returncode != 0:
        return [f"{rel} is not committed (untracked)"]
    bad = []
    r = subprocess.run(["git", "-C", root, "diff", "--quiet", "HEAD", "--", rel], capture_output=True, text=True)
    if r.returncode != 0:
        bad.append(f"{rel} differs from the committed copy")
    r = subprocess.run(["git", "-C", root, "diff", "--name-only", git_head, "HEAD"], capture_output=True, text=True)
    if r.returncode != 0:
        bad.append(f"cannot diff the recorded HEAD {git_head} against HEAD")
    else:
        for f in r.stdout.split():
            if f != rel and not f.startswith(f"{DIR_REL}/out/"):
                bad.append(f"{f} changed after the recorded HEAD (only {MANIFEST_NAME} and out/ may)")
    return bad


def verify(root, expected=FREEZE_V1_DIGEST, gauss=detect_gauss):
    path = os.path.join(root, DIR_REL, MANIFEST_NAME)
    if not os.path.exists(path):
        raise ManifestError(f"{MANIFEST_NAME} not found")
    with open(path, encoding="utf-8") as fh:
        man = json.load(fh)
    bad = []
    if man.get("freeze_manifest_digest") != expected:
        bad.append(f"recorded freeze digest {man.get('freeze_manifest_digest')} is not the v1 digest")
    try:
        freeze_digest(root, expected)
    except ManifestError as e:
        bad.append(str(e))
    for rel, h in man["files"].items():
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            bad.append(f"{rel} (missing)")
        elif sha256(p) != h:
            bad.append(f"{rel} (hash differs)")
    for nm in sorted(os.listdir(os.path.join(root, DIR_REL))):
        if nm.endswith(CODE_EXT) and f"{DIR_REL}/{nm}" not in man["files"]:
            bad.append(f"{DIR_REL}/{nm} (harness file not in the manifest)")
    r = subprocess.run(["git", "-C", root, "merge-base", "--is-ancestor", man.get("git_head", ""), "HEAD"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        bad.append(f"recorded git HEAD {man.get('git_head')} is not an ancestor of the current HEAD")
    else:
        bad += committed_problems(root, man["git_head"])
    recorded_gauss = man.get("versions", {}).get("gauss")
    try:
        now = gauss()
        if now != recorded_gauss:
            bad.append(f"installed GAUSS '{now}' differs from the recorded '{recorded_gauss}'")
    except ManifestError as e:
        bad.append(str(e))
    if bad:
        raise ManifestError("PRERUN MANIFEST MISMATCH:\n  " + "\n  ".join(bad))
    return man


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--verify", action="store_true")
    a = ap.parse_args(argv)
    if a.write == a.verify:
        print("use exactly one of --write / --verify")
        return 2
    try:
        if a.write:
            man = write(ROOT)
            print(f"{MANIFEST_NAME} written: {len(man['files'])} files, HEAD {man['git_head']}, "
                  f"{man['versions']['gauss']}; commit it on its own before the run")
        else:
            man = verify(ROOT)
            print(f"PRERUN MANIFEST OK ({len(man['files'])} files, freeze digest {man['freeze_manifest_digest'][:8]}...)")
    except ManifestError as e:
        print(str(e))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
