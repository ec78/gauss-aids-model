"""Re-issue of the AIDS direct-LM symmetry freeze manifest (roadmap stage A0,
owner decision O1, 2026-12-23).

sym_analyze.py (itself a frozen file) writes the manifest once and refuses to
overwrite it. This separate tool performs the one owner-approved re-issue: it
replaces the digests of files whose later changes are pure additions, and
nothing else. It never touches a frozen file.

Usage (from this directory; needs git on PATH):
  python -B sym_reissue_manifest.py check   [--rev REV]
  python -B sym_reissue_manifest.py reissue --decision O1 --date 2026-12-23
  python -B sym_reissue_manifest.py verify  [--rev REV]

Hash form. The manifest hashes raw bytes. At the freeze (2026-10) every
entry was hashed as its committed blob (LF for the `text=auto` files; the
`-text` file dev/experiments/convergence-anderson/confirm_analyze.py is
committed, and was hashed, with CRLF) except
tests/fixtures/published/blanciforti86_food32.csv, a `text=auto` file hashed
in its CRLF working-copy form. So sym_analyze.py verify-manifest passes only
in a checkout with that exact mix of line endings. `check` and `verify` are
checkout-independent: they hash each entry's committed blob at REV (default
HEAD) as is, or CRLF-converted for the entries in CRLF_ENTRIES.

`check` (read only) proves the re-issue preconditions and exits 1 if any
fails. It reads the v1 manifest: SYM_FREEZE_MANIFEST.json before the
re-issue, the kept SYM_FREEZE_MANIFEST.v1.json after it, so it can be rerun:
  * the v1 manifest matches its sidecar (LF form) / the recorded digest;
  * every entry outside ALLOWED_DRIFT hashes, at REV, to its frozen digest;
  * every entry in ALLOWED_DRIFT hashes, at the manifest's git_head, to its
    frozen digest, and `git diff git_head REV` for it has zero deleted lines
    (the frozen file is kept line for line; the change is additions only);
  * no-shadowing guard: no name DEFINED on an added line of an ALLOWED_DRIFT
    file (`proc ... = name`, `struct name {`, `#define name`, `fn name`,
    `keyword name`) occurs as a word, case-insensitively (GAUSS identifiers
    are case-insensitive), anywhere in the frozen set (every manifest entry
    in its frozen form, the ALLOWED_DRIFT ones at git_head).

Limits. Zero deleted lines does NOT by itself rule out an additive
redefinition: a second definition of a proc, struct or #define that the
frozen code uses can be appended without deleting a line, and GAUSS would
then resolve to whichever definition loads last. The guard above catches the
textual cases (an added definition of a name already present in the frozen
set). It is a cheap lexical screen, not a parser: it does not see names built
by macros, changed defaults of existing struct fields, or behaviour reached
through global state. So `check` proves hash identity, zero deletions and
this lexical screen only. Whether the additions leave the frozen procedure
unchanged (no reference from the frozen code to anything added, no
shadowing) must still be established by a manual review for every re-issue;
for the 2026-12-23 re-issue that review is recorded in
dev/AIDS_DIRECT_LM_DESIGN.md section 14 and in the independent check of
PR #18. Reusing this tool or widening ALLOWED_DRIFT needs that review again.

`reissue` runs `check` against HEAD, refuses if the manifest was already
re-issued, keeps the original manifest byte for byte as
SYM_FREEZE_MANIFEST.v1.json (its digest is the old sidecar digest), replaces
only the ALLOWED_DRIFT digests with the digests of their committed blobs at
HEAD (LF, the form frozen for both), appends a
`reissues` record, and rewrites the sidecar.

`verify` checks the (re-issued) manifest against the committed blobs at REV,
the sidecar against the manifest, and the kept v1 copy against the digest
recorded in the re-issue record.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SYMDIR = os.path.join(HERE, "symmetry")
MANIFEST = os.path.join(SYMDIR, "SYM_FREEZE_MANIFEST.json")
SIDECAR = os.path.join(SYMDIR, "SYM_FREEZE_MANIFEST.sha256")
V1_COPY = os.path.join(SYMDIR, "SYM_FREEZE_MANIFEST.v1.json")
MANIFEST_REL_DIR = "dev/prototypes/aids_direct_lm/symmetry"

ALLOWED_DRIFT = ("src/quaids.sdf", "tests/quaidsfixtures.src")
CRLF_ENTRIES = ("tests/fixtures/published/blanciforti86_food32.csv",)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def lf(b):
    return b.replace(b"\r\n", b"\n")


def crlf(b):
    return lf(b).replace(b"\n", b"\r\n")


def git(*args, binary=False):
    root = repo_root()
    out = subprocess.run(["git", *args], cwd=root, capture_output=True, check=True)
    return out.stdout if binary else out.stdout.decode("utf-8")


def repo_root():
    return os.path.normpath(os.path.join(SYMDIR, "..", "..", "..", ".."))


def blob(rev, rel):
    try:
        return git("show", f"{rev}:{rel}", binary=True)
    except subprocess.CalledProcessError:
        return None


def digest_at(rev, rel):
    b = blob(rev, rel)
    return "missing" if b is None else sha(frozen_form(rel, b))


def frozen_form(rel, b):
    return crlf(b) if rel in CRLF_ENTRIES else b


DEF_PATTERNS = (
    re.compile(r"^\s*proc\b[^=]*=\s*([A-Za-z_]\w*)", re.I),
    re.compile(r"^\s*struct\s+([A-Za-z_]\w*)\s*\{", re.I),
    re.compile(r"^\s*#define\s+([A-Za-z_]\w*)", re.I),
    re.compile(r"^\s*(?:fn|keyword)\s+([A-Za-z_]\w*)", re.I),
)


def added_definitions(head, rev, rel):
    out = git("diff", "--no-textconv", "--no-renames", "-U0", head, rev, "--", rel)
    names = set()
    for line in out.splitlines():
        if line.startswith("+") and not line.startswith("+++"):
            for pat in DEF_PATTERNS:
                m = pat.match(line[1:])
                if m:
                    names.add(m.group(1))
    return names


def read_lf(path):
    with open(path, "rb") as fh:
        return lf(fh.read())


def check(rev="HEAD", verbose=True):
    problems = []
    if os.path.exists(V1_COPY):
        # after the re-issue: check the kept v1 manifest against the digest
        # the re-issue record keeps for it
        man_bytes = read_lf(V1_COPY)
        side = json.loads(read_lf(MANIFEST))["reissues"][0]["previousManifestSha256"]
        if verbose:
            print(f"checking the kept v1 manifest {os.path.basename(V1_COPY)}")
    else:
        man_bytes = read_lf(MANIFEST)
        with open(SIDECAR, "rb") as fh:
            side = fh.read().split()[0].decode()
    if sha(man_bytes) != side:
        problems.append("v1 manifest (LF form) does not match its recorded digest")
    man = json.loads(man_bytes)
    if man.get("reissues"):
        problems.append("manifest already re-issued; check applies to the original v1 manifest")
    head = man["git_head"]
    rev_sha = git("rev-parse", rev).strip()
    if verbose:
        print(f"manifest sidecar digest: {side}")
        print(f"frozen git_head: {head}")
        print(f"compared revision: {rev} = {rev_sha}")
    for rel, digest in sorted(man["files"].items()):
        now = digest_at(rev, rel)
        form = "CRLF" if rel in CRLF_ENTRIES else "blob"
        if rel in ALLOWED_DRIFT:
            then = digest_at(head, rel)
            num = git("diff", "--numstat", "--no-textconv", "--no-renames", head, rev, "--", rel).split()
            adds, dels = (int(num[0]), int(num[1])) if num else (0, 0)
            ok = then == digest and dels == 0
            if verbose:
                print(f"{'OK  ' if ok else 'FAIL'} {rel}: frozen blob@git_head {form} {then[:12]} "
                      f"{'==' if then == digest else '!='} manifest; {rev} {now[:12]}; "
                      f"git diff git_head..{rev}: +{adds} -{dels}")
            if not ok:
                problems.append(f"{rel}: not an additions-only change from the frozen blob")
        else:
            ok = now == digest
            if verbose:
                print(f"{'OK  ' if ok else 'FAIL'} {rel}: {form} {now[:12]} "
                      f"{'unchanged' if ok else 'CHANGED'}")
            if not ok:
                problems.append(f"{rel}: changed since the freeze")
    # no-shadowing guard (lexical; see Limits in the module docstring)
    corpus = []
    for rel in man["files"]:
        b = blob(head if rel in ALLOWED_DRIFT else rev, rel)
        if b is not None:
            corpus.append(b.decode("utf-8", errors="replace"))
    corpus = "\n".join(corpus)
    for rel in ALLOWED_DRIFT:
        names = sorted(added_definitions(head, rev, rel))
        hits = [n for n in names if re.search(r"(?<![\w])" + re.escape(n) + r"(?![\w])", corpus, re.I)]
        if verbose:
            print(f"{'OK  ' if not hits else 'FAIL'} no-shadowing screen {rel}: added definitions "
                  f"{', '.join(names) or '(none)'}; already in the frozen set: {', '.join(hits) or 'none'}")
        if hits:
            problems.append(f"{rel}: added definition(s) {', '.join(hits)} already occur in the frozen set (possible shadowing)")
    if verbose:
        print("note: hashes, zero deletions and the lexical screen only; a manual no-reference/"
              "no-shadowing review is still required (see Limits)")
    return problems, man, man_bytes, side


def reissue(decision, date):
    if os.path.exists(V1_COPY):
        sys.exit(f"REFUSED: {V1_COPY} exists; the manifest was already re-issued")
    problems, man, man_bytes, side = check("HEAD")
    if problems:
        for p in problems:
            print(p)
        sys.exit("REFUSED: re-issue preconditions fail")
    head = git("rev-parse", "HEAD").strip()
    entries = {}
    for rel in ALLOWED_DRIFT:
        new = digest_at("HEAD", rel)
        num = git("diff", "--numstat", man["git_head"], "HEAD", "--", rel).split()
        entries[rel] = dict(old=man["files"][rel], new=new, linesAdded=int(num[0]), linesDeleted=int(num[1]))
        man["files"][rel] = new
    man["reissues"] = [dict(
        date=date, decision=decision,
        reason="additions-only changes to the listed files after the freeze (checked by this tool); that the frozen procedure is unchanged was established by manual review (design section 14)",
        previousManifestSha256=side,
        previousManifestCopy=f"{MANIFEST_REL_DIR}/SYM_FREEZE_MANIFEST.v1.json",
        gitHead=head, entries=entries,
        hashForm="committed blob bytes for every entry except tests/fixtures/published/blanciforti86_food32.csv (CRLF working-copy form), as at the freeze",
        tool="dev/prototypes/aids_direct_lm/sym_reissue_manifest.py")]
    with open(V1_COPY, "wb") as fh:
        fh.write(man_bytes)
    with open(MANIFEST, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(man, fh, indent=1, sort_keys=True)
        fh.write("\n")
    with open(SIDECAR, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{sha(read_lf(MANIFEST))}  SYM_FREEZE_MANIFEST.json\n")
    print(f"re-issued; new manifest digest {sha(read_lf(MANIFEST))}; v1 kept ({side})")


def verify(rev="HEAD"):
    bad = []
    man_bytes = read_lf(MANIFEST)
    with open(SIDECAR, "rb") as fh:
        side = fh.read().split()[0].decode()
    if sha(man_bytes) != side:
        bad.append("manifest does not match its sidecar")
    man = json.loads(man_bytes)
    for r in man.get("reissues", []):
        if sha(read_lf(os.path.join(repo_root(), r["previousManifestCopy"]))) != r["previousManifestSha256"]:
            bad.append(f"kept copy {r['previousManifestCopy']} does not match {r['previousManifestSha256']}")
    for rel, digest in sorted(man["files"].items()):
        if digest_at(rev, rel) != digest:
            bad.append(f"hash mismatch {rel} at {rev}")
    for b in bad:
        print(b)
    print(f"manifest {'OK' if not bad else 'FAILED'} against committed blobs at {rev} "
          f"({len(man['files'])} files; sidecar {side})")
    return bad


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check")
    c.add_argument("--rev", default="HEAD")
    r = sub.add_parser("reissue")
    r.add_argument("--decision", required=True)
    r.add_argument("--date", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--rev", default="HEAD")
    a = ap.parse_args()
    if a.cmd == "check":
        problems = check(a.rev)[0]
        for p in problems:
            print(p)
        print("check " + ("FAILED" if problems else "OK: re-issue preconditions hold"))
        return 1 if problems else 0
    if a.cmd == "reissue":
        reissue(a.decision, a.date)
        return 0
    return 1 if verify(a.rev) else 0


if __name__ == "__main__":
    sys.exit(main())
