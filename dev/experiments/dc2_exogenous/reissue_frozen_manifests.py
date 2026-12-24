"""Additions-only re-issue of every freeze manifest that hashes a file edited
by roadmap stage D-C2.3 (exogenous-expenditure mode; owner decision Q1 in
dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md section 12: core control-flag edits
now, additions only).

Generalizes stage A0's dev/prototypes/aids_direct_lm/sym_reissue_manifest.py
(same checks, same no-shadowing screen, same limits) to the six manifests
below, which use three manifest layouts and chain into each other:

  anderson  dev/experiments/convergence-anderson/FREEZE_MANIFEST.json (+ .sha256)
  d1        dev/experiments/pr202_stability_d1/MANIFEST.json (no sidecar)
  sym       dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json (+ .sha256)
  d2        dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json (+ .sha256)
            -- hashes the d1 and sym manifests
  prerun    dev/experiments/pr202_stability_d5/PRERUN_MANIFEST.json
            -- hashes the d2 manifest and sidecar; field d2_freeze_manifest_digest
  d5        dev/experiments/pr202_stability_d5/MANIFEST.json (+ .sha256)
            -- hashes the d2 manifest and sidecar and the prerun manifest

Usage (from the repository root or anywhere; needs git on PATH):
  python -I dev/experiments/dc2_exogenous/reissue_frozen_manifests.py check  [--rev REV]
  python -I dev/experiments/dc2_exogenous/reissue_frozen_manifests.py reissue --decision Q1 --date 2026-12-23
  python -I dev/experiments/dc2_exogenous/reissue_frozen_manifests.py verify [--rev REV]

Entry classes. For every entry of every manifest, the digest of the
committed blob at REV (in the hash form recorded for that entry, see below)
is compared with the recorded digest:
  * equal: unchanged.
  * a FROZEN FILE (not itself a manifest or sidecar of this set) that
    differs: the newest commit in its history whose blob hashes to the
    recorded digest is its frozen base; `git diff base REV` must have zero
    deleted lines (the frozen file is kept line for line), and the
    no-shadowing screen below must pass. This covers both the D-C2.3 edits
    and any earlier additions-only drift left un-re-issued by earlier stages
    (reported separately, base commit and line counts recorded).
  * a CHAINED entry (a manifest of this set, or its sidecar) that differs:
    valid iff the recorded digest is a digest that manifest had at an
    earlier issue -- the digest of one of its kept previous copies, as
    recorded in its re-issue records (and for a sidecar, the sidecar text
    "<that digest>  <name>" in LF form). The new digest is the
    re-issued manifest's (or sidecar's) digest.
  * anything else: FAIL, nothing is re-issued.

Hash forms. Each entry is hashed in the form its recorded digest was
taken in: the committed blob (LF for text=auto files), or its CRLF form;
the form is detected at the frozen base (the A0 tool's CRLF_ENTRIES case,
found automatically). The new digest uses the same form.

No-shadowing screen (lexical, as in A0): no name DEFINED on an added line
of a drifted frozen file (`proc ... = name`, `struct name {`, `#define
name`, `fn name`, `keyword name`) may occur as a word, case-insensitively,
anywhere in that manifest's frozen set (every entry in its frozen form).

Limits (as A0). Zero deleted lines does not by itself rule out an additive
redefinition or a changed behaviour reached through global state or new
struct fields' defaults; this tool proves hash identity of the base, zero
deletions and the lexical screen only. That the frozen procedures are
unchanged was established for D-C2.3 by (1) the G0 golden check
(tests/quaids_iv_regression_golden_test.e: the IV path of quaidsFit and
its siblings is bit-identical to pre-D-C2.3 on 28 fits) and (2) the
manual review recorded in dev/experiments/dc2_exogenous/README.md.

`reissue` runs `check` at HEAD, refuses if any manifest already carries a
D-C2.3 re-issue record, keeps each manifest byte for byte as
<stem>.pre-dc23.json (SYM: SYM_FREEZE_MANIFEST.v2.json, continuing A0's
naming), replaces only drifted digests, appends a record to the manifest's
`reissues` list (created if absent; d5's existing `reissue` string is
left as is), rewrites the sidecar, and processes the manifests in chain
order so every chained digest is final. `verify` re-hashes every entry at
REV and checks sidecars and kept copies.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
TOOL = "dev/experiments/dc2_exogenous/reissue_frozen_manifests.py"
STAGE = "D-C2.3"

# name, manifest path, sidecar path (or None), [(files key, path prefix)],
# kept-copy name, json sort_keys -- in chain order
MANIFESTS = [
    ("anderson", "dev/experiments/convergence-anderson/FREEZE_MANIFEST.json",
     "dev/experiments/convergence-anderson/FREEZE_MANIFEST.sha256", [("files", "")],
     "FREEZE_MANIFEST.pre-dc23.json", True),
    ("d1", "dev/experiments/pr202_stability_d1/MANIFEST.json", None,
     [("inputs", ""), ("study_files", "dev/experiments/pr202_stability_d1/"),
      ("outputs", "dev/experiments/pr202_stability_d1/")],
     "MANIFEST.pre-dc23.json", False),
    ("sym", "dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json",
     "dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.sha256", [("files", "")],
     "SYM_FREEZE_MANIFEST.v2.json", True),
    ("d2", "dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json",
     "dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.sha256", [("files", "")],
     "FREEZE_MANIFEST.pre-dc23.json", False),
    ("prerun", "dev/experiments/pr202_stability_d5/PRERUN_MANIFEST.json", None, [("files", "")],
     "PRERUN_MANIFEST.pre-dc23.json", False),
    ("d5", "dev/experiments/pr202_stability_d5/MANIFEST.json",
     "dev/experiments/pr202_stability_d5/MANIFEST.sha256", [("files", "")],
     "MANIFEST.pre-dc23.json", False),
]
# digest-valued fields outside the file lists that name a chained manifest
DIGEST_FIELDS = {"prerun": {"d2_freeze_manifest_digest": "d2"}}

DEF_PATTERNS = (
    re.compile(r"^\s*proc\b[^=]*=\s*([A-Za-z_]\w*)", re.I),
    re.compile(r"^\s*struct\s+([A-Za-z_]\w*)\s*\{", re.I),
    re.compile(r"^\s*#define\s+([A-Za-z_]\w*)", re.I),
    re.compile(r"^\s*(?:fn|keyword)\s+([A-Za-z_]\w*)", re.I),
)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def lf(b):
    return b.replace(b"\r\n", b"\n")


def crlf(b):
    return lf(b).replace(b"\n", b"\r\n")


FORMS = {"blob": lambda b: b, "lf": lf, "crlf": crlf}


def git(*args, binary=False):
    out = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=True)
    return out.stdout if binary else out.stdout.decode("utf-8")


_blob_cache = {}


def blob(rev, rel):
    key = (rev, rel)
    if key not in _blob_cache:
        try:
            _blob_cache[key] = git("show", f"{rev}:{rel}", binary=True)
        except subprocess.CalledProcessError:
            _blob_cache[key] = None
    return _blob_cache[key]


def read_lf(rel):
    with open(os.path.join(ROOT, rel), "rb") as fh:
        return lf(fh.read())


def entries(man, sections):
    for key, prefix in sections:
        for rel, digest in man.get(key, {}).items():
            yield key, rel, prefix + rel, digest


def frozen_base(full, digest, rev):
    """newest commit (at or before rev) whose blob of `full` hashes to
    digest in some form -> (commit, form) or None"""
    for c in git("log", "--format=%H", rev, "--", full).split():
        b = blob(c, full)
        if b is None:
            continue
        for fname, f in FORMS.items():
            if sha(f(b)) == digest:
                return c, fname
    return None


def added_definitions(base, rev, full):
    out = git("diff", "--no-textconv", "--no-renames", "-U0", base, rev, "--", full)
    names = set()
    for line in out.splitlines():
        if line.startswith("+") and not line.startswith("+++"):
            for pat in DEF_PATTERNS:
                m = pat.match(line[1:])
                if m:
                    names.add(m.group(1))
    return names


def numstat(base, rev, full):
    num = git("diff", "--numstat", "--no-textconv", "--no-renames", base, rev, "--", full).split()
    return (int(num[0]), int(num[1])) if num else (0, 0)


def historic_digests(name, rev):
    """digests manifest `name` had at earlier issues: previous-copy digests
    recorded in its re-issue records (any stage), each checked against the
    kept copy at rev"""
    cfg = cfgs()[name]
    b = blob(rev, cfg["path"])
    if b is None:
        return set(), []
    man = json.loads(lf(b))
    out, bad = set(), []
    for r in man.get("reissues", []):
        d = r.get("previousManifestSha256")
        copy = r.get("previousManifestCopy")
        if d is None or copy is None:
            continue
        kb = blob(rev, copy)
        if kb is None or sha(lf(kb)) != d:
            bad.append(f"{name}: kept copy {copy} missing or not {d[:12]} at {rev}")
        else:
            out.add(d)
    return out, bad


def cfgs():
    return {m[0]: dict(name=m[0], path=m[1], sidecar=m[2], sections=m[3], copy=m[4], sort=m[5])
            for m in MANIFESTS}


def chained_owner(full):
    for name, c in cfgs().items():
        if full == c["path"]:
            return name, "manifest"
        if c["sidecar"] and full == c["sidecar"]:
            return name, "sidecar"
    return None, None


def sidecar_text(digest, manifest_path):
    return f"{digest}  {os.path.basename(manifest_path)}\n".encode()


def check_manifest(name, rev, verbose=True, pending=None):
    """classify every entry; returns (problems, plan) where plan lists the
    entries to change: (key, rel, full, kind, info). `pending` maps chained
    manifest name -> its digest at the previous issue (for checks run
    before that manifest is re-issued in this same run)."""
    c = cfgs()[name]
    problems, plan = [], []
    mb = blob(rev, c["path"])
    if mb is None:
        return [f"{name}: manifest {c['path']} not in {rev}"], plan
    man = json.loads(lf(mb))
    if c["sidecar"]:
        sb = blob(rev, c["sidecar"])
        if sb is None or sb.split()[0].decode() != sha(lf(mb)):
            problems.append(f"{name}: sidecar does not match the manifest at {rev}")
    if any(r.get("stage") == STAGE for r in man.get("reissues", [])):
        problems.append(f"{name}: already carries a {STAGE} re-issue record")
    frozen_corpus_parts, drifted = [], []
    for key, rel, full, digest in entries(man, c["sections"]):
        b = blob(rev, full)
        now = {fn: (None if b is None else sha(f(b))) for fn, f in FORMS.items()}
        owner, kind = chained_owner(full)
        if owner is not None and pending and owner in pending and digest in now.values():
            # unchanged today, but its owner is re-issued earlier in this
            # same run: it must follow the owner's new digest
            if verbose:
                print(f"  OK   chained {kind} {full}: current; follows the re-issue of {owner}")
            plan.append((key, rel, full, "chained-" + kind, dict(old=digest, owner=owner)))
            continue
        if digest in now.values():
            if b is not None:
                frozen_corpus_parts.append(b)
            continue
        if owner is not None:
            hist, bad = historic_digests(owner, rev)
            problems += bad
            if pending and owner in pending:
                hist.add(pending[owner])
            ok = False
            if kind == "manifest":
                ok = digest in hist
            else:
                ok = any(sha(sidecar_text(h, cfgs()[owner]["path"])) == digest for h in hist)
            if verbose:
                print(f"  {'OK  ' if ok else 'FAIL'} chained {kind} {full}: recorded {digest[:12]} "
                      f"{'is an earlier issue of ' + owner if ok else 'is not a recorded earlier issue'}")
            if ok:
                plan.append((key, rel, full, "chained-" + kind, dict(old=digest, owner=owner)))
            else:
                problems.append(f"{name}: chained entry {full} not traceable to an earlier issue")
            continue
        base = frozen_base(full, digest, rev)
        if base is None:
            problems.append(f"{name}: {full} changed and no commit in its history hashes to the recorded digest")
            if verbose:
                print(f"  FAIL {full}: no frozen base found")
            continue
        commit, form = base
        adds, dels = numstat(commit, rev, full)
        ok = dels == 0
        if verbose:
            print(f"  {'OK  ' if ok else 'FAIL'} {full}: frozen base {commit[:10]} ({form}); "
                  f"git diff base..{rev}: +{adds} -{dels}")
        if not ok:
            problems.append(f"{name}: {full} is not an additions-only change from its frozen base")
        bb = blob(commit, full)
        frozen_corpus_parts.append(bb)
        drifted.append((full, commit))
        plan.append((key, rel, full, "frozen", dict(old=digest, base=commit, form=form,
                                                    linesAdded=adds, linesDeleted=dels)))
    corpus = b"\n".join(p for p in frozen_corpus_parts if p is not None).decode("utf-8", errors="replace")
    for full, commit in drifted:
        names = sorted(added_definitions(commit, rev, full))
        hits = [n for n in names if re.search(r"(?<![\w])" + re.escape(n) + r"(?![\w])", corpus, re.I)]
        if verbose:
            print(f"  {'OK  ' if not hits else 'FAIL'} no-shadowing {full}: {len(names)} added definition(s); "
                  f"already in the frozen set: {', '.join(hits) or 'none'}")
        if hits:
            problems.append(f"{name}: {full} adds definition(s) {', '.join(hits)} already in the frozen set")
    for field, owner in DIGEST_FIELDS.get(name, {}).items():
        val = man.get(field)
        cur = sha(lf(blob(rev, cfgs()[owner]["path"])))
        if val == cur and not (pending and owner in pending):
            continue
        hist, bad = historic_digests(owner, rev)
        if pending and owner in pending:
            hist.add(pending[owner])
        ok = val in hist or val == cur
        if verbose:
            print(f"  {'OK  ' if ok else 'FAIL'} field {field}: {str(val)[:12]} "
                  f"{'is an earlier issue of ' + owner if ok else 'not traceable'}")
        if ok:
            plan.append((None, field, None, "field", dict(old=val, owner=owner)))
        else:
            problems.append(f"{name}: field {field} not traceable to an earlier issue of {owner}")
    return problems, plan


def check(rev="HEAD", verbose=True):
    allp = {}
    pending = {}
    for name in cfgs():
        if verbose:
            print(f"== {name}: {cfgs()[name]['path']}")
        p, plan = check_manifest(name, rev, verbose, pending)
        allp[name] = (p, plan)
        if plan:
            # this manifest will change: its current digest becomes an
            # earlier issue for the manifests later in the chain
            pending[name] = sha(lf(blob(rev, cfgs()[name]["path"])))
    if verbose:
        print("note: hashes, zero deletions and the lexical screen only; behaviour identity rests on the G0 "
              "golden check and the manual review (see the module docstring)")
    return allp


def dump(man, sort):
    return (json.dumps(man, indent=1, sort_keys=sort) + "\n").encode()


def reissue(decision, date):
    status = git("status", "--porcelain").strip()
    if status:
        sys.exit("REFUSED: working tree not clean; commit first (the tool hashes committed blobs at HEAD)")
    allp = check("HEAD", verbose=True)
    probs = [p for v in allp.values() for p in v[0]]
    if probs:
        for p in probs:
            print(p)
        sys.exit("REFUSED: re-issue preconditions fail")
    head = git("rev-parse", "HEAD").strip()
    newdig = {}
    for name, c in cfgs().items():
        plan = allp[name][1]
        if not plan:
            print(f"{name}: nothing drifted, not re-issued")
            continue
        old_bytes = read_lf(c["path"])
        old_d = sha(old_bytes)
        man = json.loads(old_bytes)
        rec_entries = {}
        for key, rel, full, kind, info in plan:
            if kind == "frozen":
                new = sha(FORMS[info["form"]](blob("HEAD", full)))
                man[key][rel] = new
                rec_entries[full] = dict(kind="frozen-additions-only", old=info["old"], new=new,
                                         frozenBase=info["base"], hashForm=info["form"],
                                         linesAdded=info["linesAdded"], linesDeleted=info["linesDeleted"])
            elif kind == "field":
                new = newdig[info["owner"]]
                man[rel] = new
                rec_entries["field:" + rel] = dict(kind="chained-digest-field", old=info["old"], new=new)
            else:
                owner = info["owner"]
                if kind == "chained-manifest":
                    new = newdig[owner]
                else:
                    new = sha(sidecar_text(newdig[owner], cfgs()[owner]["path"]))
                man[key][rel] = new
                rec_entries[full] = dict(kind=kind, old=info["old"], new=new)
        copy_rel = os.path.dirname(c["path"]) + "/" + c["copy"]
        if os.path.exists(os.path.join(ROOT, copy_rel)):
            sys.exit(f"REFUSED: {copy_rel} exists")
        man.setdefault("reissues", []).append(dict(
            stage=STAGE, date=date, decision=decision,
            reason="additions-only changes to frozen files (D-C2.3 exogenous-expenditure mode, plus any earlier "
                   "additions-only drift not re-issued before), and digests of re-issued manifests of the same "
                   "chain; checked by the tool; behaviour identity: G0 golden check + manual review "
                   "(dev/experiments/dc2_exogenous/README.md)",
            previousManifestSha256=old_d, previousManifestCopy=copy_rel, gitHead=head,
            entries=rec_entries, tool=TOOL))
        with open(os.path.join(ROOT, copy_rel), "wb") as fh:
            fh.write(old_bytes)
        nb = dump(man, c["sort"])
        with open(os.path.join(ROOT, c["path"]), "wb") as fh:
            fh.write(nb)
        newdig[name] = sha(nb)
        if c["sidecar"]:
            with open(os.path.join(ROOT, c["sidecar"]), "wb") as fh:
                fh.write(sidecar_text(newdig[name], c["path"]))
        print(f"{name}: re-issued {len(rec_entries)} entr{'y' if len(rec_entries) == 1 else 'ies'}; "
              f"{old_d[:12]} -> {newdig[name][:12]}; previous kept as {copy_rel}")


def verify(rev="HEAD"):
    bad = []
    for name, c in cfgs().items():
        mb = blob(rev, c["path"])
        man = json.loads(lf(mb))
        md = sha(lf(mb))
        if c["sidecar"] and blob(rev, c["sidecar"]).split()[0].decode() != md:
            bad.append(f"{name}: sidecar mismatch")
        _, hb = historic_digests(name, rev)
        bad += hb
        n = 0
        for key, rel, full, digest in entries(man, c["sections"]):
            b = blob(rev, full)
            n += 1
            if b is None or digest not in {sha(f(b)) for f in FORMS.values()}:
                bad.append(f"{name}: hash mismatch {full}")
        for field, owner in DIGEST_FIELDS.get(name, {}).items():
            if man.get(field) != sha(lf(blob(rev, cfgs()[owner]["path"]))):
                bad.append(f"{name}: field {field} does not match {owner}")
        print(f"{name}: {n} entries checked; manifest {md[:12]}")
    for b in bad:
        print(b)
    print(f"verify {'OK' if not bad else 'FAILED'} at {rev}")
    return bad


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check").add_argument("--rev", default="HEAD")
    r = sub.add_parser("reissue")
    r.add_argument("--decision", required=True)
    r.add_argument("--date", required=True)
    sub.add_parser("verify").add_argument("--rev", default="HEAD")
    a = ap.parse_args()
    if a.cmd == "check":
        allp = check(a.rev)
        probs = [p for v in allp.values() for p in v[0]]
        for p in probs:
            print(p)
        print("check " + ("FAILED" if probs else "OK: re-issue preconditions hold"))
        return 1 if probs else 0
    if a.cmd == "reissue":
        reissue(a.decision, a.date)
        return 0
    return 1 if verify(a.rev) else 0


if __name__ == "__main__":
    sys.exit(main())
