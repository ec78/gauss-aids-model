"""Pinned re-issue of the freeze-manifest chain that hashes src/quaids.src,
for owner decision O16 (2026-12-31): quaidsFit() labels linear = 0,
maxiter = 1 as "Stone QUAIDS" (tier Experimental) instead of "LA-AIDS".

EXPERIMENT ONLY. Reuses the D-C2.3 chain tool
dev/experiments/dc2_exogenous/reissue_frozen_manifests.py by import (that
file is itself frozen in several of these manifests and is not edited):
its manifest classes, chain handling, hash forms, no-shadowing screen and
`verify` are used unchanged, with three differences:

  * the manifest set is the D-C2.3 chain plus the A1 covariance freeze
    (which hashes the symmetry manifest, its sidecar, and records the
    symmetry digest in a field) and the TVP speed T2 freeze and pre-run
    manifests (the pre-run records the freeze digest in a field);
  * a frozen entry may differ ONLY if it is one of PINNED, and only from
    its pinned previous digest to its pinned new digest (git blob id and
    LF SHA-256 at REV); the D-C2.3 rule (zero deleted lines from the
    frozen base) and its no-shadowing screen must also hold. Any other
    drifted frozen file fails, even if additions-only;
  * kept copies are named <stem>.pre-o16.json next to their manifest
    (SYM: SYM_FREEZE_MANIFEST.v3.json, continuing A0/D-C2.3), except the
    TVP T2 pair, whose copies go to this directory: its pre-run manifest
    covers every git-tracked file in the T2 directory, so a copy there
    would add a covered-but-unlisted file.

Usage (needs git on PATH; hashes committed blobs, never the working tree):
  python -I dev/experiments/o16_stone_quaids_label/reissue_o16.py check  [--rev REV]
  python -I dev/experiments/o16_stone_quaids_label/reissue_o16.py reissue --decision TEXT --date YYYY-MM-DD
  python -I dev/experiments/o16_stone_quaids_label/reissue_o16.py verify [--rev REV]

`check` also requires each manifest to be exactly its pinned pre-O16
issue (PRIOR) and the sources at REV to be the pinned blobs.

`verify` rebuilds each expected re-issued manifest from its kept copy
(which must be the PRIOR issue) with only the permitted substitutions and
one matching O16 record, and requires byte equality with the committed
manifest and its sidecar (verify_rebuild); then it runs the D-C2.3
`verify` over this manifest set (every entry re-hashed at REV in its
recorded form). Negative tests: test_reissue_o16.py (no GAUSS).

Reach (why the pinned change does not alter any frozen result; recorded
in dev/ROADMAP.md O16 and in each record): the change only adds lines,
which assign the string qOut.model = "Stone QUAIDS" (and the scenario
engine's label) when linear == 0 and maxiter == 1. No estimate, variance,
seed or iteration changes. No frozen harness, analyzer or gate reads
qOut.model or the scenario tier for that combination: the only harness
reads of .model are print labels (dc2_size_power_d4/dc2_prereq.e) on
linear = 1 cells; the PR-202 and convergence-anderson Stone-QUAIDS start
fits never read .model; the analyzers key models by integer codes.
"""
import argparse
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL_DIR = "dev/experiments/o16_stone_quaids_label"
TOOL = f"{REL_DIR}/reissue_o16.py"
STAGE = "O16"

_spec = importlib.util.spec_from_file_location(
    "dc23", os.path.join(ROOT, "dev", "experiments", "dc2_exogenous", "reissue_frozen_manifests.py"))
m = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m)

# name, manifest, sidecar, sections, kept copy (path relative to the
# manifest's directory, or repository-relative when it contains a '/'),
# json sort_keys -- in chain order
MANIFESTS = [
    ("anderson", "dev/experiments/convergence-anderson/FREEZE_MANIFEST.json",
     "dev/experiments/convergence-anderson/FREEZE_MANIFEST.sha256", [("files", "")],
     "FREEZE_MANIFEST.pre-o16.json", True),
    ("d1", "dev/experiments/pr202_stability_d1/MANIFEST.json", None,
     [("inputs", ""), ("study_files", "dev/experiments/pr202_stability_d1/"),
      ("outputs", "dev/experiments/pr202_stability_d1/")],
     "MANIFEST.pre-o16.json", False),
    ("sym", "dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json",
     "dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.sha256", [("files", "")],
     "SYM_FREEZE_MANIFEST.v3.json", True),
    ("d2", "dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json",
     "dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.sha256", [("files", "")],
     "FREEZE_MANIFEST.pre-o16.json", False),
    ("prerun", "dev/experiments/pr202_stability_d5/PRERUN_MANIFEST.json", None, [("files", "")],
     "PRERUN_MANIFEST.pre-o16.json", False),
    ("d5", "dev/experiments/pr202_stability_d5/MANIFEST.json",
     "dev/experiments/pr202_stability_d5/MANIFEST.sha256", [("files", "")],
     "MANIFEST.pre-o16.json", False),
    ("a1", "dev/experiments/a1_covariance/FREEZE_MANIFEST.json",
     "dev/experiments/a1_covariance/FREEZE_MANIFEST.sha256", [("files", "")],
     "FREEZE_MANIFEST.pre-o16.json", False),
    ("t2", "dev/experiments/tvp_speed_t2/FREEZE_MANIFEST.json",
     "dev/experiments/tvp_speed_t2/FREEZE_MANIFEST.sha256", [("files", "")],
     f"{REL_DIR}/kept/tvp_speed_t2.FREEZE_MANIFEST.pre-o16.json", False),
    ("t2prerun", "dev/experiments/tvp_speed_t2/PRERUN_MANIFEST.json",
     "dev/experiments/tvp_speed_t2/PRERUN_MANIFEST.sha256", [("files", "")],
     f"{REL_DIR}/kept/tvp_speed_t2.PRERUN_MANIFEST.pre-o16.json", False),
]
DIGEST_FIELDS = {"prerun": {"d2_freeze_manifest_digest": "d2"},
                 "a1": {"sym_freeze_manifest_digest": "sym"},
                 "t2prerun": {"freeze_manifest_digest": "t2"}}

# The only frozen files allowed to differ, pinned by content (git blob id
# and SHA-256 of the LF bytes) on both sides. Commits are provenance only.
PINNED = {
    "src/quaids.src": dict(
        old_blob="4c29795a106ecc2de59a0193d3e9a52d8dac4bad",
        old_sha256="115d0e0bd5d70103e913afcdceb51315daad441964049991c05c3276ac0ebcd1",
        blob="e0615c6963681f51b6fb4a3d0e18626495d6f993",
        sha256="0a8c72e9057a00dec120cded370a52dd72a7cefc922fc64f19de8562458f1bc4",
        provenance="33a8e0e + df16d3e (branch ec78/stage-a-docs-correctness), owner decision O16"),
    "src/quaidsscenario.src": dict(
        old_blob="d28b383dba277288a41c24bf4b94355ef91f9c17",
        old_sha256="6a4a9de723a1877da003c7f9d5115b95896dc24c4323cc454e5f1a41e27ad1c9",
        blob="6b910ed3dbfe906f471dc3740567f01df52e33a7",
        sha256="cfc5f9643803918dd1d37bb0e21600132b6ae409b58b7b5a0c727cc7e8636fa0",
        provenance="33a8e0e (branch ec78/stage-a-docs-correctness), owner decision O16"),
}

# Digest (LF bytes) of each manifest at its issue before O16 -- the trusted
# previous state. `check` requires the current manifest to be exactly this
# before a re-issue; `verify` requires the kept copy to be exactly this and
# rebuilds the expected re-issued manifest from it.
PRIOR = {
    "anderson": "9c8b281be3a65daabcf48bce89d8a0c284194bc20b0c8e673d226c9540a4784c",
    "d1": "1cd0bf373e55d99e8a8b12965101f3ba22d5a89591847cffaf8133d5bb090f44",
    "sym": "85860db9d4b0c8db24f9b4353755dbd09814e5ba8b1393b676575224fc3e71aa",
    "d2": "b8a04adc17f9f3909569edc4460ee43e703d41e1d2c6a98a3445fdd6c27d818e",
    "prerun": "abcf7651682c08fd08d78e66c182d693eabd42c32419ec5c352b7ec3623967da",
    "d5": "3e8da47bbb71a8e631f0347bb294e119a0100d4cf4df4789b085f0507e572420",
    "a1": "095789d5853d68c2f64b87a74c46317102dbbe0cf2ae0a79b3918c201c30b61b",
    "t2": "066fabf5d4b92d579e48bca1e9860ef5108fe297a3b5b25a00b9b4c62b479aeb",
    "t2prerun": "09b9d53087037c6bc492eeb23065b3063bdd14a31df27827973adaedadc39e87",
}

REACH = ("additions only: the added lines set the label string qOut.model = \"Stone QUAIDS\" (and the "
         "scenario engine's _qsModelName) when linear == 0 and maxiter == 1; no estimate, variance, seed, "
         "iteration or gate changes; no frozen harness, analyzer or gate reads qOut.model or the scenario "
         "tier for that combination (the PR-202/convergence-anderson Stone-QUAIDS start fits never read "
         ".model; dc2_prereq.e prints .model on linear = 1 cells only; analyzers key models by integer "
         "codes); see dev/ROADMAP.md O16")


def install():
    m.MANIFESTS = MANIFESTS
    m.DIGEST_FIELDS = DIGEST_FIELDS
    m.STAGE = STAGE
    m.TOOL = TOOL
    m._blob_cache.clear()


def copy_path(c):
    return c["copy"] if "/" in c["copy"] else os.path.dirname(c["path"]) + "/" + c["copy"]


def blob_id(rev, rel):
    try:
        return m.git("rev-parse", f"{rev}:{rel}").strip()
    except Exception:
        return "missing"


def pin_problems(name, plan, rev, verbose):
    """D-C2.3 classified `plan`; allow a frozen drift only for PINNED."""
    bad = []
    for key, rel, full, kind, info in plan:
        if kind != "frozen":
            continue
        pin = PINNED.get(full)
        if pin is None:
            bad.append(f"{name}: {full} changed but is not an O16 pinned file")
            continue
        b = m.blob(rev, full)
        now_lf = m.sha(m.lf(b)) if b is not None else "missing"
        ok = (info["old"] == pin["old_sha256"] and info["form"] in ("blob", "lf")
              and blob_id(rev, full) == pin["blob"] and now_lf == pin["sha256"]
              and blob_id(info["base"], full) == pin["old_blob"] and info["linesDeleted"] == 0)
        if verbose:
            print(f"  {'OK  ' if ok else 'FAIL'} pinned {full}: {pin['old_sha256'][:12]} -> {pin['sha256'][:12]} "
                  f"(blob {pin['old_blob'][:10]} -> {pin['blob'][:10]}; +{info['linesAdded']} -{info['linesDeleted']})")
        if not ok:
            bad.append(f"{name}: {full} is not the pinned O16 change")
    return bad


def check(rev="HEAD", verbose=True):
    install()
    allp, pending = {}, {}
    for name in m.cfgs():
        if verbose:
            print(f"== {name}: {m.cfgs()[name]['path']}")
        p, plan = m.check_manifest(name, rev, verbose, pending)
        p = p + pin_problems(name, plan, rev, verbose)
        cur = m.blob(rev, m.cfgs()[name]["path"])
        cur_d = m.sha(m.lf(cur)) if cur is not None else "missing"
        if cur_d != PRIOR[name]:
            p.append(f"{name}: manifest digest {cur_d[:12]} is not the pinned pre-O16 issue {PRIOR[name][:12]}")
        elif verbose:
            print(f"  OK   manifest is the pinned pre-O16 issue {PRIOR[name][:12]}")
        for full, pin in PINNED.items():
            if blob_id(rev, full) != pin["blob"]:
                p.append(f"{name}: {full} at {rev} is not the pinned O16 blob {pin['blob'][:12]}")
        allp[name] = (p, plan)
        if plan:
            pending[name] = m.sha(m.lf(m.blob(rev, m.cfgs()[name]["path"])))
    return allp


def reissue(decision, date):
    if m.git("status", "--porcelain").strip():
        sys.exit("REFUSED: working tree not clean; commit first (the tool hashes committed blobs at HEAD)")
    allp = check("HEAD", verbose=True)
    probs = [p for v in allp.values() for p in v[0]]
    if probs:
        print("\n".join(probs))
        sys.exit("REFUSED: re-issue preconditions fail")
    head = m.git("rev-parse", "HEAD").strip()
    newdig = {}
    for name, c in m.cfgs().items():
        plan = allp[name][1]
        if not plan:
            print(f"{name}: nothing to change, not re-issued")
            continue
        old_bytes = m.read_lf(c["path"])
        old_d = m.sha(old_bytes)
        man = json.loads(old_bytes)
        rec = {}
        for key, rel, full, kind, info in plan:
            if kind == "frozen":
                new = m.sha(m.FORMS[info["form"]](m.blob("HEAD", full)))
                man[key][rel] = new
                pin = PINNED[full]
                rec[full] = dict(kind="pinned-modification", old=info["old"], new=new,
                                 previousBlob=pin["old_blob"], blob=pin["blob"], frozenBase=info["base"],
                                 hashForm=info["form"], linesAdded=info["linesAdded"],
                                 linesDeleted=info["linesDeleted"], provenance=pin["provenance"])
            elif kind == "field":
                new = newdig[info["owner"]]
                man[rel] = new
                rec["field:" + rel] = dict(kind="chained-digest-field", old=info["old"], new=new)
            else:
                owner = info["owner"]
                new = (newdig[owner] if kind == "chained-manifest"
                       else m.sha(m.sidecar_text(newdig[owner], m.cfgs()[owner]["path"])))
                man[key][rel] = new
                rec[full] = dict(kind=kind, old=info["old"], new=new)
        cp = copy_path(c)
        if os.path.exists(os.path.join(ROOT, cp)):
            sys.exit(f"REFUSED: {cp} exists")
        man.setdefault("reissues", []).append(dict(
            stage=STAGE, date=date, decision=decision,
            reason=("one pinned modification of src/quaids.src (and, where hashed, src/quaidsscenario.src) "
                    "for the Stone QUAIDS model label, and digests of re-issued manifests of the same chain; "
                    "every other entry is unchanged"),
            reach=REACH, previousManifestSha256=old_d, previousManifestCopy=cp, gitHead=head,
            entries=rec, tool=TOOL))
        os.makedirs(os.path.dirname(os.path.join(ROOT, cp)), exist_ok=True)
        with open(os.path.join(ROOT, cp), "wb") as fh:
            fh.write(old_bytes)
        nb = m.dump(man, c["sort"])
        with open(os.path.join(ROOT, c["path"]), "wb") as fh:
            fh.write(nb)
        newdig[name] = m.sha(nb)
        if c["sidecar"]:
            with open(os.path.join(ROOT, c["sidecar"]), "wb") as fh:
                fh.write(m.sidecar_text(newdig[name], c["path"]))
        print(f"{name}: re-issued {len(rec)} entr{'y' if len(rec) == 1 else 'ies'}; "
              f"{old_d[:12]} -> {newdig[name][:12]}; previous kept as {cp}")


def _entry_digests(man, c):
    return {full: d for _k, _r, full, d in m.entries(man, c["sections"])}


def verify_rebuild(rev="HEAD"):
    """Exact reconstruction (call install() first). For each manifest in
    chain order: the kept copy is the pinned pre-O16 issue; the expected
    re-issued manifest is that copy with ONLY the permitted substitutions
    (each PINNED source entry from its pinned old to its pinned new digest,
    each chained manifest/sidecar entry and digest field to the expected new
    digest of its owner) and exactly one appended O16 record whose fields
    and entries match those substitutions; it must equal the committed
    manifest byte for byte, and the sidecar must name its digest. The
    sources at REV must be the pinned blobs. Returns a list of problems."""
    bad, newdig = [], {}
    for full, pin in PINNED.items():
        if blob_id(rev, full) != pin["blob"]:
            bad.append(f"{full} at {rev} is not the pinned O16 blob {pin['blob'][:12]}")
    owners = {}
    for name, c in m.cfgs().items():
        owners[c["path"]] = (name, "manifest")
        if c["sidecar"]:
            owners[c["sidecar"]] = (name, "sidecar")
    for name, c in m.cfgs().items():
        cur_b = m.blob(rev, c["path"])
        kept_b = m.blob(rev, copy_path(c))
        if cur_b is None or kept_b is None:
            bad.append(f"{name}: manifest or kept copy {copy_path(c)} not committed at {rev}")
            continue
        cur_b, kept_b = m.lf(cur_b), m.lf(kept_b)
        if m.sha(kept_b) != PRIOR[name]:
            bad.append(f"{name}: kept copy is not the pinned pre-O16 issue {PRIOR[name][:12]}")
            continue
        prior, cur = json.loads(kept_b), json.loads(cur_b)
        exp = json.loads(kept_b)
        exp_entries = {}
        for key, rel, full, old in m.entries(prior, c["sections"]):
            if full in PINNED:
                pin = PINNED[full]
                if old != pin["old_sha256"]:
                    bad.append(f"{name}: pre-O16 entry {full} is not the pinned old digest")
                exp[key][rel] = pin["sha256"]
                exp_entries[full] = dict(kind="pinned-modification", old=old, new=pin["sha256"],
                                         previousBlob=pin["old_blob"], blob=pin["blob"])
            elif full in owners and owners[full][0] in newdig:
                owner, kind = owners[full]
                new = (newdig[owner] if kind == "manifest"
                       else m.sha(m.sidecar_text(newdig[owner], m.cfgs()[owner]["path"])))
                exp[key][rel] = new
                exp_entries[full] = dict(kind="chained-" + kind, old=old, new=new)
        for field, owner in DIGEST_FIELDS.get(name, {}).items():
            if owner in newdig:
                exp_entries["field:" + field] = dict(kind="chained-digest-field", old=prior.get(field),
                                                     new=newdig[owner])
                exp[field] = newdig[owner]
        hist = prior.get("reissues", [])
        recs = cur.get("reissues", [])
        if len(recs) != len(hist) + 1 or recs[:len(hist)] != hist:
            bad.append(f"{name}: re-issue history is not the prior history plus exactly one record")
            continue
        rec = recs[-1]
        want = dict(stage=STAGE, previousManifestSha256=PRIOR[name], previousManifestCopy=copy_path(c), tool=TOOL)
        for k, v in want.items():
            if rec.get(k) != v:
                bad.append(f"{name}: O16 record field {k!r} is {rec.get(k)!r}, expected {v!r}")
        got = rec.get("entries", {})
        if set(got) != set(exp_entries):
            bad.append(f"{name}: O16 record entries {sorted(got)} differ from the permitted substitutions "
                       f"{sorted(exp_entries)}")
        for full, e in exp_entries.items():
            g = got.get(full, {})
            for k, v in e.items():
                if g.get(k) != v:
                    bad.append(f"{name}: O16 record entry {full} field {k!r} is {g.get(k)!r}, expected {v!r}")
            if e["kind"] == "pinned-modification":
                base = g.get("frozenBase", "")
                if g.get("hashForm") not in ("blob", "lf") or g.get("linesDeleted") != 0 \
                        or blob_id(base, full) != e["previousBlob"]:
                    bad.append(f"{name}: O16 record entry {full} has an invalid frozen base, form or deletions")
        exp["reissues"] = hist + [rec]
        exp_b = m.dump(exp, c["sort"])
        if exp_b != cur_b:
            bad.append(f"{name}: committed manifest differs from the prior issue with only the permitted "
                       f"O16 substitutions (expected {m.sha(exp_b)[:12]}, committed {m.sha(cur_b)[:12]})")
        newdig[name] = m.sha(exp_b)
        if c["sidecar"]:
            sb = m.blob(rev, c["sidecar"])
            if sb is None or m.lf(sb) != m.sidecar_text(newdig[name], c["path"]):
                bad.append(f"{name}: sidecar does not name the expected manifest digest {newdig[name][:12]}")
    return bad


def verify(rev="HEAD"):
    install()
    bad = verify_rebuild(rev)
    bad += list(m.verify(rev))
    for b in bad:
        print(b)
    print(f"O16 verify {'OK' if not bad else 'FAILED'} at {rev}")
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
        probs = [p for v in check(a.rev).values() for p in v[0]]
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
