"""Pinned re-issue of every freeze manifest that hashes a file changed by
stage D of the fresh-user audit (owner decision O18, 2027-01-01), plus the
additions-only re-issue of the D-C2.3 G0 print golden.

EXPERIMENT ONLY. Stage D edits twelve src/ files and the changes are not
additions only (message text, comments, a rewritten quaidsSlutzky body).
The O16 pattern is kept: each changed file is pinned by content on both
sides (git blob id and LF SHA-256, before at BASE and after at REV), every
previous manifest is kept, and `verify` rebuilds each re-issued manifest
from its kept copy with only the permitted substitutions and one O18
record and requires byte equality. What differs from O16 is only that a
pinned file may have deleted lines; a drift in any file that is not
pinned still fails, whether or not it is additions only.

Two manifest families:

  * the D-C2.3 chain plus A1 and TVP T2 (the O16 set, same order, digest
    fields and sidecars), through the frozen D-C2.3 tool
    dev/experiments/dc2_exogenous/reissue_frozen_manifests.py, imported
    unchanged. The pinned files they hash: src/quaids.sdf, src/quaids.src,
    src/quaidsslutzky.src (all nine that hash sources) and
    src/quaidsrobust.src (A1). Kept copies: <stem>.pre-o18.json next to the
    manifest; symmetry SYM_FREEZE_MANIFEST.v4.json; the T2 pair in kept/
    here (its pre-run manifest covers every tracked file in its directory);
  * D-C2.2 (dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json, which
    hashes the whole src/ tree): a fifth issue with all twelve pins,
    through dc2_reissue_manifest.py, imported unchanged. The fourth issue is
    kept as FREEZE_MANIFEST.r4.json.

The earlier issues are verified at BASE (the last commit where they are
the current issues): `verify` runs the O16 chain verify and the D-C2.2
verify at BASE, then checks that each kept pre-O18 copy is that BASE
manifest byte for byte, so the chain v1 -> ... -> O16/O17 -> O18 is
checked end to end.

G0 print golden: tests/fixtures/g0/g0_print_golden.txt is re-issued
additions only (printQuaids' warning for a fit that did not converge adds
one 4-line block before fits 3 and 4); the original is kept as
g0_print_golden.pre-o18.txt. `verify` checks the kept copy against the
digest recorded when it was generated (sha256 a81f52c4... of the CRLF
file, dev/experiments/dc2_exogenous/README.md) and against BASE, the new
golden against its pin, and that the new golden is the old one plus
exactly the two blocks at lines 348 and 844 (the GAUSS test
tests/quaids_iv_regression_golden_test.e checks the same, with negative
cases).

Usage (git on PATH; hashes committed blobs, never the working tree):
  python -I dev/experiments/o18_stage_d_behaviour/reissue_o18.py check   [--rev REV]
  python -I dev/experiments/o18_stage_d_behaviour/reissue_o18.py reissue --decision TEXT --date YYYY-MM-DD
  python -I dev/experiments/o18_stage_d_behaviour/reissue_o18.py verify  [--rev REV]
Negative tests: test_reissue_o18.py (no GAUSS).

Reach (why no frozen result depends on the changed behaviour; recorded in
dev/ROADMAP.md O18 and in each record) is REACH below.
"""
import argparse
import importlib.util
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL_DIR = "dev/experiments/o18_stage_d_behaviour"
TOOL = f"{REL_DIR}/reissue_o18.py"
STAGE = "O18"
# last commit where O16 (chain) and O17 (D-C2.2) are the current issues
BASE = "177816f52dbf339fb98c05af09dd4ada04ea0c2d"


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m = _load("dc23", "dev/experiments/dc2_exogenous/reissue_frozen_manifests.py")
o16 = _load("reissue_o16", "dev/experiments/o16_stone_quaids_label/reissue_o16.py")
t = _load("dc22", "dev/experiments/dc2_size_power_d2/dc2_reissue_manifest.py")

# BEGIN PINS (content pins: git blob id and SHA-256 of the LF bytes, at BASE and after)
PINNED = {
    "src/pubtable_quaids.src": dict(old_blob="5aa8170bae7d3b19f185272b2f10f528cb174b38", old_sha256="47a5c1ab5b119c30d46b4ad9df9958ffd8b3ee09c855aac564a7c456117096d3",
        blob="4746013f2f859140efafacf84f97fdb3391c363c", sha256="a5ebdd1a4a8d0e0386951e1d19db3f6048d92e341f23417b9bf6beaa7862f31c"),
    "src/pubtable_quaidsext.src": dict(old_blob="aaa9e957a9da981961a54da2ddc3e3906d13fa96", old_sha256="46fc0247453447cd745434a454a81c2d3afa25601e47fea73bfd21134a844850",
        blob="f9cdbfce2514cc70e9391f53912e57ddd1988fd0", sha256="2e4b905f876415b5712d0a9e1f2b2fd29ea2d609a5e59eec5282f88e4e8b02a6"),
    "src/quaids.sdf": dict(old_blob="b3b790a3c6b184fb3e04fef35d5c5d6537df1b94", old_sha256="1bd60ba2dcc56c5bf2eb8bc5472a2a7d3591367dbc6ec506d6c6551dfa1a6972",
        blob="b7f05c8459a4fd2fa07470a1f576fd39b0c32e6e", sha256="d1090f9f40e8a6e5a9b8801e1edb5f4057cabac399effba788a2e4b6e833e829"),
    "src/quaids.src": dict(old_blob="e0615c6963681f51b6fb4a3d0e18626495d6f993", old_sha256="0a8c72e9057a00dec120cded370a52dd72a7cefc922fc64f19de8562458f1bc4",
        blob="ee7ed906ab109367382b4b99209b7d4a9092232b", sha256="d49b4d3a90c15f5fe6e4001ac22f2f54831d58517196ef085fbdb6b6f00eb9e7"),
    "src/quaidscurvature.src": dict(old_blob="a179d2e41c5feb7a7e1e320b163e7aa00d2df988", old_sha256="46e6678d6fac0da88a9ed289868e08767db36fbd65f97e61bd56b6e102d78c93",
        blob="595b92b4e96933106beba98262ffdbecacf74fd8", sha256="9dc6c3aea3c15929786f01fcf594f0cc0d92e9c985ea94a0929905e9cc67bc06"),
    "src/quaidsformula.src": dict(old_blob="e51e14eb12ebc325aa9af67658a013a87db66dff", old_sha256="de5334ac8487e05d06fb2159b72e5c6e686d3b5d43c021c2241bcf51c401db73",
        blob="f834b6f61cc4effc138a72543cc467a7998f8715", sha256="1749dd01bb612380fa482ec0cfb4579e9f69cb276c00e2e1556aa0b9b2a3db12"),
    "src/quaidspost.src": dict(old_blob="c5020c805600f6b8a83bdc9d30e7849da322534f", old_sha256="a990c28571cab212a52bb63a9d5a5ede67467f01033d786065d016262419fb1f",
        blob="f73896caa23657bf92425aa2c05a6078ceede9bb", sha256="386edeaa2b0ea9dbc30e7d1fc49e891484410ed6fe34522d20cfb1f1f7001ef5"),
    "src/quaidsrobust.src": dict(old_blob="a2be0230c78c9b3a5cc995750545ca5acdfb4c5e", old_sha256="b8e44db344b67a5ee09ee1f88bfbe4cdbb5022c1f9e34b98442e8c73ed4cb2c0",
        blob="4dca38cf9b073d2078d703145216853f71c5bc36", sha256="73d2ed8be5204c5abeba605665475feecf3deed9db984ceeef9512428e2183bf"),
    "src/quaidsslutzky.src": dict(old_blob="d2d04f2ece6320884480c07f45dceda98953fe47", old_sha256="8a0599390f7baddd69c75b13acf08cf15640f2a25ce4a1dcdd55f298ff1f15b6",
        blob="7db606cb9aefbc6ee68bed7a640d2efe93f701f1", sha256="7cc9d508be92c2540c956f6927e643d9c2df55c2273c6352888886f6d825f714"),
    "src/quaidsslutzkyfit.src": dict(old_blob="e1cc10ac8982daa51e2c5ae8ce23e87745507a84", old_sha256="45005d4fbc2940649a5676bce0c47c47344783b5aed133c4a368d301a7bae45a",
        blob="74367f47720c6acb0df53b60ecc73f4db1810a5b", sha256="54a9b82d4ec47abeb7f8660c5e92f113c5b9f02da0cb214e92a74df95be101e9"),
    "src/quaidstests.src": dict(old_blob="c31689283e2e1bc2b6016691fe261ec607fd69da", old_sha256="88d9f606ce03ed598b4d0a0b5c85aec4f2dd245603175430a1707bbbb20321ae",
        blob="14bb003fa03db5b03e421b4ba15447cdcda9aaeb", sha256="24d4b33212b47c13b8f5cc6a618c374f4443c0da51882c83f4c4d0c985416467"),
    "src/quaidstrend.src": dict(old_blob="eff17fc6d16e23f06f52a3efdd35d4e1009daadc", old_sha256="27ae56341fab829955140e2a38be32612ba10e044b974a12599f0c282e1db6aa",
        blob="4557b2b17d8af960d77786cc417e1f5c51fda641", sha256="7dc7641452b456a2843070b2b2f9bd19151f1dfdc3f95681d0cdaeab684bb6f4"),
}
GOLDEN_NEW_SHA256 = "e4934f88972f7478ce5d02ab243958a4a65376a4a3f55476cc0fd54160df5b76"
GOLDEN_NEW_BLOB = "0c097e4808602ece5a4dc8787c4849f0f647f6cd"
# END PINS

CHAIN_PINNED = ("src/quaids.sdf", "src/quaids.src", "src/quaidsslutzky.src", "src/quaidsrobust.src")

MANIFESTS = [
    (n, path, side, sections,
     (f"{REL_DIR}/kept/tvp_speed_t2.{os.path.basename(path).replace('.json', '.pre-o18.json')}"
      if n in ("t2", "t2prerun") else
      "SYM_FREEZE_MANIFEST.v4.json" if n == "sym" else
      os.path.basename(path).replace(".json", ".pre-o18.json")), srt)
    for n, path, side, sections, _copy, srt in o16.MANIFESTS]
DIGEST_FIELDS = o16.DIGEST_FIELDS

# manifest digests (LF) at BASE -- the O16 issues
PRIOR = {
    "anderson": "e9fbbc62", "d1": "f877799a", "sym": "7d73150c", "d2": "8bda4040", "prerun": "70afdb7e",
    "d5": "44405850", "a1": "ecc5c449", "t2": "52e9e8b2", "t2prerun": "8499212d",
}  # prefixes; the full digests are read at BASE and must start with these

DC22 = "dev/experiments/dc2_size_power_d2"
R4_DIGEST = "d9c45af135c3b6ef639677820d1f8d0ed56bdb5a5c727c45fa112039cb78fd0e"
R4_COPY = f"{DC22}/FREEZE_MANIFEST.r4.json"

GOLDEN = "tests/fixtures/g0/g0_print_golden.txt"
GOLDEN_KEPT = "tests/fixtures/g0/g0_print_golden.pre-o18.txt"
GOLDEN_OLD_CRLF_SHA256 = "a81f52c4fc9c716d0ea927e7170c848682e0caac684bf68e773bdceb6e7b08c5"
GOLDEN_OLD_LF_SHA256 = "39548e82cdb14b6087a0ed489b222f780e9b3d83885d86262e4f6e4823e6baa5"
_W2 = "         The estimates, standard errors and tests below are not valid results;"
_W3 = "         raise aCtl.maxiter, change the start, or see TROUBLESHOOTING_GUIDE.md."
GOLDEN_BLOCKS = (
    (347, ["WARNING: this fit did not converge (qOut.converged = 0, 200 iterations, last change 7.987).", _W2, _W3, ""]),
    (843, ["WARNING: this fit did not converge (qOut.converged = 0, 200 iterations, last change 190.8).", _W2, _W3, ""]),
)

# procedures whose behaviour stage D changes; no frozen harness driver may name them
CHANGED_PROCS = ("quaidsSlutzky", "printQuaids", "quaidsRobustFit", "quaidsRobustBootstrapFit",
                 "ptFromQuaids", "ptModelFromQuaids", "quaidsHomogeneityTest", "quaidsJointTest",
                 "quaidsQuadraticTest", "quaidsFull", "quaidsTrendFit", "quaidsCurvatureFit",
                 "quaidsCurvatureBootstrapFit")
# the two frozen files that name quaidsSlutzky/quaidsRobustFit and why the change does not reach them
REACH_EXCEPTIONS = {
    "dev/experiments/convergence-anderson/slutzky_eig_check.e":
        "calls quaidsSlutzky on a fit with symmetry imposed (aCtl.homogenous = 1): gamma is symmetric, where "
        "the new and old matrices agree to rounding (tests/quaids_slutzky_legacy_test.e, max diff 3e-16); its "
        "conclusions use its own replica _slutzkyMaxEig, which is unchanged; no output of it is recorded",
    "dev/prototypes/aids_direct_lm/quaidsdirectcov_test.e":
        "calls quaidsRobustFit on an unweighted fit with the fit's own full sample, where the U8 guard passes "
        "and the result is unchanged (it is run in tests/run_source_tests.ps1)",
}

REACH = ("stage D changes, all outside every frozen computation: quaidsSlutzky (printed eigenvalue summaries "
         "only; unchanged for symmetric gamma), quaidsRobustFit (refuses a sample or weight that is not the "
         "fit's; unchanged otherwise), errorlog instead of print+stop and a quaidsFit row-count guard (error "
         "paths only), printQuaids warning for a fit that did not converge (print only), ptFromQuaids/"
         "ptModelFromQuaids (refusal, exogenous export, names, notes), new quaidsRobustBootOut fields, "
         "comments (quaids.sdf, docs in source). No estimate, variance, seed, iteration, gate or protocol "
         "changes for valid inputs: the G0 numeric golden (28 IV fits, every field) stays bit-identical. "
         "No frozen harness driver names a changed procedure except "
         + "; ".join(f"{k}: {v}" for k, v in REACH_EXCEPTIONS.items())
         + "; see dev/ROADMAP.md O18")


def provenance(rel):
    return "stage D (ec78/stage-d-behaviour), owner decision O18"


# ------------------------------------------------------------------ chain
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


def prior_digest(name):
    b = m.blob(BASE, m.cfgs()[name]["path"])
    d = m.sha(m.lf(b)) if b is not None else "missing"
    return d if d.startswith(PRIOR[name]) else "prior-mismatch"


def chain_pin_problems(name, plan, rev, verbose):
    bad = []
    for key, rel, full, kind, info in plan:
        if kind != "frozen":
            continue
        pin = PINNED.get(full) if full in CHAIN_PINNED else None
        if pin is None:
            bad.append(f"{name}: {full} changed but is not an O18 pinned file")
            continue
        b = m.blob(rev, full)
        now_lf = m.sha(m.lf(b)) if b is not None else "missing"
        ok = (info["old"] == pin["old_sha256"] and info["form"] in ("blob", "lf")
              and blob_id(rev, full) == pin["blob"] and now_lf == pin["sha256"]
              and blob_id(BASE, full) == pin["old_blob"])
        if verbose:
            print(f"  {'OK  ' if ok else 'FAIL'} pinned {full}: {pin['old_sha256'][:12]} -> {pin['sha256'][:12]} "
                  f"(blob {pin['old_blob'][:10]} -> {pin['blob'][:10]}; +{info['linesAdded']} -{info['linesDeleted']})")
        if not ok:
            bad.append(f"{name}: {full} is not the pinned O18 change")
    return bad


def chain_check(rev="HEAD", verbose=True):
    install()
    allp, pending = {}, {}
    for name in m.cfgs():
        if verbose:
            print(f"== {name}: {m.cfgs()[name]['path']}")
        p, plan = m.check_manifest(name, rev, verbose, pending)
        # a pinned file may delete lines (the O18 difference from O16)
        p = [x for x in p if not any(x == f"{name}: {f} is not an additions-only change from its frozen base"
                                     for f in CHAIN_PINNED)]
        # the D-C2.3 shadowing screen reads a rewritten or moved proc line as an
        # added definition; a name the same pinned file already defined at BASE
        # is a redefinition in place, not shadowing (new names: dc22_reach)
        keep = []
        for x in p:
            hit = re.match(re.escape(name) + r": (\S+) adds definition\(s\) (.+) already in the frozen set$", x)
            if hit and hit.group(1) in CHAIN_PINNED:
                own = set(t.defined_names((t.blob(BASE, hit.group(1)) or b"").decode("utf-8", errors="replace")))
                if set(hit.group(2).split(", ")) <= own:
                    if verbose:
                        print(f"  OK   {hit.group(1)}: {hit.group(2)} redefined in place (defined there at BASE)")
                    continue
            keep.append(x)
        p = keep
        p += chain_pin_problems(name, plan, rev, verbose)
        cur = m.blob(rev, m.cfgs()[name]["path"])
        cur_d = m.sha(m.lf(cur)) if cur is not None else "missing"
        if cur_d != prior_digest(name):
            p.append(f"{name}: manifest digest {cur_d[:12]} is not the O16 issue at BASE")
        allp[name] = (p, plan)
        if plan:
            pending[name] = cur_d
    return allp


def chain_reissue(decision, date):
    allp = chain_check("HEAD", verbose=True)
    probs = [p for v in allp.values() for p in v[0]]
    if probs:
        print("\n".join(probs))
        sys.exit("REFUSED: chain re-issue preconditions fail")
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
                                 linesDeleted=info["linesDeleted"], provenance=provenance(full))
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
            reason=("pinned modifications of the stage D source files this manifest hashes (not additions "
                    "only; pinned by content on both sides), and digests of re-issued manifests of the same "
                    "chain; every other entry is unchanged"),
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


def chain_verify_rebuild(rev="HEAD"):
    """Each kept copy is the O16 issue at BASE; the committed manifest is that
    copy with only the pinned substitutions (and chained digests) and one O18
    record; the sidecar names it; the sources at REV are the pinned blobs."""
    bad, newdig = [], {}
    for full in CHAIN_PINNED:
        if blob_id(rev, full) != PINNED[full]["blob"]:
            bad.append(f"{full} at {rev} is not the pinned O18 blob {PINNED[full]['blob'][:12]}")
    owners = {}
    for name, c in m.cfgs().items():
        owners[c["path"]] = (name, "manifest")
        if c["sidecar"]:
            owners[c["sidecar"]] = (name, "sidecar")
    for name, c in m.cfgs().items():
        cur_b, kept_b = m.blob(rev, c["path"]), m.blob(rev, copy_path(c))
        if cur_b is None or kept_b is None:
            bad.append(f"{name}: manifest or kept copy {copy_path(c)} not committed at {rev}")
            continue
        cur_b, kept_b = m.lf(cur_b), m.lf(kept_b)
        base_b = m.blob(BASE, c["path"])
        if base_b is None or m.lf(base_b) != kept_b or not m.sha(kept_b).startswith(PRIOR[name]):
            bad.append(f"{name}: kept copy is not the O16 issue at BASE {PRIOR[name]}")
            continue
        prior, cur, exp = json.loads(kept_b), json.loads(cur_b), json.loads(kept_b)
        exp_entries = {}
        for key, rel, full, old in m.entries(prior, c["sections"]):
            if full in CHAIN_PINNED:
                pin = PINNED[full]
                if old != pin["old_sha256"]:
                    bad.append(f"{name}: pre-O18 entry {full} is not the pinned old digest")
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
        hist, recs = prior.get("reissues", []), cur.get("reissues", [])
        if len(recs) != len(hist) + 1 or recs[:len(hist)] != hist:
            bad.append(f"{name}: re-issue history is not the prior history plus exactly one record")
            continue
        rec = recs[-1]
        want = dict(stage=STAGE, previousManifestSha256=m.sha(kept_b), previousManifestCopy=copy_path(c), tool=TOOL)
        for k, v in want.items():
            if rec.get(k) != v:
                bad.append(f"{name}: O18 record field {k!r} is {rec.get(k)!r}, expected {v!r}")
        got = rec.get("entries", {})
        if set(got) != set(exp_entries):
            bad.append(f"{name}: O18 record entries {sorted(got)} differ from the permitted substitutions "
                       f"{sorted(exp_entries)}")
        for full, e in exp_entries.items():
            g = got.get(full, {})
            for k, v in e.items():
                if g.get(k) != v:
                    bad.append(f"{name}: O18 record entry {full} field {k!r} is {g.get(k)!r}, expected {v!r}")
        exp["reissues"] = hist + [rec]
        exp_b = m.dump(exp, c["sort"])
        if exp_b != cur_b:
            bad.append(f"{name}: committed manifest differs from the prior issue with only the permitted "
                       f"O18 substitutions (expected {m.sha(exp_b)[:12]}, committed {m.sha(cur_b)[:12]})")
        newdig[name] = m.sha(exp_b)
        if c["sidecar"]:
            sb = m.blob(rev, c["sidecar"])
            if sb is None or m.lf(sb) != m.sidecar_text(newdig[name], c["path"]):
                bad.append(f"{name}: sidecar does not name the expected manifest digest {newdig[name][:12]}")
    return bad


# ------------------------------------------------------------------ D-C2.2
def dc22_expected(r4, rec):
    man = json.loads(json.dumps(r4))
    for rel, pin in PINNED.items():
        man["files"][rel] = pin["sha256"]
    man["reissues"] = r4["reissues"] + [rec]
    return man


def dc22_reach(rev):
    """lexical: no D-C2.4 harness driver names a changed procedure; the
    modified files define the same names as at BASE, except the one new
    private helper, which no frozen file or driver names"""
    bad = []
    drivers = [p for p in t.git("ls-tree", "--name-only", rev, "--", t.HARNESS_DIR + "/").splitlines()
               if p.lower().endswith(t.HARNESS_EXT)]
    if not drivers:
        bad.append("no D-C2.4 harness drivers found")
    for p in drivers:
        text = t.strip_comments((t.blob(rev, p) or b"").decode("utf-8", errors="replace"))
        hits = [w for w in CHANGED_PROCS if re.search(r"(?<![\w])" + w + r"\s*\(", text)]
        if hits:
            bad.append(f"D-C2.4 harness driver {p} calls {', '.join(hits)}")
    added_names = set()
    for rel in PINNED:
        before = set(t.defined_names((t.blob(BASE, rel) or b"").decode("utf-8", errors="replace")))
        after = set(t.defined_names((t.blob(rev, rel) or b"").decode("utf-8", errors="replace")))
        if before - after:
            bad.append(f"{rel}: O18 removes defined names {sorted(before - after)}")
        added_names |= after - before
    if added_names != {"_quaidsSlutzkyEigObs"}:
        bad.append(f"O18 added definitions {sorted(added_names)}, expected only _quaidsSlutzkyEigObs")
    corpus = "\n".join((t.blob(BASE, r) or b"").decode("utf-8", errors="replace")
                       for r in t.src_tree_at(BASE)) + "\n".join(
        (t.blob(rev, p) or b"").decode("utf-8", errors="replace") for p in drivers)
    for n in added_names:
        if re.search(r"(?<![\w])" + re.escape(n) + r"(?![\w])", corpus, re.I):
            bad.append(f"added name {n} already occurs in the frozen set")
    return bad


def dc22_check(rev="HEAD", verbose=True):
    bad = []
    say = print if verbose else (lambda *a, **k: None)
    cur = t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json")
    if cur is None or t.sha(cur) != R4_DIGEST:
        bad.append(f"D-C2.2 manifest at {rev} is not the fourth issue {R4_DIGEST[:12]}")
        return bad
    man = json.loads(cur)
    if t.src_tree_at(rev) != t.src_tree_at(BASE):
        bad.append("src/ tree membership differs from BASE")
    for rel, digest in sorted(man["files"].items()):
        now = t.digest_at(rev, rel)
        if rel in PINNED:
            pin = PINNED[rel]
            ok = (digest == pin["old_sha256"] and t.blob_id_at(BASE, rel) == pin["old_blob"]
                  and now == pin["sha256"] and t.blob_id_at(rev, rel) == pin["blob"])
            say(f"{'OK  ' if ok else 'FAIL'} O18 pinned {rel}: {digest[:12]} -> {now[:12]}")
            if not ok:
                bad.append(f"{rel}: not the pinned O18 change")
        elif now != digest:
            bad.append(f"{rel}: changed at {rev} and not an O18 pin")
    missing = [r for r in PINNED if r not in man["files"]]
    if missing:
        bad.append(f"pinned files not in the manifest: {missing}")
    r = dc22_reach(rev)
    say(f"{'OK  ' if not r else 'FAIL'} D-C2.4 harness and shadowing screen")
    return bad + r


def dc22_reissue(decision, date):
    probs = dc22_check("HEAD")
    if probs:
        print("\n".join(probs))
        sys.exit("REFUSED: D-C2.2 re-issue preconditions fail")
    if os.path.exists(os.path.join(ROOT, R4_COPY)):
        sys.exit(f"REFUSED: {R4_COPY} exists")
    r4_bytes = t.read_lf(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.json"))
    r4 = json.loads(r4_bytes)
    rec = dict(
        stage=STAGE, date=date, decision=decision,
        reason=("twelve pinned modifications of src/ files (stage D behaviour changes; not additions only; "
                "pinned by content on both sides); no other entry, seed, gate or design changes, and any "
                "other change under src/ still fails"),
        previousManifestSha256=R4_DIGEST, previousManifestCopy=R4_COPY,
        checkedRevision=t.git("rev-parse", "HEAD").strip(),
        modified={rel: dict(previousSha256=p["old_sha256"], previousBlob=p["old_blob"], sha256=p["sha256"],
                            blob=p["blob"], provenance=provenance(rel)) for rel, p in sorted(PINNED.items())},
        reach=REACH,
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch from the "
                     "freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=TOOL)
    data = t.dump(dc22_expected(r4, rec))
    with open(os.path.join(ROOT, R4_COPY), "wb") as fh:
        fh.write(r4_bytes)
    with open(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.json"), "wb") as fh:
        fh.write(data)
    with open(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.sha256"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{t.sha(data)}  FREEZE_MANIFEST.json\n")
    print(f"D-C2.2: fifth issue {t.sha(data)[:12]}; fourth kept as {R4_COPY}")


def dc22_verify(rev="HEAD"):
    bad = []
    cur, side, kept = (t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json"), t.blob(rev, f"{DC22}/FREEZE_MANIFEST.sha256"),
                       t.blob(rev, R4_COPY))
    if cur is None or side is None or kept is None:
        return [f"D-C2.2: manifest, sidecar or {R4_COPY} not committed at {rev}"]
    if t.sha(kept) != R4_DIGEST or t.blob(BASE, f"{DC22}/FREEZE_MANIFEST.json") != kept:
        bad.append("D-C2.2: kept r4 copy is not the fourth issue at BASE")
    if side.split()[0].decode() != t.sha(cur):
        bad.append("D-C2.2: sidecar does not match the manifest")
    man, r4 = json.loads(cur), json.loads(kept)
    recs = man.get("reissues", [])
    if len(recs) != len(r4["reissues"]) + 1 or recs[:-1] != r4["reissues"]:
        bad.append("D-C2.2: re-issue history is not the fourth issue's plus exactly one record")
        return bad
    rec = recs[-1]
    for k, v in dict(stage=STAGE, previousManifestSha256=R4_DIGEST, previousManifestCopy=R4_COPY, tool=TOOL).items():
        if rec.get(k) != v:
            bad.append(f"D-C2.2: O18 record field {k!r} is {rec.get(k)!r}")
    want_mod = {rel: (p["old_sha256"], p["old_blob"], p["sha256"], p["blob"]) for rel, p in PINNED.items()}
    got_mod = {rel: (e.get("previousSha256"), e.get("previousBlob"), e.get("sha256"), e.get("blob"))
               for rel, e in rec.get("modified", {}).items()}
    if got_mod != want_mod:
        bad.append("D-C2.2: O18 record modifications differ from the pins")
    for rel, p in PINNED.items():
        if r4["files"].get(rel) != p["old_sha256"]:
            bad.append(f"D-C2.2: fourth-issue entry {rel} is not the pinned old digest")
    if t.dump(dc22_expected(r4, rec)) != cur:
        bad.append("D-C2.2: committed manifest differs from the fourth issue with only the O18 substitutions")
    for rel, digest in sorted(man["files"].items()):
        if t.digest_at(rev, rel) != digest:
            bad.append(f"D-C2.2: hash mismatch {rel} at {rev}")
    if t.src_tree_at(rev) != t.src_tree_at(BASE):
        bad.append("D-C2.2: src/ tree membership differs from BASE")
    for rel, p in PINNED.items():
        if t.blob_id_at(rev, rel) != p["blob"]:
            bad.append(f"D-C2.2: {rel} at {rev} is not the pinned blob")
    return bad + dc22_reach(rev)


# ------------------------------------------------------------------ golden
def golden_verify(rev="HEAD"):
    bad = []
    kept, new, base = m.blob(rev, GOLDEN_KEPT), m.blob(rev, GOLDEN), m.blob(BASE, GOLDEN)
    if kept is None or new is None or base is None:
        return ["G0 golden: kept copy, golden or BASE golden missing"]
    kept_lf, new_lf = m.lf(kept), m.lf(new)
    if m.sha(kept_lf) != GOLDEN_OLD_LF_SHA256 or m.sha(m.crlf(kept_lf)) != GOLDEN_OLD_CRLF_SHA256:
        bad.append("G0 golden: kept pre-O18 copy is not the adce0bd golden (recorded a81f52c4)")
    if m.lf(base) != kept_lf:
        bad.append("G0 golden: kept pre-O18 copy differs from the golden at BASE")
    if m.sha(new_lf) != GOLDEN_NEW_SHA256 or blob_id(rev, GOLDEN) != GOLDEN_NEW_BLOB:
        bad.append("G0 golden: re-issued golden is not the pinned O18 golden")
    old_l, new_l = kept_lf.decode().split("\n"), new_lf.decode().split("\n")
    exp, prev = [], 0
    for at, block in GOLDEN_BLOCKS:
        exp += old_l[prev:at] + block
        prev = at
    exp += old_l[prev:]
    if new_l != exp:
        bad.append("G0 golden: re-issued golden is not the kept golden plus exactly the two warning blocks")
    return bad


# ------------------------------------------------------------------ CLI
def check(rev="HEAD"):
    probs = [p for v in chain_check(rev).values() for p in v[0]]
    # new definitions in the chain's pinned files: only _quaidsSlutzkyEigObs (dc22_reach checks it is
    # absent from the frozen set)
    probs += dc22_check(rev)
    probs += golden_verify(rev)
    return probs


def verify(rev="HEAD"):
    install()
    bad = chain_verify_rebuild(rev)
    bad += [f"chain: {b}" for b in m.verify(rev)]
    bad += dc22_verify(rev)
    bad += golden_verify(rev)
    # the earlier issues, at BASE
    o16.install()
    bad += [f"O16 at BASE: {b}" for b in o16.verify_rebuild(BASE)]
    bad += [f"O16 at BASE: {b}" for b in o16.m.verify(BASE)]
    install()
    bad += [f"D-C2.2 at BASE: {b}" for b in t.verify(BASE)]
    for b in bad:
        print(b)
    print(f"O18 verify {'OK' if not bad else 'FAILED'} at {rev}")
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
        probs = check(a.rev)
        for p in probs:
            print(p)
        print("check " + ("FAILED" if probs else "OK: re-issue preconditions hold"))
        return 1 if probs else 0
    if a.cmd == "reissue":
        if m.git("status", "--porcelain").strip():
            sys.exit("REFUSED: working tree not clean; commit first (the tool hashes committed blobs at HEAD)")
        probs = check("HEAD")
        if probs:
            print("\n".join(probs))
            sys.exit("REFUSED: re-issue preconditions fail")
        chain_reissue(a.decision, a.date)
        dc22_reissue(a.decision, a.date)
        return 0
    return 1 if verify(a.rev) else 0


if __name__ == "__main__":
    sys.exit(main())
