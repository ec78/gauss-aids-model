"""PR-202 D5 shared reader and definitions (protocol
dev/PR202_STABILITY_D2_PROTOCOL.md v1, sections 6, 7 and 10).

Used by d5_equiv_check.py, d5_interim.py and d5_analyze.py; unit-tested by
test_d5_analyze.py. Pure standard library plus scipy (Clopper-Pearson).
"""
import os
import re

SEED_COLS = ("model,seed,converged,iterations,maxiter,finalErr,symValid,homogCrit,bsErr,pfErr,bucket,"
             "status,startStable,applicable,outsideEvidence,nArms,nConverged,nValid,nClusters,dominated,"
             "critUser,critBest,critGap,bestSource,probeRun,probeValid,probeNEligible,probeCrit,probeGap,"
             "coefTol,shareTol,critTol,minValid,cStatus,cApplicable,cOutsideEvidence,cConverged,cAtIterCap,"
             "cResultValid,cCritValid,cHistoryCaution,cTailRatio,cIterFracCaution,cIterFrac,rngCd,rngMs,"
             "tData,tFit,tLabels,tCheap,tMulti").split(",")
ARM_COLS = "model,seed,arm,converged,valid,iterations,crit,cluster,coefDist,shareDist".split(",")
TIME_COLS = {"tData", "tFit", "tLabels", "tCheap", "tMulti"}

SETS = {
    "dev": list(range(1, 31)),
    "H1": list(range(31, 201)),
    "H2": list(range(6001, 6201)),
    "det": [31, 115, 200, 6001, 6100, 6200],
}
REVISION_BLOCK = range(6201, 6401)

# frozen constants (protocol section 4.5); checked against every output row
CRIT_TOL = 0.12
COEF_TOL = 0.05
SHARE_TOL = 1e-3
MIN_VALID = 2
LABEL_THRESHOLD = 1.0
G2_CEILING = 0.10
# protocol section 10: "CC seeds with probeGap in (0.0344, 0.12]"
DEV_L = 0.0344

MODELS = {0: "AIDS", 1: "QUAIDS"}
FILE_RE = re.compile(r"^m([01])_s(\d+)\.txt$")


class IntegrityError(Exception):
    pass


def num(tok):
    tok = tok.strip()
    if tok in (".", ""):
        return None
    return float(tok)


def guard_seed(mode, seed):
    """Seed guard (protocol section 8.2 item 5)."""
    if mode not in SETS:
        raise IntegrityError(f"unknown set {mode!r}")
    if seed in REVISION_BLOCK or seed not in SETS[mode]:
        raise IntegrityError(f"seed {seed} is not in set {mode} -- STOP")


def parse_file(path, mode, model, seed):
    """Parse one per-seed output file. Returns a dict with the raw tokens
    (for bit-identity checks), the numeric record, the 8 arm rows and the
    two status labels. Raises IntegrityError on any malformed file."""
    with open(path, encoding="utf-8") as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    if not lines or lines[-1] != "DONE":
        raise IntegrityError(f"{path}: incomplete (no DONE line)")
    seeds = [ln for ln in lines if ln.startswith("SEED,")]
    arms = [ln for ln in lines if ln.startswith("ARM,")]
    msl = [ln for ln in lines if ln.startswith("MSLABEL,")]
    cdl = [ln for ln in lines if ln.startswith("CDLABEL,")]
    if len(seeds) != 1 or len(arms) != 8 or len(msl) != 1 or len(cdl) != 1:
        raise IntegrityError(f"{path}: expected 1 SEED, 8 ARM, 1 MSLABEL, 1 CDLABEL line")
    stoks = [t.strip() for t in seeds[0].split(",")[1:]]
    if len(stoks) != len(SEED_COLS):
        raise IntegrityError(f"{path}: {len(stoks)} seed columns, expected {len(SEED_COLS)}")
    rec = {c: num(t) for c, t in zip(SEED_COLS, stoks)}
    if rec["model"] != model or rec["seed"] != seed:
        raise IntegrityError(f"{path}: model/seed {rec['model']}/{rec['seed']} != file name {model}/{seed}")
    atoks = []
    arm_rows = []
    for i, ln in enumerate(arms, start=1):
        toks = [t.strip() for t in ln.split(",")[1:]]
        if len(toks) != len(ARM_COLS):
            raise IntegrityError(f"{path}: arm row {i} has {len(toks)} columns")
        a = {c: num(t) for c, t in zip(ARM_COLS, toks)}
        if a["arm"] != i or a["model"] != model or a["seed"] != seed:
            raise IntegrityError(f"{path}: arm row {i} out of order")
        atoks.append(toks)
        arm_rows.append(a)
    rec["msLabel"] = msl[0].split(",", 1)[1].strip()
    rec["cdLabel"] = cdl[0].split(",", 1)[1].strip()
    rec["arms"] = arm_rows
    rec["mode"] = mode
    rec["_tokens"] = {"seed": stoks, "arms": atoks}
    return rec


def load_set(out_dir, mode, models=(0, 1), require_complete=True):
    """Load every per-seed file of one set. Guards every seed (file names
    included) before parsing any file."""
    d = os.path.join(out_dir, mode)
    found = {}
    if os.path.isdir(d):
        for name in sorted(os.listdir(d)):
            m = FILE_RE.match(name)
            if not m:
                continue
            q, s = int(m.group(1)), int(m.group(2))
            guard_seed(mode, s)
            found[(q, s)] = os.path.join(d, name)
    out = {}
    for q in models:
        for s in SETS[mode]:
            if (q, s) not in found:
                if require_complete:
                    raise IntegrityError(f"set {mode}: missing output for model {q} seed {s}")
                continue
            out[(q, s)] = parse_file(found[(q, s)], mode, q, s)
    return out


def population(rec):
    """Protocol section 6 populations of the caller fit (arm 1 config)."""
    if rec["converged"] != 1:
        return "NC"
    bs, pf = rec["bsErr"], rec["pfErr"]
    if bs is None or pf is None:
        return "LM"
    if pf > LABEL_THRESHOLD:
        return "SW"
    if bs > LABEL_THRESHOLD:
        return "UO"
    return "CC"


def signals(rec):
    """Which multi-start signals are present (each independently), for the
    G1 'which signal detected each' report. A seed may show several."""
    sig = []
    tol = rec["critTol"]
    cu = rec["critUser"]
    if rec["probeValid"] == 1 and rec["probeGap"] is not None and rec["probeGap"] > tol:
        sig.append("dominance-probe")
    if cu is not None:
        for a in rec["arms"][1:]:
            if a["valid"] == 1 and a["crit"] is not None and a["crit"] - cu > tol:
                sig.append("dominance-arm")
                break
    if rec["nClusters"] is not None and rec["nClusters"] >= 2:
        sig.append("clustering")
    if rec["status"] == 8:
        sig.append("probe-failed")
    if rec["status"] in (1, 2, 3):
        sig.append(f"status-{int(rec['status'])}")
    if rec["nValid"] is not None and rec["nValid"] < rec["minValid"]:
        sig.append("nValid<minValid")
    return sig


def clopper_pearson(x, n, alpha=0.05):
    """Exact two-sided Clopper-Pearson interval for x successes of n."""
    if n == 0:
        return (None, None)
    from scipy.stats import beta
    lo = 0.0 if x == 0 else float(beta.ppf(alpha / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(beta.ppf(1 - alpha / 2, x + 1, n - x))
    return (lo, hi)


def check_constants(rec):
    """Every output row must carry the frozen constants."""
    return (rec["critTol"] == CRIT_TOL and rec["coefTol"] == COEF_TOL and rec["shareTol"] == SHARE_TOL
            and rec["minValid"] == MIN_VALID)


def bit_identical(a, b):
    """G4: identical output tokens (%.17g is round-trip exact) for every
    non-timing seed column, every arm column and both labels."""
    diffs = []
    for c, ta, tb in zip(SEED_COLS, a["_tokens"]["seed"], b["_tokens"]["seed"]):
        if c in TIME_COLS:
            continue
        if ta != tb:
            diffs.append(f"{c}: {ta} vs {tb}")
    for i, (ra, rb) in enumerate(zip(a["_tokens"]["arms"], b["_tokens"]["arms"]), start=1):
        for c, ta, tb in zip(ARM_COLS, ra, rb):
            if ta != tb:
                diffs.append(f"arm {i} {c}: {ta} vs {tb}")
    for k in ("msLabel", "cdLabel"):
        if a[k] != b[k]:
            diffs.append(f"{k}: {a[k]} vs {b[k]}")
    return diffs
