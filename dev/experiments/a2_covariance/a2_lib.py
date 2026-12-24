"""A2 covariance study: shared reader, definitions and runner helpers (protocol
dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md v2.3, sections 5-10 and 13).
Modelled on dev/experiments/pr202_stability_d5/d5_lib.py.

Used by a2_analyze.py and run_a2.ps1; unit-tested by test_a2_analyze.py.
Standard library (numpy for the WB quantiles in a2_analyze.py; scipy
optional, for Clopper-Pearson).

Runner helpers (exit 0 = OK, 1 = integrity problem, message on stdout):
  --stop-point <file>                 "unit phase inside": the fit at which a job
                                      stopped (main: r, phase 1 MVP / 2 WB; PB: b, 1);
                                      inside = 0 if it stopped outside any fit
  --merge-segments <out> <seg>...     assemble a block (or PB) file from a first
                                      segment and its ABORT/TIMEOUT continuations
  --collect-partial <out> <seg>...    the whole units of a unit's segments left by a
                                      stopped runner, as one partial file (no DONE)
  --compare-partial <partial> <new>   resume check: every whole unit of the partial
                                      file reproduced on the compared fields
  --merge-resume <partial> <new>      after a passing compare: keep the earlier
                                      copy of each already-written unit (10.2)
  --main-ok <mode> <out_dir> <k> <r>  print the original fit's ok (1/0) for a PB job
  --pb-skip <file> <mode> <k> <r> <B> write the PB record of a replication whose
                                      original fit has ok = 0 (a PB miss, 5.2)
  --order-check <mode> <out_dir> <part> <k> <unit>
                                      10.2 run order (conf/rev/det/detrev): exit 1 with
                                      the reason when the unit may not run yet
  --record-integrity <out_dir> <mode> <part> <k> <unit> <reason>
                                      append an open integrity failure to the
                                      accounting file of the study run (10.2)
  --cov-impl-check <a2_interfaces.src>
                                      exit 0 iff no A2_STANDIN marker remains and
                                      _a2CovImpl() returns 1 (review P3 finding 3)
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------- columns --
# Excluded from every comparison by name (protocol 10.2): wall times and
# any host, process or timestamp column.
HDR_COLS = "mode,k,r0,r1,catalogueId,dgpImpl,covImpl,cont,iso".split(",")
MAIN_COLS = ("k,r,mode,dataSeed,wbSeed,catalogueId,dgpImpl,covImpl,tobs,nClust,mu,"
             "ok,status,selStart,nEligible,crit,marginOtherBasin,nearTie,iterations,hOk,hCrit,pfErr,"
             "swAvailHC,swAvailCR,swAvailable,rngMvp,rngCov,forcedMvp,wallData,wallMvp,wallCov").split(",")
TGT_COLS = "k,r,j,est,truth,seSwHc,seSwCr,seNvHc,seNvCr,seIg,seH1Hc,seH1Cr".split(",")
WB_COLS = "k,r,wbOk,wbStatus,wbPfErr,wbRows,rngWb,forcedWb,wallWb".split(",")
WBV_COLS = ["k", "r"] + [f"v{j}" for j in range(1, 91)]
PB_HDR_COLS = "mode,k,r,B,pbSeed,catalogueId,dgpImpl,b0,iso".split(",")
PB_COLS = ["k", "r", "b", "ok", "status", "pfErr", "nRows", "forced", "rngPb", "wallPb"] + [f"v{j}" for j in range(1, 91)]
EXCLUDED = {"wallData", "wallMvp", "wallCov", "wallWb", "wallPb"}


def excluded(col):
    return col in EXCLUDED or col.startswith(("wall", "host", "pid", "time"))


ST_ABORT, ST_TIMEOUT, ST_NOT_ATTEMPTED = 91, 92, 99
STATUS_NAMES = {0: "selected", 1: "no eligible start", 91: "ABORT", 92: "TIMEOUT", 99: "not attempted"}

# Methods: name -> TGT column. Gate method: SW (HC; CR on the clustered design).
METHODS = {"SW_HC": "seSwHc", "SW_CR": "seSwCr", "NV_HC": "seNvHc", "NV_CR": "seNvCr", "IG": "seIg",
           "H1_HC1": "seH1Hc", "H1_CR1": "seH1Cr"}
Z975 = 1.959964

# ---------------------------------------------------------------- designs --
# protocol 6.2: k -> (label, catalogue id, T, role, R)
DESIGNS = {
    1: ("D01 BASE-AIDS", 1, 3000, "binding", 1000),
    2: ("D06 SMALL-T100-AIDS", 6, 100, "binding", 1000),
    3: ("A1-T250 (D01, T = 250)", 1, 250, "binding", 1000),
    4: ("D10 IV-MODERATE", 10, 3000, "binding", 1000),
    5: ("D15 CURV-INTERIOR-AIDS", 15, 3000, "binding", 1000),
    6: ("D16 CURV-BOUNDARY-AIDS", 16, 3000, "binding", 1000),
    7: ("D21 HET-AIDS", 21, 3000, "binding", 1000),
    8: ("D22 CLUSTER-AIDS", 22, 3000, "binding (cluster form)", 1000),
    9: ("D11 IV-WEAK", 11, 3000, "stress, descriptive", 1000),
    10: ("D17 SHARE-BOUNDARY", 17, 3000, "descriptive", 500),
}
BINDING = (1, 2, 3, 4, 5, 6, 7, 8)
CLUSTERED = (8,)

# ------------------------------------------------------------------ targets --
NT = 90
FAMILIES = {"S": range(1, 36), "E": range(36, 91)}


def target_names():
    """Names in _a2Targets() order (a2_lib.src)."""
    nm = [f"alpha_{i}" for i in range(1, 6)] + [f"d_{i}" for i in range(1, 6)]
    nm += [f"gamma_{i}{j}" for i in range(1, 6) for j in range(i, 6)]
    nm += [f"beta_{i}" for i in range(1, 6)] + [f"rho_{i}" for i in range(1, 6)]
    nm += [f"eta_{i}" for i in range(1, 6)]
    nm += [f"eps_{i}{j}" for i in range(1, 6) for j in range(1, 6)]
    nm += [f"epsc_{i}{j}" for i in range(1, 6) for j in range(1, 6)]
    return nm


# -------------------------------------------------------------- the gates --
# protocol 9, integer forms per 1000 replications, inclusive:
#   C1: 1000 * sum covered in [930 K R, 970 K R]   (R = 1000: [930K, 970K])
#   C2: 1000 * covered in [900 R, 990 R]           (R = 1000: [900, 990])
#   C3: 1000 * unavailable <= 20 R                 (R = 1000: <= 20)
C1_PERMILLE = (930, 970)
C2_PERMILLE = (900, 990)
C3_PERMILLE = 20
WB_UNRELIABLE_PERMILLE = 50       # > 5% failed WB fits
PB_MAX_FAIL = 10
SE_RATIO_BAND = (0.8, 1.25)
WRONG_BASIN = 1.0
SLOW_FIT = 900.0

# ------------------------------------------------------------------- seeds --
MODES = {"smoke": 0, "dev": 1, "conf": 2, "det": 3, "rev": 4, "detrev": 5}
# I1 determinism reruns (10.2) of a study run: det for conf, detrev for a
# revision run (10.3) -- same seeds as the run they check.
DET_OF = {"conf": "det", "rev": "detrev"}
STUDY_OF = {"det": "conf", "detrev": "rev"}
DET_MODES = ("det", "detrev")
MODE_NAMES = {v: k for k, v in MODES.items()}
# (data, WB, PB) bases, protocol 8.2; smoke = harness-test block (protocol
# 8.1/8.3: 97,000,000 / 97,500,000 + 10,000 k + r, never in seeds.csv).
SEED_BASES = {
    "smoke": (97_000_000, 97_500_000, 97_500_000),
    "dev": (90_000_000, 90_500_000, 90_500_000),
    "conf": (91_000_000, 92_000_000, 93_000_000),
    "det": (91_000_000, 92_000_000, 93_000_000),
    "rev": (94_000_000, 95_000_000, 96_000_000),
    "detrev": (94_000_000, 95_000_000, 96_000_000),
}
RESERVED = range(90_000_000, 97_000_000)
SEEDS_CSV = os.path.join(HERE, "..", "a1_covariance", "seeds.csv")


class IntegrityError(Exception):
    pass


def seed(mode, kind, k, r):
    """kind 1 = data, 2 = WB, 3 = PB."""
    return SEED_BASES[mode][kind - 1] + 10_000 * k + r


# smoke only: a2_analyze.py --rmax (synthetic harness tests with more than
# the 5 replications the GAUSS smoke block allows). Never used by study modes.
r_max_override = None


def r_max(mode, k):
    if mode == "smoke":
        return r_max_override or 5
    if mode == "dev":
        return 50
    return DESIGNS[k][4]


def det_reps(k):
    return (1, 500, 1000) if k == 1 else (1,)


def pb_allowed(mode, k, r):
    if r < 1:
        return False
    if mode in ("conf", "rev"):
        return (k == 2 and r <= 100) or (k == 3 and r <= 100) or (k == 1 and r <= 25)
    if mode == "dev":
        return k == 2 and r <= 5
    if mode == "smoke":
        return k == 2 and r <= 2
    return False


def rep_allowed(mode, k, r):
    if mode not in MODES or k not in DESIGNS or r < 1:
        return False
    if mode in DET_MODES:
        return r in det_reps(k)
    return r <= r_max(mode, k)


def guard(mode, k, r, pb=False):
    ok = pb_allowed(mode, k, r) if pb else rep_allowed(mode, k, r)
    if not ok:
        raise IntegrityError(f"SEED GUARD: {'PB ' if pb else ''}mode {mode} k {k} r {r} is not allowed -- STOP")


_SEED_TABLE = None


def seed_table():
    """The frozen seeds.csv (a1_covariance/a1_seeds.py) as a set of rows."""
    global _SEED_TABLE
    if _SEED_TABLE is None:
        tab = set()
        with open(SEEDS_CSV, encoding="utf-8") as fh:
            next(fh)
            for ln in fh:
                b, k, r, s = ln.strip().split(",")
                tab.add((b, int(k), int(r), int(s)))
        _SEED_TABLE = tab
    return _SEED_TABLE


def check_seeds_in_table(path, mode, k, r, data=None, wb=None, pb=None):
    if mode == "smoke":
        for s in (data, wb, pb):
            if s is not None and int(s) in RESERVED:
                raise IntegrityError(f"{path}: smoke row uses a reserved study seed")
        return
    pre = {"dev": "dev", "conf": "conf", "det": "conf", "rev": "rev", "detrev": "rev"}[mode]
    tab = seed_table()
    want = []
    if data is not None:
        want.append((f"{pre}_data", data))
    if wb is not None:
        want.append(("dev_boot" if mode == "dev" else f"{pre}_wb", wb))
    if pb is not None:
        want.append(("dev_boot" if mode == "dev" else f"{pre}_pb", pb))
    for blk, s in want:
        if (blk, k, r, int(s)) not in tab:
            raise IntegrityError(f"{path}: k {k} r {r}: seed {int(s)} not in seeds.csv block {blk}")


def num(tok):
    tok = tok.strip()
    if tok in (".", ""):
        return None
    v = float(tok)
    if math.isnan(v):
        return None
    return v


# ----------------------------------------------------------------- parsing --
BLOCK_RE = re.compile(r"^k(\d+)_(b(\d+)|r(\d+))\.txt$")
PB_RE = re.compile(r"^k(\d+)_r(\d+)\.txt$")


def _split(line):
    tag, _, rest = line.partition(",")
    return tag, ([t.strip() for t in rest.split(",")] if rest else [])


def _read_lines(path):
    with open(path, encoding="utf-8") as fh:
        return [ln.rstrip("\r\n") for ln in fh if ln.strip()]


def _units(lines):
    """Split the body of a main-part file into units: one list of lines per
    replication (MAIN .. ENDREP, START lines dropped); the last unit may be
    unterminated."""
    units, cur = [], None
    for ln in lines:
        tag = ln.split(",", 1)[0]
        if tag in ("START", "MARK", "DONE", "ISODONE", "HDR"):
            continue
        if tag == "MAIN":
            if cur is not None:
                units.append(cur)
            cur = [ln]
        elif cur is None:
            raise IntegrityError(f"line before the first MAIN: {ln[:40]}")
        else:
            cur.append(ln)
            if tag == "ENDREP":
                units.append(cur)
                cur = None
    if cur is not None:
        units.append(cur)
    return units


def parse_unit(path, mode, lines):
    """One replication: MAIN, 90 TGT, WB, WBV, ENDREP. Returns the record or
    None when the unit is not whole."""
    if len(lines) != 94 or not lines[-1].startswith("ENDREP,"):
        return None
    tag, mt = _split(lines[0])
    if len(mt) != len(MAIN_COLS):
        raise IntegrityError(f"{path}: MAIN has {len(mt)} columns, expected {len(MAIN_COLS)}")
    rep = {c: num(t) for c, t in zip(MAIN_COLS, mt)}
    tg, ttoks = [], []
    for j in range(1, NT + 1):
        t2, tt = _split(lines[j])
        if t2 != "TGT" or len(tt) != len(TGT_COLS):
            raise IntegrityError(f"{path}: r {rep['r']}: bad TGT line {j}")
        row = {c: num(t) for c, t in zip(TGT_COLS, tt)}
        if row["j"] != j or row["r"] != rep["r"] or row["k"] != rep["k"]:
            raise IntegrityError(f"{path}: r {rep['r']}: TGT line {j} out of order")
        tg.append(row)
        ttoks.append(tt)
    t3, wt = _split(lines[91])
    t4, vt = _split(lines[92])
    if t3 != "WB" or len(wt) != len(WB_COLS) or t4 != "WBV" or len(vt) != len(WBV_COLS):
        raise IntegrityError(f"{path}: r {rep['r']}: bad WB/WBV lines")
    wb = {c: num(t) for c, t in zip(WB_COLS, wt)}
    wbv = [num(t) for t in vt[2:]]
    if wb["r"] != rep["r"] or num(vt[1]) != rep["r"]:
        raise IntegrityError(f"{path}: r {rep['r']}: WB lines out of order")
    _, et = _split(lines[93])
    if [num(t) for t in et] != [rep["k"], rep["r"]]:
        raise IntegrityError(f"{path}: ENDREP does not match MAIN r {rep['r']}")
    rep.update({c: wb[c] for c in WB_COLS if c not in ("k", "r")})
    for j, row in enumerate(tg):
        row["wb"] = wbv[j]
    return {"rep": rep, "tgt": tg, "_tokens": {"MAIN": mt, "TGT": ttoks, "WB": wt, "WBV": vt}, "_lines": lines}


def parse_block(path, mode, require_done=True):
    """Parse one main-part output file. Returns (hdr, [replication]). Only
    whole replications are returned; with require_done the file must end
    with DONE and contain whole replications only."""
    lines = _read_lines(path)
    if not lines or not lines[0].startswith("HDR,"):
        raise IntegrityError(f"{path}: no HDR line")
    done = lines[-1] in ("DONE", "ISODONE")
    if require_done and lines[-1] != "DONE":
        raise IntegrityError(f"{path}: incomplete (no DONE line)")
    _, htoks = _split(lines[0])
    if len(htoks) != len(HDR_COLS):
        raise IntegrityError(f"{path}: header has {len(htoks)} columns, expected {len(HDR_COLS)}")
    hdr = {c: num(t) for c, t in zip(HDR_COLS, htoks)}
    if MODE_NAMES.get(int(hdr["mode"])) != mode:
        raise IntegrityError(f"{path}: header mode {hdr['mode']} is not {mode}")
    reps = []
    units = _units(lines[1:])
    for i, u in enumerate(units):
        rec = parse_unit(path, mode, u)
        if rec is None:
            if done or i != len(units) - 1:
                raise IntegrityError(f"{path}: a replication is not whole")
            break
        reps.append(rec)
    rs = [int(x["rep"]["r"]) for x in reps]
    if rs != list(range(int(hdr["r0"]), int(hdr["r0"]) + len(rs))):
        raise IntegrityError(f"{path}: replications {rs} are not consecutive from r0 {hdr['r0']}")
    if require_done and rs and rs[-1] != int(hdr["r1"]):
        raise IntegrityError(f"{path}: complete file ends at r {rs[-1]}, header r1 {hdr['r1']}")
    for x in reps:
        check_rep(path, mode, x["rep"])
    return hdr, reps


def check_rep(path, mode, rep):
    k, r = int(rep["k"]), int(rep["r"])
    guard(mode, k, r)
    if MODE_NAMES.get(int(rep["mode"])) != mode:
        raise IntegrityError(f"{path}: k {k} r {r}: row mode {rep['mode']} is not {mode}")
    if rep["dataSeed"] != seed(mode, 1, k, r) or rep["wbSeed"] != seed(mode, 2, k, r):
        raise IntegrityError(f"{path}: k {k} r {r}: seeds {rep['dataSeed']}/{rep['wbSeed']} break the rule")
    check_seeds_in_table(path, mode, k, r, data=rep["dataSeed"], wb=rep["wbSeed"])
    if rep["catalogueId"] != DESIGNS[k][1]:
        raise IntegrityError(f"{path}: k {k}: catalogue id {rep['catalogueId']} is not {DESIGNS[k][1]}")
    if rep["ok"] != 1 and rep["wbStatus"] != ST_NOT_ATTEMPTED:
        raise IntegrityError(f"{path}: k {k} r {r}: a WB fit was attempted although ok = 0 (5.2)")


def parse_pb(path, mode, require_done=True):
    """Returns (hdr, rows, rng, tokens, skipped)."""
    lines = _read_lines(path)
    if not lines or not lines[0].startswith("HDR,"):
        raise IntegrityError(f"{path}: no HDR line")
    if require_done and lines[-1] != "DONE":
        raise IntegrityError(f"{path}: incomplete (no DONE line)")
    _, htoks = _split(lines[0])
    if len(htoks) != len(PB_HDR_COLS):
        raise IntegrityError(f"{path}: PB header has {len(htoks)} columns")
    hdr = {c: num(t) for c, t in zip(PB_HDR_COLS, htoks)}
    k, r = int(hdr["k"]), int(hdr["r"])
    guard(mode, k, r, pb=True)
    if hdr["pbSeed"] != seed(mode, 3, k, r):
        raise IntegrityError(f"{path}: PB seed {hdr['pbSeed']} breaks the rule")
    check_seeds_in_table(path, mode, k, r, pb=hdr["pbSeed"])
    rows, toks, rng, skipped = [], [], None, False
    for ln in lines[1:]:
        tag, tt = _split(ln)
        if tag == "PB":
            if len(tt) != len(PB_COLS):
                raise IntegrityError(f"{path}: PB line has {len(tt)} columns")
            row = {c: num(t) for c, t in zip(PB_COLS, tt)}
            row["v"] = [row.pop(f"v{j}") for j in range(1, 91)]
            if row["b"] != len(rows) + 1:
                raise IntegrityError(f"{path}: PB replicate {row['b']} out of order")
            rows.append(row)
            toks.append(tt)
        elif tag == "RNG":
            v = num(tt[0])
            rng = v if rng is None else min(rng, v)
        elif tag == "SKIP":
            skipped = True
        elif tag not in ("START", "DONE", "ISODONE"):
            raise IntegrityError(f"{path}: unexpected line {tag}")
    if require_done and not skipped and (len(rows) != int(hdr["B"]) or rng is None):
        raise IntegrityError(f"{path}: {len(rows)} PB rows of B {hdr['B']}, RNG line {rng}")
    return hdr, rows, rng, toks, skipped


def load_main(out_dir, mode, designs=None, require_complete=True):
    """All replications of one mode: {k: [rep, ...]} sorted by r. Every file
    name is guarded before any file is parsed."""
    d = os.path.join(out_dir, mode)
    files = []
    if os.path.isdir(d):
        for name in sorted(os.listdir(d)):
            m = BLOCK_RE.match(name)
            if m:
                k = int(m.group(1))
                if k not in DESIGNS:
                    raise IntegrityError(f"{name}: design {k} not in 1..10")
                files.append((k, os.path.join(d, name)))
    res = {}
    for k, path in files:
        if designs is not None and k not in designs:
            continue
        _, reps = parse_block(path, mode)
        res.setdefault(k, []).extend(reps)
    for k in list(res):
        res[k].sort(key=lambda x: x["rep"]["r"])
        rs = [int(x["rep"]["r"]) for x in res[k]]
        if len(set(rs)) != len(rs):
            raise IntegrityError(f"{mode} k {k}: duplicate replications")
        if require_complete:
            want = list(det_reps(k)) if mode in DET_MODES else list(range(1, r_max(mode, k) + 1))
            if rs != want:
                raise IntegrityError(f"{mode} k {k}: {len(rs)} replications, expected {len(want)}")
    if require_complete:
        want_k = designs if designs is not None else list(DESIGNS)
        miss = [k for k in want_k if k not in res]
        if miss:
            raise IntegrityError(f"{mode}: no output for designs {miss}")
    return res


def pb_subset(mode):
    """Every (k, r) of the mode's PB subset (6.3; dev k = 2, r <= 5)."""
    return [(k, r) for k in DESIGNS for r in range(1, r_max(mode, k) + 1) if pb_allowed(mode, k, r)]


def load_pb(out_dir, mode, require_complete=False):
    """{(k, r): PB record}. With require_complete (review P3 finding 9),
    every (k, r) of the PB subset must have its file -- a SKIP record for an
    original ok = 0 is a file -- so that a missing PB replication cannot
    silently shrink the PB population."""
    d = os.path.join(out_dir, mode, "pb")
    res = {}
    if os.path.isdir(d):
        for name in sorted(os.listdir(d)):
            if PB_RE.match(name):
                hdr, rows, rng, _, skipped = parse_pb(os.path.join(d, name), mode)
                res[(int(hdr["k"]), int(hdr["r"]))] = {"hdr": hdr, "rows": rows, "rng": rng, "skipped": skipped}
    if require_complete:
        miss = [kr for kr in pb_subset(mode) if kr not in res]
        if miss:
            raise IntegrityError(f"{mode}: {len(miss)} PB replications of the subset have no file, "
                                 f"first k {miss[0][0]} r {miss[0][1]}")
    return res


def bit_identical(a, b):
    """Compared fields (protocol 10.2): every column except the excluded
    ones, as %.17g text."""
    diffs = []
    ta, tb = a["_tokens"], b["_tokens"]
    for c, x, y in zip(MAIN_COLS, ta["MAIN"], tb["MAIN"]):
        if not excluded(c) and x != y:
            diffs.append(f"{c}: {x} vs {y}")
    for j, (la, lb) in enumerate(zip(ta["TGT"], tb["TGT"]), start=1):
        for c, x, y in zip(TGT_COLS, la, lb):
            if x != y:
                diffs.append(f"target {j} {c}: {x} vs {y}")
    for c, x, y in zip(WB_COLS, ta["WB"], tb["WB"]):
        if not excluded(c) and x != y:
            diffs.append(f"WB {c}: {x} vs {y}")
    for c, x, y in zip(WBV_COLS, ta["WBV"], tb["WBV"]):
        if x != y:
            diffs.append(f"WBV {c}: {x} vs {y}")
    return diffs


def _mode_of(path):
    with open(path, encoding="utf-8") as fh:
        return MODE_NAMES[int(float(_split(fh.readline().strip())[1][0]))]


def _pb_kind(path):
    """True for a PB file: it has PB or SKIP lines, or (no body yet) its name
    or directory says so (the runner names files k<k>_pb_... / pb/...)."""
    lines = _read_lines(path)
    if any(ln.startswith("MAIN,") for ln in lines):
        return False
    if any(ln.startswith(("PB,", "SKIP")) for ln in lines):
        return True
    p = path.replace("\\", "/")
    return "_pb_" in os.path.basename(p) or "/pb/" in p


def compare_partial(partial, new):
    """Resume check (10.2): every whole unit of the partial file is reproduced
    on the compared fields by the rerun. Returns (n_units, diffs)."""
    mode = _mode_of(partial)
    if _pb_kind(partial):
        _, _, _, ta, _ = parse_pb(partial, mode, require_done=False)
        _, _, _, tc, _ = parse_pb(new, mode)
        diffs = []
        for i, (x, y) in enumerate(zip(ta, tc), start=1):
            for c, u, v in zip(PB_COLS, x, y):
                if not excluded(c) and u != v:
                    diffs.append(f"b {i} {c}: {u} vs {v}")
        if len(ta) > len(tc):
            diffs.append("rerun has fewer replicates than the partial file")
        return len(ta), diffs
    _, pa = parse_block(partial, mode, require_done=False)
    _, pc = parse_block(new, mode)
    byr = {x["rep"]["r"]: x for x in pc}
    diffs = []
    for x in pa:
        y = byr.get(x["rep"]["r"])
        if y is None:
            diffs.append(f"r {int(x['rep']['r'])} missing from the rerun")
        else:
            diffs += [f"r {int(x['rep']['r'])} {d}" for d in bit_identical(x, y)]
    return len(pa), diffs


def merge_resume(partial, new):
    """After a passing compare_partial: rewrite `new` so that each unit already
    written in the partial file keeps its earlier copy (one copy per unit)."""
    mode = _mode_of(partial)
    old = _read_lines(partial)
    cur = _read_lines(new)
    if _pb_kind(partial):
        keep = {int(float(_split(ln)[1][2])): ln for ln in old if ln.startswith("PB,")}
        out = []
        for ln in cur:
            if ln.startswith("PB,"):
                b = int(float(_split(ln)[1][2]))
                out.append(keep.get(b, ln))
            else:
                out.append(ln)
    else:
        _, pa = parse_block(partial, mode, require_done=False)
        keep = {int(x["rep"]["r"]): x["_lines"] for x in pa}
        out = [cur[0]]
        for u in _units(cur[1:]):
            r = int(float(_split(u[0])[1][1]))
            out += keep.get(r, u)
        out.append("DONE")
    with open(new, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


def stop_detail(path):
    """Which fit a job stopped in (review P3 nit 18): "pb", "wb", "cov" (the
    covariance mark of the replication was written, its MAIN row was not)
    or "mvp". Recorded in aborts.csv; a covariance abort is still recorded
    as MVP status 91/92 (the replication has no result, 7.3)."""
    u, ph, _ = stop_point(path)
    if _pb_kind(path):
        return "pb"
    if ph == 2:
        return "wb"
    lines = _read_lines(path)
    mark = any(ln.startswith("MARK,") and int(float(_split(ln)[1][1])) == u for ln in lines)
    main = any(ln.startswith("MAIN,") and int(float(_split(ln)[1][1])) == u for ln in lines)
    return "cov" if (mark and not main) else "mvp"


def stop_point(path):
    """Where a job stopped: (unit, phase, inside) -- main file: unit = r,
    phase 1 = MVP + covariance, 2 = WB (the main-fit record of r is written
    before its WB fit starts); PB file: unit = b, phase 1. inside = 1 when the
    last START mark is that fit's, i.e. the job stopped inside a fit; 0 means
    it stopped outside any fit (start-up, data generation, writing), which
    is a harness problem, not an in-fit abort."""
    lines = _read_lines(path)
    hdr = [num(t) for t in _split(lines[0])[1]]
    starts = [[int(float(t)) for t in _split(ln)[1]] for ln in lines if ln.startswith("START,")]
    if _pb_kind(path):
        done_b = [int(float(_split(ln)[1][2])) for ln in lines if ln.startswith("PB,")]
        u = (done_b[-1] + 1) if done_b else int(hdr[7])
        inside = int(bool(starts) and starts[-1][2] == u)
        return u, 1, inside
    ends = [int(float(_split(ln)[1][1])) for ln in lines if ln.startswith("ENDREP,")]
    r = (ends[-1] + 1) if ends else int(hdr[2])
    has_main = any(ln.startswith("MAIN,") and int(float(_split(ln)[1][1])) == r for ln in lines)
    tgts = sum(1 for ln in lines if ln.startswith("TGT,") and int(float(_split(ln)[1][1])) == r)
    ph = 2 if (has_main and tgts == NT) else 1
    inside = int(bool(starts) and starts[-1][1] == r and starts[-1][2] == ph)
    return r, ph, inside


def merge_segments(out, segs, partial=False):
    """Assemble a block / PB file from its first segment (with the header)
    and continuation segments; each segment contributes its whole units up to
    the point where the next segment starts; the last segment must be DONE.
    partial=True (resume after the runner itself was stopped): the last
    segment may be incomplete, and no DONE line is written."""
    first = _read_lines(segs[0])
    lines = [first[0]]
    pb = _pb_kind(segs[0])
    rng_vals = []   # PB: every segment's RNG line, ANDed (review P3 finding 10)
    for i, s in enumerate(segs):
        sl = _read_lines(s)
        last = i == len(segs) - 1
        if last and sl[-1] != "DONE" and not partial:
            raise IntegrityError(f"{s}: last segment is not complete")
        nxt_start = None
        if not last:
            nh = [num(t) for t in _split(_read_lines(segs[i + 1])[0])[1]]
            nxt_start = int(nh[7]) if pb else int(nh[2])
        if pb:
            for ln in sl[1:]:
                if ln.startswith("PB,"):
                    b = int(float(_split(ln)[1][2]))
                    if nxt_start is None or b < nxt_start:
                        lines.append(ln)
                elif ln.startswith("RNG,"):
                    rng_vals.append(num(_split(ln)[1][0]))
        else:
            for u in _units(sl[1:]):
                r = int(float(_split(u[0])[1][1]))
                if u[-1].startswith("ENDREP,") and (nxt_start is None or r < nxt_start):
                    lines += u
    if pb and not partial:
        if not rng_vals:
            raise IntegrityError(f"{segs[-1]}: no RNG line in any PB segment")
        lines.append(f"RNG,{int(min(rng_vals))}")
    lines.append("DONE")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def main_ok(mode, out_dir, k, r):
    d = os.path.join(out_dir, mode)
    for name in sorted(os.listdir(d)):
        m = BLOCK_RE.match(name)
        if m and int(m.group(1)) == k:
            _, reps = parse_block(os.path.join(d, name), mode)
            for x in reps:
                if int(x["rep"]["r"]) == r:
                    return int(x["rep"]["ok"] == 1)
    raise IntegrityError(f"no complete main output for {mode} k {k} r {r} (PB runs after the main loop)")


def write_pb_skip(path, mode, k, r, B):
    guard(mode, k, r, pb=True)
    hdr = [MODES[mode], k, r, B, seed(mode, 3, k, r), DESIGNS[k][1], 1, 1, 0]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("HDR," + ",".join(str(int(v)) for v in hdr) + "\n")
        fh.write("SKIP,original fit ok = 0: no PB run, a PB miss (protocol 5.2)\nDONE\n")


# ------------------------------------------------------------- run order --
def _done(path):
    if not os.path.exists(path):
        return False
    ls = _read_lines(path)
    return bool(ls) and ls[-1] == "DONE"


def n_blocks(mode, k):
    return -(-r_max(mode, k) // 50)


def main_complete(out_dir, mode, k):
    return all(_done(os.path.join(out_dir, mode, f"k{k}_b{b}.txt")) for b in range(1, n_blocks(mode, k) + 1))


def pb_complete(out_dir, mode, k):
    return all(_done(os.path.join(out_dir, mode, "pb", f"k{kk}_r{r}.txt")) for kk, r in pb_subset(mode) if kk == k)


def order_check(mode, out_dir, part, k, unit):
    """Protocol 10.2 run order for a study run (review P3 finding 7):
    designs in order k = 1..10, blocks (replications) ascending, PB after the
    design's main loop; a design is complete when its main loop and its PB
    are. det / detrev (I1) only after the whole run. Returns None when the
    unit may run, else the reason. smoke and dev: no order rule."""
    if mode in DET_MODES:
        st = STUDY_OF[mode]
        miss = [kk for kk in DESIGNS if not (main_complete(out_dir, st, kk) and pb_complete(out_dir, st, kk))]
        return f"I1 reruns come after the whole {st} run; designs {miss} are not complete" if miss else None
    if mode not in ("conf", "rev"):
        return None
    n = int(str(unit).lstrip("br"))
    if part == "main":
        prev = [kk for kk in range(1, k) if not (main_complete(out_dir, mode, kk) and pb_complete(out_dir, mode, kk))]
        if prev:
            return f"design {k} before designs {prev} are complete (main loop and PB)"
        early = [b for b in range(1, n) if not _done(os.path.join(out_dir, mode, f"k{k}_b{b}.txt"))]
        if early:
            return f"block {n} of design {k} before blocks {early}"
        return None
    if not main_complete(out_dir, mode, k):
        return f"PB of design {k} before its main loop is complete"
    early = [r for kk, r in pb_subset(mode) if kk == k and r < n and not _done(os.path.join(out_dir, mode, "pb", f"k{k}_r{r}.txt"))]
    if early:
        return f"PB r {n} of design {k} before PB r {early[:5]}"
    return None


def read_integrity(out_dir, mode):
    import csv
    p = os.path.join(out_dir, STUDY_OF.get(mode, mode), "integrity.csv")
    if not os.path.exists(p):
        return []
    with open(p, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def record_integrity(out_dir, mode, part, k, unit, reason):
    """Append an open integrity failure (review P3 finding 5) to the study
    run's accounting file (det -> conf, detrev -> rev), the same file the
    runner writes, so that every failure -- I1, manifest, runner -- counts
    towards the second-failure STOPPED-INTEGRITY rule (10.2). Returns n."""
    import csv
    acct = STUDY_OF.get(mode, mode)
    d = os.path.join(out_dir, acct)
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "integrity.csv")
    rows = read_integrity(out_dir, acct)
    n = len(rows) + 1
    new = not os.path.exists(p)
    with open(p, "a", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\r\n")
        if new:
            w.writerow(["n", "state", "part", "k", "unit", "reason"])
        w.writerow([n, "open", part, k, unit, f"[{mode}] {reason}".replace('"', "'")])
    return n


def dev_closed(out_dir):
    """A2-dev complete and closed (10.1 step 3, review P3 finding 11): every
    dev block DONE, the dev PB (k = 2, r <= 5) DONE, and no open integrity
    entry. Returns the list of problems (empty = closed)."""
    bad = [f"dev k {k} main loop incomplete" for k in DESIGNS if not main_complete(out_dir, "dev", k)]
    bad += [f"dev PB k {k} incomplete" for k in sorted({kk for kk, _ in pb_subset("dev")}) if not pb_complete(out_dir, "dev", k)]
    bad += [f"dev integrity failure {r['n']} is open" for r in read_integrity(out_dir, "dev") if r["state"] == "open"]
    return bad


def cov_impl_check(path):
    """Review P3 finding 3: None iff a2_interfaces.src has no A2_STANDIN
    marker and _a2CovImpl() returns 1; else the reason."""
    with open(path, encoding="utf-8") as fh:
        t = fh.read()
    if "A2_STANDIN" in t:
        return "A2_STANDIN markers remain"
    m = re.search(r"proc\s*\(1\)\s*=\s*_a2CovImpl\s*\(\s*\)\s*;\s*retp\(\s*(\d+)\s*\)\s*;", t)
    if not m:
        return "_a2CovImpl() is not the one-line retp(n) proc"
    if m.group(1) != "1":
        return f"_a2CovImpl() returns {m.group(1)}, not 1 (stand-in covariance)"
    return None


# --------------------------------------------------------------- intervals --
def wilson(x, n, z=Z975):
    if n == 0:
        return (None, None)
    p = x / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def _betacf(a, b, x):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 10000):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > tiny else tiny)
        c = 1 + aa / c
        c = c if abs(c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > tiny else tiny)
        c = 1 + aa / c
        c = c if abs(c) > tiny else tiny
        de = d * c
        h *= de
        if abs(de - 1) < 1e-15:
            break
    return h


def _betainc(a, b, x):
    """Regularized incomplete beta I_x(a, b) (continued fraction)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1 - math.exp(lbt) * _betacf(b, a, 1 - x) / b


def _betainc_inv(a, b, q):
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if _betainc(a, b, mid) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def clopper_pearson(x, n, alpha=0.05):
    """Exact two-sided Clopper-Pearson interval (scipy if present)."""
    if n == 0:
        return (None, None)
    try:
        from scipy.stats import beta
        lo = 0.0 if x == 0 else float(beta.ppf(alpha / 2, x, n - x + 1))
        hi = 1.0 if x == n else float(beta.ppf(1 - alpha / 2, x + 1, n - x))
        return (lo, hi)
    except ImportError:  # pragma: no cover
        lo = 0.0 if x == 0 else _betainc_inv(x, n - x + 1, alpha / 2)
        hi = 1.0 if x == n else _betainc_inv(x + 1, n - x, 1 - alpha / 2)
        return (lo, hi)


# --------------------------------------------------------------------- CLI --
def _cli(argv):
    try:
        if argv[:1] == ["--compare-partial"] and len(argv) == 3:
            n, diffs = compare_partial(argv[1], argv[2])
            if diffs:
                print(f"RESUME CHECK FAILED: {len(diffs)} differences, first: {diffs[0]}")
                return 1
            print(f"RESUME OK: {n} whole units of the partial file reproduced on the compared fields")
            return 0
        if argv[:1] == ["--merge-resume"] and len(argv) == 3:
            merge_resume(argv[1], argv[2])
            print("MERGED: earlier copies kept")
            return 0
        if argv[:1] == ["--stop-point"] and len(argv) == 2:
            u, ph, inside = stop_point(argv[1])
            print(f"{u} {ph} {inside} {stop_detail(argv[1])}")
            return 0
        if argv[:1] == ["--order-check"] and len(argv) == 6:
            why = order_check(argv[1], argv[2], argv[3], int(argv[4]), argv[5])
            if why:
                print(f"A2 ORDER: {why} (10.2) -- STOP.")
                return 1
            print("ORDER OK")
            return 0
        if argv[:1] == ["--record-integrity"] and len(argv) == 7:
            n = record_integrity(argv[1], argv[2], argv[3], argv[4], argv[5], argv[6])
            print(f"RECORDED integrity failure {n}")
            return 0
        if argv[:1] == ["--cov-impl-check"] and len(argv) == 2:
            why = cov_impl_check(argv[1])
            if why:
                print(f"STAND-IN: {why}")
                return 1
            print("COVIMPL OK")
            return 0
        if argv[:1] == ["--merge-segments"] and len(argv) >= 3:
            merge_segments(argv[1], argv[2:])
            print(f"MERGED {len(argv) - 2} segments")
            return 0
        if argv[:1] == ["--collect-partial"] and len(argv) >= 3:
            merge_segments(argv[1], argv[2:], partial=True)
            print(f"COLLECTED {len(argv) - 2} segments")
            return 0
        if argv[:1] == ["--main-ok"] and len(argv) == 5:
            print(main_ok(argv[1], argv[2], int(argv[3]), int(argv[4])))
            return 0
        if argv[:1] == ["--pb-skip"] and len(argv) == 6:
            write_pb_skip(argv[1], argv[2], int(argv[3]), int(argv[4]), int(argv[5]))
            print("PB SKIP written")
            return 0
    except IntegrityError as e:
        print(f"INTEGRITY: {e}")
        return 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(_cli(sys.argv[1:]))
