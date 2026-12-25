"""T2 final manifest (after the run; protocol section 10 outputs).

  python -B -I make_final_manifest.py --write   write FINAL_MANIFEST.json + .sha256 (refuses to overwrite)
  python -B -I make_final_manifest.py --verify  exit 0 and print MANIFEST OK iff the sidecar and every hash match

Covers every git-tracked file under dev/experiments/tvp_speed_t2/results/
(except the final manifest pair itself) and dev/experiments/tvp_speed_t2/RESULTS.md.
Same convention as make_freeze_manifest.py: repository-relative paths, SHA-256
of the bytes with CRLF normalized to LF (= git blob content), no timestamp, the
manifest's own digest in its sidecar. Records the freeze and pre-run manifest
digests and the study run commit. Lives under results/ so that it is outside
the pre-run manifest's coverage (section 9); make_freeze_manifest.py is
freeze-covered and is not changed.
"""
import hashlib, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
T2 = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(T2, "..", "..", ".."))
REL = "dev/experiments/tvp_speed_t2"
NAME, SIDECAR = "FINAL_MANIFEST.json", "FINAL_MANIFEST.sha256"


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], check=True, capture_output=True, text=True).stdout


def covered():
    fs = [p for p in git("ls-files", "-z", "--", REL + "/results").split("\0") if p]
    fs = [p for p in fs if os.path.basename(p) not in (NAME, SIDECAR)]
    return sorted(fs + [REL + "/RESULTS.md"])


def sidecar_digest(name):
    with open(os.path.join(T2, name)) as f:
        return f.read().split()[0]


def build():
    rels = covered()
    dirty = git("status", "--porcelain", "--", *rels).strip()
    if dirty:
        sys.exit("refused: covered files must be tracked and unmodified:\n" + dirty)
    st = json.load(open(os.path.join(HERE, "run_state.json"), encoding="utf-8-sig"))
    return {
        "stage": "TVP speed T2 final manifest (after the run)",
        "protocol": "dev/TVP_SPEED_PROTOCOL.md",
        "hash_rule": "sha256 of file bytes after CRLF -> LF normalization (= git blob)",
        "freeze_manifest_digest": sidecar_digest("FREEZE_MANIFEST.sha256"),
        "prerun_manifest_digest": sidecar_digest("PRERUN_MANIFEST.sha256"),
        "study_run_commit": st.get("run_head"),
        "git_head_note": "informational: " + git("rev-parse", "HEAD").strip(),
        "files": {p: sha(os.path.join(ROOT, p)) for p in rels},
    }


def main():
    a = sys.argv[1:]
    mp, sp = os.path.join(HERE, NAME), os.path.join(HERE, SIDECAR)
    if a == ["--write"]:
        if os.path.exists(mp) or os.path.exists(sp):
            sys.exit("refused: final manifest exists")
        man = build()
        body = (json.dumps(man, indent=1, sort_keys=True) + "\n").encode()
        with open(mp, "wb") as f:
            f.write(body)
        d = hashlib.sha256(body).hexdigest()
        with open(sp, "w", newline="\n") as f:
            f.write(f"{d}  {NAME}\n")
        print(f"{NAME} written: {len(man['files'])} files; digest {d}")
        return 0
    if a == ["--verify"]:
        bad = []
        d = sha(mp)
        if open(sp).read().split()[0] != d:
            bad.append("sidecar digest mismatch")
        man = json.load(open(mp))
        if sorted(man["files"]) != covered():
            bad.append("covered file list differs")
        for p, h in man["files"].items():
            fp = os.path.join(ROOT, p)
            if not os.path.exists(fp) or sha(fp) != h:
                bad.append("hash mismatch: " + p)
        if bad:
            print("\n".join(bad))
            return 1
        print(f"MANIFEST OK ({len(man['files'])} files; digest {d})")
        return 0
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
