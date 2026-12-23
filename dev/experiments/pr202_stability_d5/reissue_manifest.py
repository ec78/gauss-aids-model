"""PR-202 D5: reissue of the final manifest (independent review finding F4).

    python -I reissue_manifest.py --write    rewrite MANIFEST.json + MANIFEST.sha256
    python -I reissue_manifest.py --verify   exit 0 and "MANIFEST OK" iff the sidecar digest
                                             and every listed file hash match

The first final manifest (make_manifest.py --final, digest 85fe3a46...344b)
omitted run_d5_resume.ps1, STOP_NOTE.md and .gitignore. This reissue keeps
make_manifest.py's hash rule, file groups and recorded versions unchanged and
adds a "post_run_records" group. make_manifest.py is in PRERUN_MANIFEST.json
and is not edited; this script imports it.
"""
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import make_manifest as mm

PREVIOUS_DIGEST = "85fe3a46917cf1cece985f638ba3ab4482ea5ef03b82aa7fcc5b4009169d344b"
POST_RUN = [mm.D + f for f in ("run_d5_resume.ps1", "STOP_NOTE.md", ".gitignore", "INDEPENDENT_REVIEW.md",
                               "reissue_manifest.py")]
PATH = os.path.join(mm.HERE, "MANIFEST.json")
SIDECAR = os.path.join(mm.HERE, "MANIFEST.sha256")


def write():
    with open(PATH, encoding="utf-8") as fh:
        old = json.load(fh)
    outs = []
    for dirpath, _, files in os.walk(os.path.join(mm.HERE, "out")):
        for f in files:
            outs.append(os.path.relpath(os.path.join(dirpath, f), mm.ROOT).replace("\\", "/"))
    outs.sort()
    groups = mm.groups_prerun()
    groups["results"] = [mm.D + "RESULTS.md", mm.D + "PRERUN_MANIFEST.json"]
    groups["outputs"] = outs
    groups["post_run_records"] = POST_RUN
    man = {
        "stage": old["stage"],
        "reissue": "2026-12-22, independent review finding F4: adds post_run_records; previous digest "
                   + PREVIOUS_DIGEST,
        "hash_rule": old["hash_rule"],
        "source_commit": mm.git("rev-parse", "HEAD"),
        "source_commit_note": "HEAD when this manifest was reissued; src/ is byte-identical to origin/master e9dea8f",
        "src_diff_vs_e9dea8f": mm.git("diff", "--stat", "e9dea8f", "--", "src"),
        "versions": old["versions"],
        "groups": groups,
        "files": {f: mm.sha(f) for g in groups.values() for f in g},
    }
    with open(PATH, "w", newline="\n") as fh:
        json.dump(man, fh, indent=1)
        fh.write("\n")
    with open(PATH, "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    with open(SIDECAR, "w", newline="\n") as fh:
        fh.write(f"{digest}  MANIFEST.json\n")
    print(f"wrote MANIFEST.json ({len(man['files'])} files), sha256 {digest}")


def verify():
    with open(PATH, "rb") as fh:
        digest = hashlib.sha256(fh.read().replace(b"\r\n", b"\n")).hexdigest()
    with open(SIDECAR, encoding="utf-8") as fh:
        want = fh.read().split()[0]
    bad = 0
    if digest != want:
        print("SIDECAR MISMATCH:", digest, "!=", want)
        bad += 1
    with open(PATH, encoding="utf-8") as fh:
        man = json.load(fh)
    for f, h in man["files"].items():
        if not os.path.exists(os.path.join(mm.ROOT, f)):
            print("MISSING:", f)
            bad += 1
        elif mm.sha(f) != h:
            print("CHANGED:", f)
            bad += 1
    if bad:
        print("MANIFEST FAILED")
        return 1
    print(f"MANIFEST OK ({len(man['files'])} files, sha256 {digest})")
    return 0


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else ""
    if arg == "--write":
        write()
    elif arg == "--verify":
        sys.exit(verify())
    else:
        sys.exit(__doc__)
