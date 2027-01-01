"""seed_scan.py -- the A3 seed-overlap scan (README section 5), committed so
it can be rerun (review N7).

Usage (from this directory):  python -I seed_scan.py [lo] [hi]
Default range 60,000,000-62,999,999 (the A3 block 61,010,001-61,200,100
with a margin). Two parts:
  1. every tracked file of the working tree: integers, plain or with
     thousands separators, that are not part of a hexadecimal digest, an
     identifier or a decimal number (so digests in JSON / .sha256 files and
     floats in CSV outputs do not produce false hits);
  2. `git grep` over every local and remote branch ref, JSON and .sha256
     excluded (their hex digests contain such digit runs; part 1 covers the
     working-tree JSON files with the hex-aware pattern).
The A3 directory itself is excluded from part 1 (its own seeds are in it).
Prints the hits and exits 1 if there are any.
"""
import collections, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SELF = "dev/experiments/a3_comparison/"
PAT = re.compile(r'(?<![0-9a-zA-Z.])(\d{1,3}(?:,\d{3})+|\d+)(?![0-9a-zA-Z]|\.\d)')


def main():
    lo = int(sys.argv[1]) if len(sys.argv) > 1 else 60000000
    hi = int(sys.argv[2]) if len(sys.argv) > 2 else 62999999
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True).stdout.strip()
    files = subprocess.run(["git", "ls-files"], cwd=top, capture_output=True, text=True).stdout.split("\n")
    hits = collections.Counter()
    for f in files:
        if not f or f.startswith(SELF):
            continue
        try:
            txt = open(os.path.join(top, f), encoding="utf-8", errors="ignore").read()
        except OSError:
            continue
        for m in PAT.finditer(txt):
            if lo <= int(m.group(1).replace(",", "")) <= hi:
                hits[f] += 1
    refs = [r for r in subprocess.run(["git", "for-each-ref", "--format=%(refname)", "refs/heads", "refs/remotes"],
                                      cwd=top, capture_output=True, text=True).stdout.split("\n") if r and not r.endswith("/HEAD")]
    # digits of the range's leading part, plain or comma-separated; refined by value below
    rx = r"(^|[^0-9a-zA-Z.])([0-9]{8}|[0-9]{2},[0-9]{3},[0-9]{3})([^0-9a-zA-Z]|$)"
    g = subprocess.run(["git", "grep", "-I", "-h", "-o", "-E", rx] + refs + ["--", ":!*.json", ":!*.sha256", ":!" + SELF + "*"],
                       cwd=top, capture_output=True, text=True).stdout
    gh = 0
    for line in g.splitlines():
        v = int(re.sub(r"[^0-9]", "", line) or 0)
        if lo <= v <= hi:
            gh += 1
            print("ref hit:", line.strip())
    print("working tree: %d files scanned, %d file(s) with hits %s" % (len(files), len(hits), dict(hits)))
    print("git grep over %d refs: %d hit(s)" % (len(refs), gh))
    sys.exit(1 if hits or gh else 0)


if __name__ == "__main__":
    main()
