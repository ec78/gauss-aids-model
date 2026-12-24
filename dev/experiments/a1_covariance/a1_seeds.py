"""A1/A2 seed table (protocol dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md draft
v2.1, sections 6.2, 6.3, 8.2 and 8.3). P3 freeze-time item; self-contained
(standard library only, imports nothing from the harness).

    python -I a1_seeds.py --write seeds.csv    write the table (refuses to overwrite)
    python -I a1_seeds.py --check seeds.csv    exit 0 and print "SEEDS OK" iff the file
                                               is byte for byte the rule's table
                                               (CRLF read as LF)

One row per (block, k, r): block,k,r,seed. k is the design index of
section 6.2 (R_k = 1000 for k = 1..9, 500 for k = 10). Blocks (8.2):

  dev_data   90,000,000 + 10,000 k + r   r = 1..50, every k
  dev_boot   90,500,000 + 10,000 k + r   r = 1..50, every k (dev WB; dev PB on
                                         k = 2, r <= 5 uses the same seed, 8.2)
  conf_data  91,000,000 + 10,000 k + r   r = 1..R_k
  conf_wb    92,000,000 + 10,000 k + r   r = 1..R_k
  conf_pb    93,000,000 + 10,000 k + r   the PB subset of 6.3: k = 2 and k = 3
                                         r = 1..100, k = 1 r = 1..25
  rev_data / rev_wb / rev_pb   94 / 95 / 96,000,000 + 10,000 k + r, as conf

The A2 harness-test ("smoke") block, 97,000,000 + 10,000 k + r (data) and
97,500,000 + 10,000 k + r (bootstrap), is not a protocol block and is never
in this table.
This script never runs a fit; it only writes and checks the table.
"""
import os
import sys

HEADER = "block,k,r,seed"
R_K = {k: 1000 for k in range(1, 10)}
R_K[10] = 500
DEV_R = 50
PB_SUBSET = {2: 100, 3: 100, 1: 25}          # protocol 6.3: k -> last r with PB
BASES = {
    "dev_data": 90_000_000, "dev_boot": 90_500_000,
    "conf_data": 91_000_000, "conf_wb": 92_000_000, "conf_pb": 93_000_000,
    "rev_data": 94_000_000, "rev_wb": 95_000_000, "rev_pb": 96_000_000,
}


def seed(block, k, r):
    return BASES[block] + 10_000 * k + r


def rows():
    out = []
    for k in sorted(R_K):
        for r in range(1, DEV_R + 1):
            out.append(("dev_data", k, r))
        for r in range(1, DEV_R + 1):
            out.append(("dev_boot", k, r))
    for pre in ("conf", "rev"):
        for k in sorted(R_K):
            for r in range(1, R_K[k] + 1):
                out.append((f"{pre}_data", k, r))
            for r in range(1, R_K[k] + 1):
                out.append((f"{pre}_wb", k, r))
            for r in range(1, PB_SUBSET.get(k, 0) + 1):
                out.append((f"{pre}_pb", k, r))
    return [(b, k, r, seed(b, k, r)) for b, k, r in out]


def text():
    return HEADER + "\n" + "".join(f"{b},{k},{r},{s}\n" for b, k, r, s in rows())


def sanity():
    """Invariants of the rule (raise AssertionError on violation)."""
    rs = rows()
    seeds = [s for *_, s in rs]
    assert len(set(seeds)) == len(seeds), "seed collision inside the table"
    assert all(90_000_000 <= s <= 96_999_999 for s in seeds), "seed outside 90,000,000..96,999,999"
    assert all(s < 2 ** 31 - 1 for s in seeds), "seed not below 2^31 - 1"
    # blocks never overlap: 10,000 k + r < 500,000 for every k, r used here
    assert all(10_000 * k + r < 500_000 for _, k, r, _ in rs)
    return len(rs)


def check(path):
    """(ok, message) for the --check of a seeds file."""
    try:
        with open(path, "rb") as fh:
            got = fh.read().replace(b"\r\n", b"\n").decode("utf-8")
    except OSError as e:
        return False, f"SEEDS FAILED: cannot read {path}: {e}"
    except UnicodeDecodeError as e:
        return False, f"SEEDS FAILED: {path} is not valid UTF-8: {e}"
    want = text()
    if got == want:
        return True, f"SEEDS OK ({len(rows())} rows)"
    gl, wl = got.split("\n"), want.split("\n")
    for i, (a, b) in enumerate(zip(gl, wl), start=1):
        if a != b:
            return False, f"SEEDS FAILED: line {i}: {a!r}, rule gives {b!r}"
    return False, f"SEEDS FAILED: {len(gl) - 1} lines, rule gives {len(wl) - 1}"


def main(argv):
    if len(argv) != 2 or argv[0] not in ("--write", "--check"):
        print(__doc__)
        return 2
    n = sanity()
    if argv[0] == "--write":
        if os.path.exists(argv[1]):
            print(f"{argv[1]} exists -- the seed table is written once. STOP.")
            return 1
        with open(argv[1], "w", newline="\n", encoding="utf-8") as fh:
            fh.write(text())
        print(f"wrote {argv[1]} ({n} rows)")
        return 0
    ok, msg = check(argv[1])
    print(msg)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
