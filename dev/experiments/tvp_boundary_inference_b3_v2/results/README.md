# B3 protocol v2 results namespace

Fresh at the v2 freeze (Amendment A1, 2026-10-27): this file is the only
content. `run_b3.ps1` (v2) writes every v2 stage's evidence here. Nothing
from the stopped v1 study (`../../tvp_boundary_inference_b3/results/`) is
copied, read or reused: no jobs, rows, run state, clocks or fit counts. A
later-authorized v2 S1 restarts at r = 1. `verify_b3_freeze.py` refuses any
other content here until the first v2 session has started.
