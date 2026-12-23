# B3 protocol v3 results namespace

Fresh at the v3 freeze (Host-Isolation Amendment HI-1, 2026-10-27): this
file is the only content. Under v3 only the supervisor
(`b3v3_supervisor.py`) writes here: its session records under
`supervisor/<session>/` (start, heartbeat, gate, launch, exit) and, through
the supervised driver (`run_b3.ps1` v3), every stage's evidence. Nothing
from v1 (`../../tvp_boundary_inference_b3/results/`) or v2
(`../../tvp_boundary_inference_b3_v2/results/`) is copied, read, pooled or
reused: no jobs, rows, fits, run state, clocks or fit counts. A later
authorized v3 S0 starts the plan at its first job. `verify_b3_freeze.py`
refuses any other content here until the first v3 supervisor session has
started.
