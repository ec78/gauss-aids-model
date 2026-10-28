# B3 protocol v3.1 results namespace

Fresh at the v3.1 freeze (Operational Hotfix HF-1, 2026-10-28): this file is
the only content. Under v3.1 only the supervisor (`b3v3_supervisor.py` in
this namespace) writes here: its session records under
`supervisor/<session>/` and, through the supervised driver (`run_b3.ps1`
v3.1), every stage's evidence. Nothing from v1, v2 or v3 (including the
locked v3 S0 sessions under
`../../tvp_boundary_inference_b3_v3/results/supervisor/`) is copied, read,
pooled or reused: no jobs, rows, fits, gates, canaries, run state, clocks or
restarts. A later authorized v3.1 S0 starts the plan at its first job.
`verify_b3_freeze.py` refuses any other content here until the first v3.1
supervisor session has started.
