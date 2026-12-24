# TVP speed stage T1: profile and feasibility probes (dev-only)

These are the exploratory probes behind `dev/TVP_SPEED_DESIGN.md`. They
are **not a frozen study and not speed evidence**: single runs on a shared,
memory-constrained machine. They used seed 1001 (already public) and the
P6 anchor only. No T2 seed (7001-7999) was touched.

- `t1_lib.src`: a line-for-line copy of `_quaidsTVPMLEFit()` and sslib
  v2.1.2 `_ssFitTVPImpl()` with phase timers. It takes optimizer
  settings `mode | algorithm | switch | covParType | lineSearch |
  gradMethod`. Mode 0 is shipped (numerical), mode 1 is S0 (gradient on
  every call) and mode 2 is `ind`-aware analytic. It reads sslib-private
  symbols (`_tvpLFNImpl`, `_ssActive*`), which is acceptable for a probe
  but not for `src/`.
- `t1_prof.template.e` and `gen.sh`: one job per cell
  (`bash gen.sh name n1 tobs seed harm dmode llref doship cap qmult vars`;
  variant lists in `vb.txt`/`vc.txt`). Run from this directory.
- `p_score.e`: the smoother-based (Fisher identity) Q-score probe.
  Replace `@N1@` with 2 before running.
- `p_first_job.e`: the first probe job (n12 t200 oracle q1, earlier
  5-column variant format with the gradient method left at its default),
  which holds the pure-Newton, DFP and BHHH variants. Its log summary is
  at the end of `probe_summary.txt`; that summary is a condensed
  transcription of the gitignored log, not `summarize.py` output
  (pre-freeze review R5).
- `summarize.py`: condenses the job logs. `probe_summary.txt` holds every
  probe result cited in the design.

All of these need `library cmlmt, tsmt, sslib;` with the pinned sslib
(`scripts/verify_sslib_pin.ps1`). They run under
`tests/gauss26_cfg_override`, one GAUSS process at a time. Logs and
generated `.e` jobs are not committed.
