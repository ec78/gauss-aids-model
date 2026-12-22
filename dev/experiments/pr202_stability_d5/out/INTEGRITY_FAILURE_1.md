# D5 integrity failure 1 of 2 (protocol section 9)

**What failed:** the first H2 run, H2 QUAIDS seed 6173 (model 1).

**Written reason:** The agent tool's 2 h background-command limit killed the
chain running tgauss on H2 QUAIDS seed 6173. It had run about 79 min (started
2026-12-21 01:24:49, killed about 02:43:54) with no output: stalled; cause
unknown; not reproduced. GAUSS reported no error, and the 8 h D5 runtime cap
had not been reached.
Classified as a harness integrity failure on owner decision 2026-12-21
(option b; see STOP_NOTE.md).

**Remedy (section 9):** all H2 seeds 6001-6200, both models, are rerun from
scratch with no per-seed time limit. The only limit is the 8 h total D5 cap,
and seeds over 900 s are listed. The failed attempt's outputs are kept,
unchanged, in `out/H2_attempt1_failed/` (H2 AIDS 200 files, H2 QUAIDS
6001-6172). They are excluded from the analysis: `d5_lib.load_set` reads
only `out/H2/`.

**8 h cap accounting:** D5 execution wall time counts from the A1 start
(about 00:38:57) and includes the failed attempt. Used before the rerun:
about 7,497 s (00:38:57 to 02:43:54), leaving 21,303 s. The
`run_d5_resume.ps1` deadline is set from that figure. If it is reached, that
is recorded as the result and not extended.
