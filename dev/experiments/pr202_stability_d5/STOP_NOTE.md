# PR-202 D5: execution stopped at H2 QUAIDS seed 6173 (awaiting owner decision)

Written 2026-12-21 by the D5 worker. No analysis has been run and no
detection, false-alarm or population statistic has been computed or viewed.

## What happened

- Prerequisites passed: freeze manifest `MANIFEST OK (33 files)`; pre-run
  manifest committed (b356ca4); A1 PASS (340/340); E `EQUIVALENCE OK`;
  interim look OK (integrity clean, projected 0.75 h).
- Main run started 2026-12-21 00:43:54 (one fresh tgauss process per seed).
  Completed: H1 AIDS 170/170, H1 QUAIDS 170/170, H2 AIDS 200/200,
  H2 QUAIDS 6001-6172 (172/200). Not run: H2 QUAIDS 6173-6200, det (G4), G6.
- **H2 QUAIDS seed 6173** started 01:24:49 and had produced no output when the
  worker's own background-command limit (2 h for the whole chain) killed
  the chain at about 02:43:54, so after about 79 min (about 4,740 s) on this seed.
  The tgauss process no longer exists. Its log `out/H2/logs/m1_s6173.log` is empty, and
  `.log.err` holds only the GAUSS banner and job header. No
  `out/H2/m1_s6173.txt` was written. The runner's own per-seed timeout (7,200 s)
  had not been reached.
- For comparison, the longest completed seed was 36.7 s (H2 QUAIDS 6063).
  Sum of completed job wall time: 0.83 h.

## Why the worker stopped instead of resuming

The frozen protocol has no per-fit wall-clock cap and no rule mapping an
unfinished fit to a status. Section 8.3: 8 h cap for all of D5, "Seeds over
900 s are listed. Timing is never a decision input". Section 9: crash and
harness error are integrity failures, and the fix is to rerun **all** seeds of the
affected set. Section 9 also says any change to sections 2-7 is a revision, after which H2 is
replaced by 6201-6400. Seed 6173: stalled; cause unknown; not reproduced (the kill came from the
worker's tool limit, not from the protocol; the seed took 7.59 s in the
later rerun).
Choosing among "let it run with no cap", "rerun H2 under section 9" or
"revise" is an owner decision.
