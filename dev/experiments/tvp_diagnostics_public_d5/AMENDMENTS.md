# D5 protocol amendments

`PROTOCOL.md` is frozen. Corrections are recorded here rather than by
editing it again. This file is not listed in `FREEZE.sha256`.

## Amendment 1: post-measurement, description-only time-cap unit correction

Recorded retroactively after the independent review
(`INDEPENDENT_REVIEW.md`, finding F2). The correction itself was made in
place in `cdabed7`, without an amendment record at the time.

Text as frozen in `d6e0c7b`:

```
- Fit caps: `maxIters=2000`, `maxTime=600` seconds per arm.
```

Text after `cdabed7`, now the current `PROTOCOL.md`:

```
- Optimizer caps: `maxIters=2000`, `maxTime=600` minutes per arm (the
  `quaidsTVPControl.maxTime`/CMLMT unit). The runner imposes the effective
  bounded wall-clock limit: 2,400 seconds for the complete GAUSS process.
```

**Reason.** The frozen text gave the wrong unit. `quaidsTVPControl.maxTime`
is in minutes (`src/quaids.sdf` and
`docs/command-reference/quaidsTVPControlCreate.md`). The executed probe sets
`tvpCtl.maxTime = 600` (`probe_public_p6.e`), so each arm's real cap was 600
minutes. The bound that actually limited the run was the runner's 2,400-second
process timeout (`run_public_p6.ps1`, `TimeoutSeconds = 2400`). Both values
were already in the frozen harness. The correction describes what ran.

**Timing.** The correction came after measurement:

1. `d6e0c7b` (2026-10-22 16:11 -0400): protocol, probe, runner and include
   chain frozen.
2. `f595274` (16:43): results committed.
3. `cdabed7` (16:53): `PROTOCOL.md` corrected in place and its
   `FREEZE.sha256` line re-hashed.

**Superseded hash.** In `FREEZE.sha256`, the `PROTOCOL.md` line changed from
`598411b4e43fe8283571eb780517232b62f0450fecac5e958c3bfe2f8906c39b` (the text
frozen before measurement) to
`d0e34999e9c5e5bedf303ffda425e7a5cf4655dc9759c70811e3f93782119707`. Both are
LF-normalized hashes. To recover the original text, run
`git show d6e0c7b:dev/experiments/tvp_diagnostics_public_d5/PROTOCOL.md`.

**Effect.** None on the evidence. No executed file changed: the probe,
runner and include-chain hashes are identical before and after `cdabed7`. No
cap value, threshold, prior value or acceptance check changed. All three arms
returned `rc=0`, so no iteration or time cap was hit, and the D5 verdict
stands.
