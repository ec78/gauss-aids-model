# O16: "Stone QUAIDS" model label, freeze-manifest re-issue

Owner decision O16 (2026-12-31, `dev/ROADMAP.md` section 4.1): `quaidsFit()`
with `aCtl.linear = 0` and `aCtl.maxiter = 1` is labelled `"Stone QUAIDS"`
(tier Experimental) instead of `"LA-AIDS"`, in `src/quaids.src` and
`src/quaidsscenario.src` (`_qsModelName`). Both changes are additions only
(commit `33a8e0e`).

Every freeze manifest that hashes either file is re-issued as a pinned
modification of exactly those two files, keeping the previous manifests:

- `reissue_o16.py` (this directory) re-issues the D-C2.3 chain
  (convergence-anderson, PR-202 D1, the symmetry prototype, PR-202 D2, the
  D5 pre-run and final manifests) plus the A1 covariance freeze and the TVP
  speed T2 freeze and pre-run manifests. It imports the frozen D-C2.3 tool
  `dev/experiments/dc2_exogenous/reissue_frozen_manifests.py` unchanged and
  allows a drifted frozen file only if it is one of the two pinned blobs.
  The T2 kept copies are in `kept/`, because the T2 pre-run manifest
  covers every tracked file in its own directory.
- `dev/experiments/dc2_size_power_d2/dc2_reissue_manifest.py
  reissue-modified-o16` re-issues the D-C2.2 freeze (third re-issue; the
  second is kept as `FREEZE_MANIFEST.r2.json`).

```
python -I dev/experiments/o16_stone_quaids_label/reissue_o16.py verify
python -I dev/experiments/dc2_size_power_d2/dc2_reissue_manifest.py verify
```

The reach analysis (no frozen harness, analyzer or gate reads the model
label or the scenario tier for this combination) is in `dev/ROADMAP.md`
O16 and in each manifest's re-issue record.
