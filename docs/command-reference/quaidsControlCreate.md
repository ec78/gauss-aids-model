# quaidsControlCreate

## Purpose

Creates a `quaidsControl` struct populated with default estimation options.
Choose the model with [quaidsSetModel](quaidsSetModel.md).

## Format

```gauss
aCtl = quaidsControlCreate();
aCtl = quaidsSetModel(aCtl, "la-aids");
```

## Parameters

None.

## Returns

`aCtl` is a `quaidsControl` structure with fields:

| Field | Default | Meaning |
| --- | --- | --- |
| `linear` | `0` | `1` = no quadratic term (LA-AIDS or iterated AIDS); `0` = quadratic log-expenditure term (QUAIDS) |
| `maxiter` | `50` | `1` = one step with the Stone price index (LA-AIDS when `linear = 1`); `>1` = iterate with the translog index |
| `homogenous` | `1` | `1` = impose homogeneity (and test/report symmetry); `0` = unconstrained |
| `alpha0` | `0` | Fixed value of the translog price-index intercept `alpha_0` |
| `err` | `.0001` | Relative parameter-change convergence tolerance |
| `goodNames` | `0` | Names of the goods for every report that takes `aCtl`; `0` = `W1..Wn`. Set with [quaidsSetControlNames](quaidsSetControlNames.md) |
| `shifterNames` | `0` | Names of the intercept shifters; `0` = `X1..` |
| `instrNames` | `0` | Names of the instruments; `0` = `Z1..` |
| `othnam` | `""` | **Deprecated (0.8.0, removal 1.0.0).** A `string` field, so it can never hold the `(K+N+H)x1` name vector it was meant for (a `$|` or `0$+` vector fails with `G0071 : Type mismatch`). `""` (no names) works as before. A non-empty string is read as names separated by spaces, commas or tabs, in the old layout (shifters, then goods, then instruments), with a one-time deprecation notice naming [quaidsSetControlNames](quaidsSetControlNames.md); too few names is an error, and a set `goodNames`/`shifterNames`/`instrNames` takes precedence (before 0.8.0 any non-empty value failed with `G0053 : Illegal index`). |
| `b0` | `0` | Optional user-supplied starting values; `0` = use built-in starting values. For `quaidsFit()`, a supplied matrix must match the reduced raw coefficient matrix shape used by the homogeneity stage (`qOut.homogB`). For `quaidsZeroFit()`, it must match the raw, pre-recovery coefficient shape (`zOut.bRaw`) -- **not** `zOut.b`, which is in recovered, absolute-price form and can differ in both shape and basis |
| `relax` | `1` | Under-relaxation factor for the iterated (`aCtl.maxiter>1`) fixed-point update, `(0,1]`; `1` = no damping. See Remarks |
| `exogenous` | `0` | Expenditure mode: `0` = IV control function (the default); `1` = exogenous (Experimental, prints a warning on every fit). Set it with [quaidsSetExpenditureMode](quaidsSetExpenditureMode.md) |

Structure-inference return typing means callers do not need to pre-declare
`struct quaidsControl aCtl;` before assignment.

## Remarks

Set `aCtl.linear = 1` for LA-AIDS/iterated AIDS, `0` for QUAIDS. For the
one-step Stone-index LA-AIDS special case set **both** `aCtl.linear = 1`
and `aCtl.maxiter = 1`. `maxiter == 1` always uses the Stone index, but
`linear` still controls the quadratic term: `linear = 0, maxiter = 1` (the
default `linear` plus `maxiter = 1`) fits a one-step Stone-index QUAIDS
with a `lambda` row, labelled `"Stone QUAIDS"` in `qOut.model` (support
tier Experimental; 0.7.0 and earlier labelled it `"LA-AIDS"`). Use
`aCtl = quaidsSetRestrictions(aCtl, "none")` to fit unconstrained, e.g. before calling
`quaidsHomogeneityTest`/`quaidsJointTest`, which both require an
unconstrained fit.

**Choose the model.** The defaults above (`linear=0`, `maxiter=50`)
select QUAIDS with iteration -- the highest-risk combination on the
support-tier list: a 200-seed sweep measured a 76% combined
convergence-failure rate for QUAIDS at these settings, versus 0% for
LA-AIDS (`linear=1, maxiter=1`). Follow the call with
`aCtl = quaidsSetModel(aCtl, "la-aids")` (or `"aids"`, `"stone-quaids"`,
`"quaids"`). The defaults stay as they are, and the call prints nothing,
through `0.x`; from `1.0.0` the default model becomes `"la-aids"`. Code
that calls `quaidsSetModel`, or sets `linear` and `maxiter` itself, is
not affected by that change. The call takes no arguments, so the old
spelling `aCtl = quaidsControlCreate;` (without parentheses) still works.
Always check `qOut.converged` after an iterated fit, and see the [README's
Model & Feature Support Tiers](../../README.md#model--feature-support-tiers)
or the [Feature Support Matrix's Support Tier
Summary](../FEATURE_SUPPORT_MATRIX.md#support-tier-summary).

`aCtl.homogenous` is a historical field-name misspelling retained for
source compatibility through the `0.x` series. New application code
should read/write it via [quaidsGetRestrictions](quaidsGetRestrictions.md)/
[quaidsSetRestrictions](quaidsSetRestrictions.md) instead of referencing
the misspelled field name directly -- see the
[compatibility policy](../../README.md#compatibility-policy) and
[`docs/public-api.json`](../public-api.json).

`aCtl.relax` trades convergence speed for stability on the
iterated estimator's fixed-point update: `b_new = relax*b_solved +
(1-relax)*b_old` each iteration. A 200-seed sweep
(`tests/quaids_convergence_sweep.e`) found `relax=.75` measurably reduced
the estimator's convergence-failure rate versus the default `relax=1`;
more aggressive damping (`.5`, `.3`) did not help further and often made
things worse. Not a convergence guarantee -- see
[Feature Support Matrix](../FEATURE_SUPPORT_MATRIX.md#notes).

`quaidsControl` also has a private field `_exogInner`, set only by the
package's own refitting helpers on their inner exogenous-mode fits. It is
not an option: never set it by hand (a fit with it set skips the
exogenous-mode warning and the endogeneity test; with instruments it
reports `qOut.endogTestReason = "not computed for an internal refit"`,
and with `instr = 0` the reason stays `"no instruments"`).

## Examples

```gauss
// LA-AIDS (Stable)
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

// iterated QUAIDS with more iterations, unrestricted, named goods
aQ = quaidsSetModel(quaidsControlCreate(), "quaids");
aQ.maxiter = 100;
aQ = quaidsSetRestrictions(aQ, "none");
aQ = quaidsSetControlNames(aQ, "Food" $| "Housing" $| "Other");
qQ = quaidsFit(w, intcpt, prices, totexp, instr, aQ);
```

## Source

`quaidsutil.src`

## See Also

[quaidsSetModel](quaidsSetModel.md), [quaidsFit](quaidsFit.md), [quaidsTier](quaidsTier.md),
[quaidsSetRestrictions](quaidsSetRestrictions.md), [quaidsGetRestrictions](quaidsGetRestrictions.md), [quaidsSetControlNames](quaidsSetControlNames.md)
