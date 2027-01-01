# quaidsSetModel

## Purpose

Sets `aCtl.linear` and `aCtl.maxiter` for one of the four models in one
step.

## Format

```gauss
aCtl = quaidsSetModel(aCtl, model);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*) - for example from
  [quaidsControlCreate](quaidsControlCreate.md).
- `model` (*string*) - the model; case does not matter:

  | model value | sets aCtl.linear | sets aCtl.maxiter | Model (`qOut.model`) | Tier |
  | --- | --- | --- | --- | --- |
  | `"la-aids"` | `1` | `1` | LA-AIDS, Stone price index | Stable |
  | `"aids"` | `1` | `50` | iterated AIDS | Experimental |
  | `"stone-quaids"` | `0` | `1` | Stone QUAIDS | Experimental |
  | `"quaids"` | `0` | `50` | iterated QUAIDS | Experimental |

## Returns

`aCtl` with `linear` and `maxiter` set; every other field unchanged.

## Remarks

Any other value, including `""`, stops with an error that lists the four
names. Set other options after it (for example `aCtl.maxiter = 100` for a
longer iterated fit). Without it, `quaidsControlCreate()` gives iterated
QUAIDS (`linear = 0`, `maxiter = 50`) through `0.x`; from `1.0.0` the
default becomes `"la-aids"`. See the [README's Model & Feature Support
Tiers](../../README.md#model--feature-support-tiers).

New in 0.8.0 (stage E of the fresh-user audit, U5).

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print qOut.model;      // LA-AIDS
```

## Source

`quaidsutil.src`

## See Also

[quaidsControlCreate](quaidsControlCreate.md), [quaidsSetRestrictions](quaidsSetRestrictions.md), [quaidsTier](quaidsTier.md), [quaidsFit](quaidsFit.md)
