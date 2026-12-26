# printQuaidsIncidence

## Purpose

Prints an incidence table from
[quaidsWelfareIncidence](quaidsWelfareIncidence.md) or
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md).

## Format

```gauss
call printQuaidsIncidence(inc);
```

## Parameters

- `inc` (*`quaidsIncidenceOut` structure*) - the incidence table.

## Returns

Nothing. Output only.

## Remarks

The printout has, in order:

1. a header with the scenario name and kind, the model, its tier (which
   applies to the point values; the SE columns below carry no tier), and
   `alpha0`, plus a note when a Stone-index (LA-AIDS) evaluation uses
   `alpha0 /= 0`;
2. the `seParam` source and the design flags (strata, PSU, FPC,
   singleton-PSU rule), and the reminder that `seParam` and `seDesign` are
   separate components and are not added;
3. per group: valid households, population weight, weight share and
   excluded (invalid) weight share;
4. CV and EV: mean per household and loss as a percentage of expenditure
   (ratio of totals), each with `se(param)` and `se(design)`, and the loss
   share;
5. exact CV next to the first- and second-order approximations (loss as %
   of expenditure) and their gaps;
6. for tax scenarios, mean CV, revenue change and excess burden.

`se(param)` is missing after
[quaidsWelfareIncidence](quaidsWelfareIncidence.md), which computes
`seDesign` only. Group labels are `G<code>` and `All`.

## Examples

```gauss
inc = quaidsWelfareIncidence(hw, des, grp);
call printQuaidsIncidence(inc);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsWelfareIncidence](quaidsWelfareIncidence.md),
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md),
[printQuaidsScenarioWorkflow](printQuaidsScenarioWorkflow.md)
