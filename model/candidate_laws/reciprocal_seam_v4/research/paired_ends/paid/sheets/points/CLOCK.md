# How much of the scale can 1950 calibrate?

**2a · A conditional prediction from twelve charged frequencies.**
Receiver 1950 constrains the exchange before either sheet measures
its work. With equal count units, colour transport and the specified
eight-pair link, this predicts .2945501557 to .2945501606 radians
per T. The [point results](README.md) include this value. The
calculation tests a transfer across constructions.

[Design](CLOCK_PLAN.md) · [Calculation](pulse.py) ·
[Tests](test_points.py) · [Scalar identities](Point.lean)

## A scale separate from the charged spectrum

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Use the two [holding experiments](../../../../../openwave/row_23/source_meter.md)
at 1950 with f = −1, 0 and kick 27. The [replay](../../../../../openwave/row_23/source_meter.py)
keeps the failed opening, two one-step observations and the three
random-wait comparisons. Allow the stated 10⁻⁹ input errors and
electric coefficient up to one. The two sets of 54 phase lifts
give one common interval for χ, .0092591722 to .0092593464 per
squared electric unit per continuing count. The changed pulse
fails the common fit.

The product of this interval and each independently inferred gap
in squared units lies wholly between zero and π. The measured
folded angle is therefore the actual gap Ω on that domain.
Use its direct interval to avoid broadening the result by treating
the electric fit and gap as independent. If x is the measured
squared line imbalance, the exchange is Ω√(1−x)/2. Intersect
both preparations. This gives g between .7853981570 and
.7853981698. This refinement uses the same pulse records.

With a colour turn exp(−ig(I−swap)) the two-matchings relative
half trace at π−q is 1−2 sin²(g) sin²(q/2). One sweep takes
two continuing counts. The speed at small q is sin(g)/2
in cells per count. The guide sets the internal link to
g(I−2S₋)/4 with downward shift S₋. Its zero-pitch price is
Tg times the least singular value divided by four. To bracket
that value, test positive definiteness of the link square minus
the trial square by all leading principal minors, using integer
arithmetic. The first minor before clearing denominators is
1−x² and each subsequent determinant is (5−x²) times the
previous one minus four times the one before that. Bisect
the singular value on a grid of 10⁻¹⁵.

| Comparison | Prediction from 1950 | Independent point fit, both banks |
| --- | ---: | ---: |
| Symmetric rest price | .2945501557 to .2945501606 | .29449 to .29458 |
| Surface speed | .3535533883 to .3535533929 | .35336 to .35374 |
| Normal speed under common motion | same | .3535460 to .3535585 |

The price divided by 9Tχ lies between .01380690 and .01380717.
This ratio compares with a three-unit link price. It has no
identification with a laboratory coupling. Reducing the internal
coefficient to three quarters fails the rest prediction alone.
Reducing normal motion by a tenth fails the normal speed alone.
Adding 2π per count to each charged excitation preserves every
integer-time phase. The shifted debit fails the absolute store
comparison. The source fixes a coefficient on the v4 holding
sector. The eight internal pairs, their coupling, the clock
correspondence and the physical identity of the excitation
require separate evidence. The [Planck tick exclusion](../../../SCALE.md)
applies to the ordinary guide.

## Can line weights imitate a volume change?

**2b · Coverage and timing.** In the [six-holder test](../../../../../openwave/row_26/return_lines.md)
the first signed return at 288 is 1/2−i/2. The normalized trace
is 1/6−i/2. Duplicating the sector invisibly preserves every local
moment. On the sheets, uniform seats and translation symmetry
justify the trace weight for one specified copy. If only a
fraction 124/128 of transfers is seen, the first x line suggests
128 layers. Omission of an entire identical sector is invisible
to a source restricted to its original copy.

A check without line multiplicities uses the higher
surface-constant debit W. With the local fee b, rest estimate m
and speed v calibrated from the pulse, invert

    D = 2π / arcsin(√((W−b)²−m²)/(Tv)).

Allow the internal link error on the higher line. Each bank
gets 123.9982 to 124.0026 and rejects 128. On the changed
registration each gets 131.9980 to 132.0030. Under a tenth
reduction in normal speed this formula gives 137.78 to 137.80,
inconsistent with both the measured weight and the domain.
It tests the common-speed hypothesis. The [proper area
argument](../../../../../openwave/row_26/proper_trace.md)
requires physical cell coverage, fields and clocks beyond
these finite translation counts.

## Counter and work budget

Each instrument samples 2⁵⁶ synthetic offers. Count marks through
five, transfers above the window, and offers without net transfer.
Between marks use the [cosine pointer](../../packet/POINTER.md)
of half width 10⁻⁵ followed by random rounding to either adjacent
mark with the probabilities that conserve the mean. Integrating
the triangular rounding weights against the cosine-squared
density gives the counter law. The test checks these integrals
by independent quadrature. Contiguous groups of at most four
marks can enter the fit. The full-spectrum check confirms
separation on all used groups. Other lines, clipped groups and
ambiguous harmonics stay in the output counts.

Budget 2²⁸ marginal comparisons at joint 99% on the point trials.
For L = log(2 × 2²⁸/.01) use √(2L/n) for a signed mean on n hits
and multiply it by 10⁻⁵ + 1/65536 for a line centre. Add 10⁻¹¹
for numerical evaluation. On N offers allow √(L/N) in square
root of frequency by the binomial relative entropy bound.
These are counting margins under independent offers and the
specified response, including the uniform seat assumption.
The neutral survey and the pulse have their own error budgets.

The neutral store reserves 1024 per offer. For a fixed seat
let A and B be the empty and occupied fractions, and X and Y
their respective unsigned energy sums weighted by that seat.
For addition, successful transfers cost X plus the fee times A
on average per offer. The blocked branch contributes BX+AY,
from one particle and one hole. For removal exchange the roles
of X,Y and A,B and reverse the fee. Average over seats and
both arm signs. The mean direct cost before the fee is half the
mean magnitude M, and blocked work lies between zero and M.
For the mean squared energy J and upper magnitude H use
J/H ≤ M ≤ √J. The momentum average of each (1−cos k)²/2
has mean 3/4 and variance 17/32. The internal shift contributes
4 × 7/8 to the link square. This gives the bounds in the raw
records including unresolved work. The ladder uses the
operator bound on its modified normal term. The ordinary
mean cost per offer lies between 53 and 342. Apparatus
construction and reset are outside this balance.

## Reproduce

From the repository root in PowerShell, omit `--raw` for the
point summaries alone. The counters are generated from the
finite spectrum. They are separate from the v4 follow-ups.

```powershell
$mod = "model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.points"
python -m $mod --raw
python -m "$mod.pulse"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$mod.test_points"
```
