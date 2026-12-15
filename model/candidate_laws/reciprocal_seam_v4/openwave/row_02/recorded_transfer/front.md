# Does the preparation depth predict when the signal is visible?

**2a · Hold the recovered coordinates fixed and change a phase.**
On the [six homes](README.md) test the first count at which the
absolute difference of the two lower rates exceeds .8 parts per
million. Keep all earlier comparisons. Use the same threshold for
both receivers and fields. This is a material response to the
booking. The [Level 4 distance experiment](../../row_23/price_distance.md)
uses a different guide and a colour signal.

## Design after inspecting the nominal effects

Use the first possible signal at home 3, five local counts after
the booking. At f=0 take the eigenvector of its contrast with the
lowest eigenvalue. Mix its projector with the centre just enough to
make the first difference vanish. For the other launch reflect the
uniform amplitude about the phase of its admission cross term.
This preserves the two-mode readings and the admission rate on
that panel. Freeze both preparations for the other field as well.

## Forecast before drawing the comparison counts

Use an independent stream (4077605815, |f|, 2), 2⁴⁸ trials per
marginal and the same [simultaneous bounds](depth.md). Require the
entire interval to resolve each side of the threshold. In order of
the original and reflected setting predict first counts (7,5) at
home 3 and (4,4) at home 5. At f=−1 predict (7,7) and (6,6).
Check the two prices and full two-mode readings separately.
Use the nine original pilot records to bound how long *any* launch
on these slots can hide the difference. Keep count stops separate
from proper times.

## Result

Every forecast above passes in the synthetic records. The eight price
intervals predicted separately by the two homes agree with the direct
intervals. Each independent four-component sign comparison agrees.
Here are the first resolved counts and direct prices in radians per
matched count.

| f | Preparation | Home 3 | Home 5 | Price |
|---:|---|---:|---:|---|
| 0 | Original | 7 | 4 | [−.02401,−.02388] |
| 0 | Reflected | 5 | 4 | [−.08007,−.07994] |
| −1 | Original | 7 | 6 | [−.07256,−.07242] |
| −1 | Reflected | 7 | 6 | [−.11768,−.11755] |

At f=0, home 3 at count five reads .032 and 1.366 parts per million,
respectively, each with a simultaneous allowance below .342 parts per
million. The detector resolves both sides of .8. The first preparation
also stays below threshold at count six. At f=−1 the admission rates
separate. No equality of admissions is assumed in that field.

## 1 · What is matched?

Write F for the nominal effect of the home 3 contrast at count five
in field zero. Its lowest eigenvalue λ is about −2.64 × 10⁻⁷.
The centre mean m is about 3.57 × 10⁻⁶. Write a unit eigenvector
as v+a s with v orthogonal to the uniform slot s. Mix the projector
with fraction −λ/(m−λ) of the centre. Linearity gives a zero
nominal contrast. This choice uses the design pilot.

For admission effect P put b=s†Pv. Only 2 Re(a* b) and |a|² times
the uniform expectation depend on a. Replace a by its reflection
a* b/b*. Both terms agree. The entire two-mode matrix K is unchanged
because the projection annihilates s. Both preparations have
trace K about .87510 and depth about 1.05957. The f=0 admission
rate is about .026031. The immediate field cost is 1/12 on both.

Thus even at fixed K, admission and immediate cost, the first
resolvable signal and recurring price can differ. This is a
counterexample to a rule using only those data for this instrument.
The intervention and reception sites are fixed. Nothing here
infers that the signal travelled farther. In particular the
nonlinear depth is an estimate from many trials. Treating it as
a delivered single-copy field would require an independent
[detector test](../../row_26/cut_mixture.md).

## A bound for every launch on the three slots

Use the original nine pilot responses at count seven for home 3
and six for home 5. The three sharp contrasts give the diagonal
of the Hermitian effect. Subtract the corresponding diagonal average
from each equal-pair contrast to get the real and negative imaginary
parts. With δ=2ε error per contrast, diagonal errors are at most δ
and each off-diagonal component error at most 2δ. The operator error
is bounded by the Frobenius estimate √51 δ. Add it and 10⁻¹⁰ to the
largest eigenvalue of each measured matrix. All four upper bounds
are below −.00055. Every normalized launch on those slots must
therefore give a contrast below −.00055 at the indicated stop,
under the calibrated linear response and count bounds. These are
bounds on the true contrasts. The two measured settings demonstrate
why an earlier stop need not suffice.

The 1,188 extra marginal totals bring the joint count to 19,570,
within the [same error budget](depth.md). A stop whose interval
straddles the threshold makes the first count unresolved. The
reader never skips it. The detector has no return clock or
individual event tag. The [clock test](../../row_27/clock_transfer.md)
needs separately identified arrivals.

[Experiment and count reader](front.py) · [Checks](test_front.py)

~~~sh
python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_02.recorded_transfer.front --raw
~~~
