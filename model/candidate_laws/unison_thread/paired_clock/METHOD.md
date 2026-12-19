# The two clock forecasts and the electrical control

[Observer comparison](README.md) · [Predictions](forecast.py)
· [Scoring](score.py) · [Second calculation](audit.py)
· [Electrical readings](source.json) · [Source off](blank.json)

## 2a · A sign prediction

With the measured pulse differences, earlier gains, local visits
and stated reset and analyser, propagate a hand from its last
reset. The forward calculation uses the oriented link and the
three-dimensional block's clock projectors. The reverse one
pulls the effect back through the remaining receiver pulses,
the swap, the sender pulses and the free turns. They use separate
link updates and opposite endpoint words. The result at rate r
after n turns has the form

$$
 p_+(r)=\left|\sum_{j=0}^n c_j e^{-ijr\pi/6}
       +b e^{-inr\pi(3+\sqrt5)/12}\right|^2 .
$$

The electrical settings, free generator, reset and analyser are
calibrations. The answers are held out. The two methods disagree
in probability by at most $x(2+x)$ where x is the sum of absolute
coefficient discrepancies, using the normalized amplitude bound.
The largest comparison on the four original panels was
$1.73\times 10^{-8}$ rounded upward. Both methods use floating
point. Agreement checks the chosen padding empirically. It gives
no formal bound on common numerical or calibration errors.

The [independent audit](audit.json) reads transfers directly,
propagates every home at five rates, checks all 12,128 active
draws through 67 and bounds the rate comparisons a second way.
Seeds serve only to audit the draws and the intervention.
The sign forecast needs the delivered settings and the stated
instrument. It never uses a draw, simulator hand or future
sign as input. A successful sign test constrains this detector
model. It does not establish a quantum continuum or exclude all
classical descriptions of the data.

### Scope of the decision

Conditional on the settings, the detector draws for distinct
selected answers are independent in the law. The reset is the
same for both signs and no answer influences the appointments
or settings. For any specified true rate in a panel the ratio
of the reference probability of the data to its probability
under that rate has expectation at most one. The same holds for
a specified rival phase or duration table. Thus a threshold of
3,200 has false exclusion probability at most $1/3200$ for that
true parameter. Excluding the whole composite family requires
exceeding the threshold even at its largest likelihood. The
four panels have eight common-rate screens, sixteen phase tests
and four duration comparisons. A union bound gives at most
$28/3200$ conditional on the models, numerical tolerances and
fixed comparisons. No independence between arms is required.

On each of 4,000 cells, centre the angular frequencies by a
common rotation. For $A_k=\sum_j |c_j||\omega_j|^k$ including
the doublet term, half the absolute second derivative of either
answer probability is at most $A_1^2+A_0A_2$. Add the absolute
midpoint derivative times the half width and the quadratic
remainder to every midpoint answer probability. For a total
duration trial divide frequencies by the actual number of
turns. Add $10^{-7}$ to rival probabilities, subtract it at
the reference and round log sums outward by $10^{-8}$. The
[phase bound](../ranging/contrast.py) uses the tangent of the
concave log likelihood in the sine and cosine coordinates.
A separate numerical envelope using frequency differences
puts the smallest excluded log advantage above 8.097. The
diagnostic count tails and cell centres are descriptive.

## 1 · 2b · Which source did the instruments see?

In [the first comparison](source.py) reverse the second cap.
For the initial gain vector f and the first three orthonormal
gradient modes G, the cost $\|fG\|^2/12$ changes from zero to
0.504823 on L2 and 0.502606 on L3. The full initial cost
$\|f\|^2/12$ stays fixed. Project the mean of both opening
meters on the unit direction of that band change. Subtract
the subsequent signed transfers from the records. The table
averages openings 2 through 68. Each reading has nominal
standard error $\sqrt{3/67}=0.212$ in one settlement.

| Projection | Level | Expected | Recorded |
|---|---|---|---|
| First band, pp and pm | L2 | 0 and 2.461 | 0.228 and 2.689 |
| First band, pp and pm | L3 | 0 and 2.456 | 0.122 and 2.578 |
| Full pp cut, blank and pp | L2 | 0 and 6.325 | −0.110 and 6.215 |
| Full pp cut, blank and pp | L3 | 0 and 8.944 | 0.263 and 9.207 |

The last two rows [remove both cuts](blank.py). The pp gain
is a gradient supported on 40 or 80 edges. It is orthogonal to
all later gains through 67. Ring circulation has zero projection
on a gradient. The increase in squared gradient norm divided
by 12 therefore remains 40/12 or 80/12 at every tested close.
The second projection needs no subtraction. Sorting offers
leaves their mean intact. Differences across arms cancel
matched noise in this laboratory comparison. A receiver in
one run has only its own noisy readings.

For the [gradient identity](../caps/README.md) write the change
in first gains as the edge differences of a vertex potential.
Both meters on an edge acquire the same shift. The pulses use
their difference. The link acquires a central phase proportional
to that edge difference and to the number of kicks. It commutes
with every block and sums to zero around each ring. Hence the
loop forces agree and the same electric difference persists
as long as subsequent gains agree. This is an induction in the
actual link rule. The recorded visits and later gains do agree
through 67. None of the selected hands crosses a changed edge.
Their full response polynomials are consequently invariant in
exact arithmetic under these conditions. At release the changed
priority can break the agreement, as [247 observes](ARRIVAL.md).

### What happened to the signs?

The charged arms share all selected answers. The source-off arms
differ from pp on 93 of 368 and 676 of 2,544 answers. The
[draw audit](audit_blank.json) explains all 769 changes with the
original pp probabilities. Removing the first repairs removes
80 or 160 reports, shifting the draw indices. Across the selected
answers, 170 and 1,237 draw indices are reused, respectively.
The independent Fourier reconstruction in [the audit](audit_blank.py)
checks the probability discrepancy to within $2.22\times10^{-8}$
over rate and common phase.

The L3 blank A count was 230 positive against 258.03 expected,
with a descriptive two-sided count tail of 0.033. Keep that
discrepancy visible. The paired detector probabilities and the
independent draw check provide no evidence that this count
difference reflects a change in clock rate. More general source
preparations, detectors crossing the cut and gravitational
interpretations with a different source remain open.
