# Can two observers recover the same 3+1D geometry?

**Two clock comparisons in opposite directions rule out a flat
interpretation with the proposed field ruler.** They also admit
[two different curved interiors](INTERIOR.md) under static Einstein
assumptions. The two interiors predict different echoes. An observer
would need an independent range or clock comparison to choose between
them. These are conditional fits to one crossing. Neither describes all
the sphere's events.

[Plan](PLAN.md) · [Predictions](forecast.json) · [Measurements](read.json) ·
[Sealed receipts](crossing.json.gz) · [Active records](crossing.npz) ·
[Two-clock proof](TwoClocks.lean) · [Gravity test](CENTRE.md)

## 2a · How 8 and 18 read each other's hands

On the first active write of ordinary Latch L0 opening 202612743,
8 and 18 record the meeting of a double and a vacancy. They exchange
hands and both become single. All twenty homes receive the same
active history. The original tape has four active writes. The
[separate ruler](RULER.md) uses its first two sets of field closes.
The [analyser calculation](forecast.py) uses the opening offers, words
and visit order. The two share the preparation and the radial response
assumption. No second close or measured sign sets a phase.

At each origin call the axial and transverse triplet components
$A,B$ and the occupied doublet component $D$. Carry these three
orthonormal vectors through the free turn and the ordered port and
link rotations. Use the declared unit debit on the strict meeting.
The hand reaching 8 visits 18–8 then 8–17. The other visits 8–3,
8–18, 18–9 and 18–13. Each carries its phase from the origin. A
shortening of the free turn by fraction $s_i$ at destination $i$
changes the two components to

$$
 T_i=\sqrt{w}A_i+\sqrt{1-w}\,\exp(i\theta s_i)B_i,\qquad
 U_i=\exp(i\omega s_i)D_i ,
$$

with $w=0.2763932\ldots$, $\theta=\pi/6$ and
$\omega=\theta(3+\sqrt5)/2$. The joint signs of $TT,TU,UT,UU$ are
$+,+,+,-$ with common magnitude one half. Projecting onto
$(A+i\exp(-iz)B)/\sqrt2$ or its counterpart with $D$ in place of
$B$ gives these plus probabilities.

| Transition | Readout | Probability |
| --- | --- | --- |
| Triplet at 8 | Read 8 first | $1/4+\sqrt{w(1-w)}\sin(z+\theta s_8)/2$ |
| Triplet at 18 | At 8 require axial plus | $1/4+\sqrt{w(1-w)}\sin(z+\theta s_{18})/2$ |
| Doublet at 18 | At 8 require axial plus | $(1+w)/4+\sqrt{w}\sin(z+\omega s_{18})/2$ |
| Doublet at 8 | At 8 require the shifted plus and at 18 test $D$ | $1/2-\sqrt{w}\sin(z+\omega s_8)/(1+w)$ |

The [collector](experiment.py) runs the pinned Collider to settlement
for every midpoint. It checks the full journal under a second legal
order and compares the twenty deliveries. Each threshold uses 18
controlled bisections. These probe the supplied simulator sampler.
The experiment does not estimate a duration from a single binary sign.
The [reader](read.py) checks the opening through the first comparisons
and allows later records to change.

All twelve intervals at shifts 0 and ±0.01 radian include the full
free turn. All twelve exclude a one percent loss. Both native
analysers together give the three additional thresholds below. The
ordinary signs were known before the forecasts. The threshold values
were withheld.

| Reading | Prediction | Observed interval, rounded out |
| --- | ---: | ---: |
| 8 plus | 0.33844445 | 0.33844375 to 0.33844758 |
| 18 plus given 8 plus | 0.27880837 | 0.27880477 to 0.27880860 |
| 18 plus given 8 minus | 0.13817962 | 0.13817596 to 0.13817978 |

This gives 270 full settlements, 1,080 active writes and 5,400 verified
deliveries. Invert the first twelve intervals on $-1\le s_i\le1$,
widening each end by one full bin and $10^{-9}$ for arithmetic. In
units of one origin period $\pi/(6\log3)$ the durations are
0.99999324 to 1.00000864 at 8 and 0.99998707 to 1.00001727 at 18.
The interpretation places all free phase before the port turns.
The [placement test](../placement/README.md) on another opening
addresses only its own history.

## 2b · Where a physical clock would have to travel

Take fixed endpoints in one static metric with zero shift. Let $L$
bound each spatial path length from below and $N$ bound the lapse
from above. Use one common wall period, $c=1$, and arbitrary offsets.
For each timelike path integrate the two-vector of proper-time and
spatial-length increments. Its norm is bounded by $N$ times the
available coordinate time. The offsets cancel between the opposite
directions. The [finite implication](TwoClocks.lean) gives, for the
mean proper duration $d$,

$$
 d^2+L^2\le N^2 .
$$

The numerical lower bound on $d$ is 0.99999015. At unit lapse
$L$ could be at most 0.00444. With the [gauge ruler](RULER.md)
as the optical scale, a nonnegative spherical mass and point stations,
the chord alone is at least 1.451168. This already exceeds one wall
period without any hands. The phases raise the required peak lapse
to 1.76234 or greater. With the extra bound $(1-C)N^2\le1$ for the
actual peak, compactness $C$ must be at least 0.67802. The
[static comparison](INTERIOR.md) strengthens this under extra density
and pressure assumptions. A change of speed calibration, contact at
a shared boundary, a nonstatic geometry or a clock measuring only
writes would change the question.

## Reproduce

~~~sh
p=model.candidate_laws.unison_latch.crossing
python -m "$p.forecast"
python -m "$p.experiment" ../large-defect-collider
python -m "$p.ruler"
python -m "$p.read"
python -m "$p.interior"
python -m pytest model/candidate_laws/unison_latch/crossing
cd Lean
for f in TwoClocks Centre Volume
do
    lake env lean "../model/candidate_laws/unison_latch/crossing/$f.lean"
done
~~~
