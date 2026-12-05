# Forecast a fourth arrival from two local clocks

**Carrier spectroscopy is optional.** Use four unambiguous marks from
one independently qualified, freely comoving emitter. For each mark the
emitter retains its own emission event and the receiver retains the
matching reception event. Require prompt radial signal propagation,
proper elapsed time in a common calibrated unit, and equal emitter
gaps on this preparation. A shared clock zero is unnecessary.

## A finite timing implication

Take the effective spatially flat, constant-$H$ vacuum interpretation.
Let $s_i$ and $r_i$ be elapsed local clock readings from the first
emission and first reception respectively. They refer to distinct
local origins. On the effective chart, integrating the prompt null
path across the same comoving separation gives a constant difference
of the two unnormalized exponentials. After the independent clock
zeros are removed this gives

$$
y_i=m x_i+k,qquad x_i=e^{-H s_i},qquad y_i=e^{-H r_i},
$$

where $m>0$ and $k$ are common to the matched flight marks and cancel
from the ratio of differences. This uses a shared effective
description of the observations, not simultaneous hardware or a
universal scheduler. Freeze the emission period $e>0$ independently.
It follows that each difference in $y$ is $p=e^{-He}$ times the
previous one. Set $a=r_1-r_0$, $b=r_2-r_1$. The first three marks give

$$
e^{H(a-e)}-1=e^{-He}-e^{-Hb}.
$$

For $e<a<b$, this equation has exactly one positive root. Divide by
$H>0$ to compare $\int_0^{a-e}e^{Hx}\,dx$ with
$\int_e^b e^{-Hx}\,dx$. The left side strictly increases from $a-e$,
the right side strictly decreases from $b-e$, and the left side
eventually exceeds the right side. The restored affine slope
$(1-e^{-Ha})/(1-e^{-He})$ is greater than one on this branch. This
fits the sign of a positive comoving separation. If uncertainties
do not resolve $e<a<b$, this reader does not certify positive $H$.

Using only the first three tags and the independently fixed emission
setting, predict

$$
e^{-H r_3}=1-(1-e^{-Ha})(1+p+p^2).
$$

If that right side is nonpositive there is no finite fourth return
on the stated extension. When it is positive, the receiver tests the
predicted proper duration from its first reception to its fourth.
The exponential/difference algebra has a finite Lean check.
[Lean fit and held forecast](TagTimestamps.lean)

## Independent controls

In the analytic expanding control the physical unit is arbitrary,
the reference $H$ is 1 and the emitted period is $\log 2$. The
four normalized receiving coordinates are exactly $1,7/15,1/5,1/15$.
Round each elapsed time outwards and reserve a further bin. Using
only the first three common IDs and rational exponential enclosures,
the resolved rate is **0.999055–1.000672** in inverse clock units.
Those parameters predict the withheld duration **2.693546–2.722594**.
The independently supplied fourth duration is in **2.70804–2.70807**.
Adding a deliberate 0.1 delay to the fourth retained report makes it
fail. A constant reception period does not resolve positive drift.
[Exact bounded replay](tag_times.py) · [Durations and certificates](tag-times.json)

The theorem is conditional. A chirping emitter, a varying signal
hold, a curved trajectory in flat spacetime, and a changed clock duty
are observational alternatives if they have not been independently
excluded. Even a stable carrier does not identify free motion. This
timing rule does not use the OPH rate or the target capacity to
calibrate time or source cadence. It supplies an inferred effective
vacuum rate on an established branch. It does not turn a short
proper-time interval into a proof of a future horizon or enable
transfer from Level 1 to Level 202 by numerical extrapolation.
[Exact flat-source mimic and its additional detector](alternate/KINEMATIC_FOIL.md)

**A motion threshold from the same finite timestamps.** For an inertial
central receiver and a Minkowski source moving along one fixed outward
bearing, $dr/ds=\exp(\rho)$, where $\rho$ is the source's radial
rapidity. The mean value theorem places $\exp(\rho)=a/e$ in the first
source interval and $\exp(\rho)=b/e$ in the second. Those events are at
most $2e$ apart on the source clock. Any such flat impostor therefore
requires $\max |\text{source proper acceleration}|/c\ge \log(b/a)/(2e)$
on that window. The bounded control gives a conservative lower bound
of **0.0763** per reference duration unit. An independently calibrated
source accelerometer below that threshold would exclude this class
without resolving an instantaneous carrier derivative. If the bearing
changes, this radial bound does not apply.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon
python3 -B -O -W error -m "$pkg.tag_times" --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/emitting_beacon/TagTimestamps.lean)
```
