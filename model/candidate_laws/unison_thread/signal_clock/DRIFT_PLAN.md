# Two station readings on one delivery

**1 · 2a · 2b.** The [32 active signs](station.json) leave the two
fixed alternatives unresolved. Try an explicit calibration of the
*relative* drift in the [four-station table](TETRA.md). On every
new sphere independently expose one holder at each of B and D.
Require agreement at their seals and at 0 and 1279. Keep every
preparation. Run both legal executions through full settlement.

## Settings before execution

Use L3 seeds 1763001 through 1763080. Cycle through $(q_B,q_D)$
in order $(-,-),(-,+),(+,-),(+,+)$. All loads start at one except
for two separated pairs. For each, place excess $q$ at the detector,
$-q$ at the reserve. Use the [same hold and release](STATION_PLAN.md)
at both triples. The arrows give reserve, middle and detector.

* B on 328 uses 1035 → 1033 → **1038**, sending on 191.
* D on 1914 uses 1206 → 1212 → **1215**, sending on 192.

On both detectors condition each incident opening magnitude through
its read on $|z|\le10^{-7}$, $z=(l-h)/\sqrt{12}$. Keep ordinary
averages. Use the same conditioning through 193 if the experiment
is still running. The reserve contrast magnitudes remain ordinary.
Choose no ordering by hand. Check both sides of every incident
comparison, the uninterrupted hand, cancellation and its active sign.
Release labels were chosen for contrast of the analytic detector
at a half-tick shift for either possible order. These are extremely
selective pulses, supplied in the preparation.

## A test of the relative drift

Use the registered reference interval $\pi/(6\log3)$ per write.
Assume the elapsed time rate also multiplies the free rotation
at a station. Test every common pair of offsets $b,d$ in total
turns **accumulated on local labels 18 through 188** with
$-1\le b\le0$, $0\le d\le 1$, $d-b=1$. Require ordinary rates
outside these labels. This is the family sharing the discrepancy
between the two stations without overshooting it. Permit arbitrary
positive changes of individual durations within this interval.
Assume the same total offsets on these preparations as in the
optical comparison. A history-dependent clock outside this class
remains an alternative. This calibration neither requires nor
establishes equal time of flight.

For each first active sign compare its exact ordinary probability
from the measured pulses with the entire family. In the absence of
pulses the calibrated response at elapsed label $u$ is

$$
p(u)=|w+(1-w)e^{-i\theta u}+c e^{-iR\theta u}|^2/4,
$$

where $R=(3+\sqrt5)/2$, $w=1/(1+R)$, $\theta=\pi/6$,
$c=1$ at 1038 and $-i$ at 1215. Bound the effect of **all**
pulses by the sum of their absolute angles on the actual path.
Enclose the unknown total with a derivative bound of 3 per tick
and a grid no coarser than $10^{-4}$. Pad computed probabilities
by $10^{-8}$. Use the product of independent sign likelihoods given
the non-hand records. Require a natural log ratio above $\log 1000$
against the largest allowed rival for a decisive result. Retain
each station, the pooled comparison and the two endpoint controls.
Report ordinary calibration and the best rival. Do not transfer
a result at common offsets to arbitrary new preparations or to
geometry without the clock and travel assumptions.
