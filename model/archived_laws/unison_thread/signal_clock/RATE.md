# Could the shared hand readings resolve one tick of drift?

**2a · Observer measurements and 2b · Shared comparisons.** On the
ordinary L3-1663001 sphere, even the best decision from **all shared
signs** has success probability at most **62.834%** under the two
equally likely hypotheses below. This is a retrospective sensitivity
bound conditional on the delivered settings. An individual sequence
of signs can favour either choice more strongly.

## The clock comparison

In the [four-station calculation](TETRA.md#what-the-clocks-permit),
one exact reciprocal fit gives station B at seam 328 a time increment
of $170/171$ from label 17 to 188. The accumulated difference from
unit increments is one tick. Could homes 0 and 1279 check a rate
change of this size from their common history?

Take one explicit calibration hypothesis. Assign B's rate to the
[free hand turn](../../unison_spindle/law.py) at **both** incident
homes 1033 and 1038. Compare the ordinary turn against $170/171$
times that turn at the start of each write **18 through 188 inclusive**.
Every other turn, including those after 188, is the same. A local
active write advances the reference by $\pi/(6\log 3)$. The link
between a fitted travel clock and the measured hand is an assumption.
The directed timing table comes from matched experiments. Here only
the ordinary settlement supplies readings.

Condition on the same preparation, pulse contrasts, contact order,
transfer words, link transports, read locations and analysers in
both models. These settings are independent of the random sign draws
under [Thread](../law.py). The signs remain random here. The
archive hashes authenticate the observed record and play no role in
conditioning the sign laws. Pulses and links can differ between
contacts. The calculation requires that they agree between hypotheses.
Allowing the rate to change those settings would pose another test.

## Which turns reach a reading?

The [common packet](../clock_past/fresh/view/source.json) contains
443 active writes and 20,632 sharp signs. Homes 0 and 1279 seal on
their respective labels 491 and 487. [Trace each turn](rate.py)
through the [recorded slots](lineage.py). An odd split changing the
load exchanges the two hands once. A changed home ending on a single
reads the arriving hand and resets it to the same preparation for
either sign. A turn can affect that write's own read. Its influence
ends at the first such read, wherever the hand travelled.

Group the turns by that read. For instance, the read at home 697 on
239 collects three turns from 1033 and four from 1038. The largest
group has 51 turns. Four hands survive without an active read, carrying
2, 1, 6 and 8 turns at homes 43, 55, 258 and 1125. Their later seal
readings are private to those owners. The last row gives a hypothetical
comparison including those readings.

| Signs available | Affected reads | Turns | Sum of squared group sizes | Success ceiling |
|---|---:|---:|---:|---:|
| Active signs made at B's two homes | 9 | 74 | 1,668 | 58.142% |
| All shared active signs | 38 | 325 | 7,605 | 66.986% |
| Shared signs plus private seal signs | 42 | 342 | 7,710 | 67.096% |

These [bounds](rate.json) allow arbitrary common pulses. The rows
overlap. Repeated copies of one sign count once.

## Why these ceilings hold

The free generator has eigenvalues $0,1,\rho$ with
$\rho=(3+\sqrt5)/2$. The difference of the two turns spans an arc
of width $2d$, where $d=\pi\rho/(6\cdot2\cdot171)$. After centering
the arc, each relative eigenvalue has real part at least $\cos d$ on the unit
circle. The overlap on any common normalized input is a convex
combination of those phases, up to a global phase.

The ray angle $\arccos|\langle u,v\rangle|$ is invariant under
common unitaries and obeys the triangle inequality. Replace one turn
at a time within a group of size $k$. Its two final hands therefore
have overlap magnitude at least $\cos(kd)$, since $51d<\pi/2$.
For either binary analyser the sum of square roots of the paired
outcome probabilities dominates this overlap by Cauchy–Schwarz
on the two projections. Conditional on the settings, the
[independent draws and resets](../../unison_weave/law.py) give a
product of sign probabilities. Hence for the joint sign laws $P,Q$,

$$
 F=\sum_x \sqrt{P(x)Q(x)} \ \ge\ \prod_j \cos(k_jd),
 \qquad
 \operatorname{TV}(P,Q)\le\sqrt{1-F^2}.
$$

The second bound follows by factoring $P-Q$ into the sum and
difference of square roots and applying Cauchy–Schwarz. With equal
priors, choosing the more likely hypothesis at each outcome succeeds
with probability $(1+\operatorname{TV})/2$.

## Refinement from the recorded pulses

[Five incident seams](rate_openings.npz) 325, 326, 328, 1376 and 1717
supply both opening readings through write 188. On 35 of 38 shared
groups, covering 316 affected turns, the previous reset was at B
and the hand stayed there until its last affected free turn.
[Reconstruct both hands](pulse_rate.py) from that reset using the
ordered local pulses of angle $\pm(\mathrm{lo}-\mathrm{hi})/\sqrt{12}$
with positive orientation at the lower home. Stop immediately after
the last affected free turn. All subsequent operations up to the read
preserve the overlap, even if the hand moves that same write.

Keep the cosine bound for homes 1030 on 30, 697 on 239 and 670 on
379. For each recovered group use the stronger certified lower bound.
[384-bit interval arithmetic](pulse_rate.json) with the ideal port
generators and stored binary openings gives $F\ge0.9664984166$ and
$\operatorname{TV}\le0.2566725748$. The joint calculation uses the
intervals before rounding the reported group values. The guarantee
assumes the calibrated instrument on these inputs.

The [paired L1 experiment](../source_release/PAIRED.md) separately
tests how changing the pulse order can bias a stationary hand sign
at home 12. Its [rate comparison](../source_release/paired.json)
varies the third turn to $172/171$ on different preparations. It
supplies no calibration of B's clock. The L3 bound gives no measured
drift, physical range or gravitational redshift.

## Replay

From the repository root use the pinned environment with python-flint.
The [tests](test_rate.py) pass all exposure counters forward together
and check pulse overlaps independently with the native port matrices.

~~~sh
p=model.candidate_laws.unison_thread.signal_clock
d=model/candidate_laws/unison_thread/signal_clock
.venv/bin/python -m "$p.rate"
.venv/bin/python -m "$p.pulse_rate"
.venv/bin/python -m pytest -q "$d/test_rate.py"
~~~

For a full replay use the pinned sibling Collider checkout. The first
command after creating the directory settles the original sphere and
checks the other legal order. The readers verify both deliveries and
extract the five pairs again. For an existing full archive use its
parent directory containing L3-1663001 in place of the generated base.

~~~sh
w=$(mktemp -d)
.venv/bin/python -m model.candidate_laws.unison_thread.clock_past.fresh.run ../large-defect-collider "$w/base"
.venv/bin/python -m "$p.rate" "$w/base"
.venv/bin/python -m "$p.pulse_rate" "$w/base" "$w/openings.npz"
cmp "$w/openings.npz" "$d/rate_openings.npz"
~~~
