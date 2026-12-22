# Does the entropy of a fair repair pay for the inferred area?

**2b · A specific mismatch.** Consider the conditional record
of one write with a fair terminal choice. For the proposed
first radial modes, the two choices have different inferred
area costs. On the pooled [meter checks](CAPACITY.md) the
difference is larger than the most the affected hands could
contribute to the entropy slope at the stated price. This
tests a specific assignment of records to a fixed-volume ball.
Spindle does not vary the fair weight or measure that ball's
volume.

[Design](FAIR_PLAN.md) · [Reader](fair.py) · [Scores](fair.json) ·
[Algebra](Diamond.lean) · [Meter-only comparison](CAPACITY.md)

## 1 · A fair bit in a reached write

At a write from 2 through the active stop, keep every edge
where the meeting is last at both homes and the two entering
loads sum to an odd number. These edges are disjoint.
The [repair](../../unison_loom/law.py) assigns the extra unit
to the low-address home exactly when its opening reading
exceeds the other reading. Reversing any subset of these
winners swaps the two final loads on each chosen edge.
It preserves all earlier contacts of this write and the
[stopping flag](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) because the flag
depends only on whether a vacancy and a double are present.
It can change later writes. The first write is omitted
because its differences also prepare the initial links.

Condition on the earlier history, all other current differences,
the absolute differences here and the relative winner signs.
The remaining label is the sign of the first selected difference
in edge order. Its two values exchange every selected winner.
The comparison difference cancels the incoming mean. For
the native independent Gaussian instrument the signs are
independent fair bits and independent of the opening averages.
Thus each nonempty set gives one conditional fair bit.
Do not condition this entropy statement on later events.
When conditioning on the entire settings sequence for a
meter error calculation, the winners are already known.
No test resamples them.

For $m$ chosen edges the conditional winner register before
revealing relative signs has $2^m$ equally probable words.
Each first sign leaves $2^{m-1}$ possibilities. After revealing
the relative signs each leaves one. This is a small exact
instance of the [OPH stock count](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2222).
Both counts give a saturated bound on their own alphabet.
Both give equal outside counts for the two branches. They
do not identify an outside count with a physical area or
count the full observer history.

## 2a · Is the bit visible in other readings?

Write $d_e=(x_e-y_e)/2$ on those edges for the two final
loads in address order, zero elsewhere. Write $f$ for the
actual low-end gain. The midpoint transfer is $f-d$.
Let $O,C$ be the opening average and closing on the edges
and $z=(2\,\mathrm{Im\,tr}_3-3\,\mathrm{Im\,tr}_2)/5$ on corners.
With the [oriented loop force](../../unison_loom/balance.py)
$B_c$ including $h$, read

$$
 R=C-O+zB_c^T-(f-d).
$$

The conditional mean is $d$ on the recorded branch and
$-d$ on its complement when using the original orientation.
The scalar $R\cdot d$ has variance
$6\|d\|^2+3(13/25)\|dB_c\|^2$. On the eight angular
columns $P_m$ the signal is $dP_m$ with diagonal variances
$6+3\alpha(hk)^2$. Compare the whitened observations to
their signed templates by least squares. Rotate the
whitened template by a right angle within successive
component pairs for a blank. The blank is basis dependent.
The signal projection is invariant under rotations within
an angular band.

For the previous 136 spheres there are 12,191 nonempty
encounters with 43,151 odd pairs. The first sign is positive
6,054 times. L2-788093 has 54 more encounters and is kept
separate. For six comparisons, two reference gains and
142 sets use $|z|>4.5311$ for the joint 1% check.

| Comparison | Pooled gain | Standard errors from zero | Individual detections among 137 |
|---|---:|---:|---:|
| Edge template | 0.958 | 39.45 | 19 |
| Eight angular components | 0.867 | 4.70 | 0 |
| Turned template | 0.018 | 0.10 | 0 |
| Paired closing and loop contrast below | 1.045 | 8.39 | 0 |

The [two receivers](README.md) of a single history can
test that history only. No individual angular claim follows
from pooling. At the stated threshold the unit response
survives on the signal templates. The blank is consistent
with zero. The records have been used in earlier tests.

For equal priors and Gaussian noise let $a$ be the length
of the whitened half difference. The mutual information
of the two angular bands in nats is

$$
 \log 2-\mathbb E_{Z\sim N(0,1)}
 \log(1+\exp(-2(a^2+aZ))).
$$

On the fitted unit-response instrument use $a^2$ equal
to the squared norm after whitening by the residual
variances above, or by 3 for the closing alone with
the preceding settings given. The mean predicted information
per encounter is 0.00120 or 0.00244 nat respectively. The
largest closing value is 0.02949 nat rounded up. These
are calculations on a calibrated channel, not information
estimates from repeated readings at a single setting.
With the winner recorded, its conditional entropy is already
zero. Summing these channel informations does not give the
entropy of the delivered journal.

## A conditional stationarity test

Consider reweighting the two branches to probabilities
$p,1-p$ with the same conditional apparatus. The entropy
of the retained label has zero slope at $p=1/2$.
The analogue reports have branch-independent noise entropy.
Even with the label discarded, a mixture of two translations
of the same Gaussian has entropy symmetric under $p\mapsto1-p$
by reflection about the midpoint. The same reflection of
the coherent means preserves the spectrum in a Gaussian
regulator. A register of earlier facts held fixed contributes
zero slope. Hand answers are addressed [separately](CAPACITY.md).
This calculation concerns the stated conditional preparation.
The physical law itself offers no bias knob.

If this reweighting were an admitted two-sided fixed-volume
variation, if the conditional entropy exhausted the inside
entropy and if the area were the mean of the branch areas,
the [stationarity equation](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
would require equal area costs for zero entropy slope and
nonzero area price. The [area calculation](AREA.md) assigns
cost $\pi J_s/\lambda$ per branch, where $s=1/3$ for ordinary
area and $s=1$ for corrected area. With the first profiles,

$$
 J_s(P,G)=\tfrac12\sum_j[W_j U_j^2+
 (q_j^2 W_j+s S_j-1)Q_j^2],\quad
 W_j=\int_0^1 w r^2 b_j^2\,dr,\quad S_j=b_j(1)^2 .
$$

This follows by integrating the gradient of the
[radial modes](../regular_ball/VOLUME.md). It applies
to the specified source and units at leading order.

## A direct identity for the change of reading

The two transfers differ by $2d$. The initial links,
incoming electric generators and current loop gradient
are unchanged. The difference of the outgoing generators
is $2dY$, with $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$
central in the two blocks. Thus the opposite choice would
translate the electric mean by $-2dP_m$ and rotate the
next corner traces by $e^{i\theta/3},e^{-i\theta/2}$
respectively, where $\theta=-2h\,d C_0$ and $C_0$ is the
raw signed edge to corner incidence. A [native step](../../unison_loom/connection.py)
checks this identity on the first eligible pair of cuts
per history. That calculation tests the algebra only.
The observed sign and all measured values come from
the actual branch.

For a first test through paired cut 24, let $x=(P,G)$,
$\Delta$ be its predicted difference from the opposite
branch and $A_s$ the matrix of $J_s=x^TA_s x$. The
[linear contrast](Diamond.lean) on the measured pair $y$
is $(2A_s\Delta)^T(y-\Delta/2)$. It is unbiased if the
predicted shift is exact. The paired electric mean uses
the closing and next opening average with variance 1.5.
The loop variance is $3\alpha$. Use the predicted cost
gap divided by the variance as the weight. On 3,075
eligible cuts in the earlier 136 histories the measured
gains are 0.996 and 0.993, respectively 55.02 and 56.28
standard errors from equal cost. Including the selected
sphere, 72 and 76 individual comparisons resolve the
respective gaps under this extra shift assumption.
The [stronger check](CAPACITY.md) removes that predicted
magnetic shift from the outcome. It gives wider limits.
