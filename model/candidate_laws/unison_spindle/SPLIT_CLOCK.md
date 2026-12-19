# Can a clock acquire its entire turn after leaving home?

**On 1,455 charged crossings the measured signs challenge
that timing.** Give the clock arbitrary, even random, rotations
in transit and at the final read. In the comparison below
there is evidence for an earlier rotation. The size of the
in-flight turn remains unresolved. Pooling singles as well
loses the exclusion. No time in seconds or particle mass
follows. Spindle is the reference law. The final law has not been found.

[Hand reader](split_clock.py) · [Measured score](split_score.py)
· [Interval rank check](split_rank.py) · [Tests](test_split_clock.py)
· [Algebra](SplitClock.lean)

## 1 · What crosses?

Keep [the four 320-home Spindle settlements](CHARGED_FLIGHT.md#1--what-do-the-owners-receive).
On each sphere 0 and 319 compare the complete deliveries
after active repair. Count each sign once through write 52
or the earlier stop. Retain every hand that starts fresh at
preparation or reset, moves once in this write and carries
the same mark at the opening and the destination. A single
can move too. The other hand need not have the same age or
trajectory. This selection differs from the paired exchange
test. It uses no sign value.

| History | Vacancy | Double | Single |
|---|---:|---:|---:|
| L2-6093 | 178 | 139 | 262 |
| L2-7093 | 164 | 203 | 277 |
| L2-8093 | 110 | 296 | 299 |
| L2-9093 | 275 | 90 | 290 |

Use the [calibrated hand and detector](CLOCK.md).
Let U include all pulses from the opening through the
sending port. Let V carry the hand across the link and
apply the remaining pulses at the receiving home. The
proposed clock applies three rotations in order.

1. Angle A before U.
2. Angle B after the last sending pulse and before the link.
3. Angle C after the last receiving pulse and before the read.

A, B and C count low angles in radians. Each acts on
the perpendicular triplet plane. The doublet sees their
sum times $\rho=(3+\sqrt5)/2$. The placement is a specified
timing model. The [continuous chart test](COAST.md) can
put rotations between other pulses too.

## 2a · What the actual signs say

The ordinary forecast p uses $(\pi/6,0,0)$. For the
alternative with no opening rotation allow the low phases
z and w during the two later stages, and the total doublet
phase v, to vary **independently** over the unit circle.
The plus amplitude has the form

$$
a+bz+cw+dzw+ev .
$$

The coefficients come from the delivered settings. Permit
an arbitrary joint distribution of the three phases within
each booking and mark, common across its detector settings.
Allow a separate distribution for every such group. This
includes any number of hidden turns. Require independent
signs conditional on the settings with these marginal
probabilities. The test does not cover settings that select
a different distribution for each address.

### How to check every distribution

For each sign let q be a comparison probability in (0,1).
Choose q with the settings alone by approximating the
mixture with smallest expected log loss under p. For
outcome plus score $p/q$, otherwise $(1-p)/(1-q)$.
At true plus probability r the mean factor is
$1+g(r-q)$, with $g=(p-q)/(q(1-q))$.

An upper bound K on $\sum g(r-q)$ for the whole group
bounds the mean product by $\exp K$. Linearity permits
checking fixed triples of phases. The optimization that
chooses q can stop early. Its output only changes power.

1. Expand the weighted sum of squared amplitudes. Keep
   the constant and eight complex coefficients of
   $z,w,zw,w/z,v,v/z,v/w,v/(zw)$, taking real parts.
2. For fixed z and w maximize the v term by taking its
   absolute value. Start with 48 divisions of each other
   circle. On each square of half-width h add $h^2/2$
   times the sum of the two second derivative bounds to
   the largest corner value. For each harmonic a derivative
   bound is its absolute coefficient times the squared
   frequency. Apply linear interpolation successively at
   fixed v, then maximize each corner over v. This order
   also covers a vanishing coefficient of v.
3. Subdivide only squares whose bounds exceed a feasible
   value. Keep the final upper bounds, including any
   unfinished squares. Add $10^{-9}$ and $10^{-7}\sum|g|$
   for numerical error. This uses the same empirical
   allowance as the continuous clock test. The sign
   calculation is floating point.

Let S be the sum of recorded log factors less these caps.
At zero opening rotation the probability of reaching
$\log(1/\alpha)$ is at most $\alpha$ in a fixed test.

### A bound when the opening turn can vary as well

In the full expansion collect the complex coefficients of
$\sum gr$ **before** maximizing. Within each group let W
be the sum of their magnitudes over harmonics with nonzero
A frequency. Those frequencies are all $1$ or $-1$.
Keeping the doublet phase v fixed, changing A from zero
changes the sum by at most $W|1-e^{-iA}|$. Thus the same
score gives a lower bound

$$
\frac{\sum W\,\mathbb E|1-e^{-iA}|}{\sum W}
\ \ge\ \max\left(0,\frac{S-\log(1/\alpha)}{\sum W}\right)
$$

except on a tail of size $\alpha$. This bounds a weighted
mean chord. It is insensitive to whole turns and does not
estimate the phase of a particular crossing.

| External pooling | Signs | S | Sum of weights |
|---|---:|---:|---:|
| Vacancies | 727 | 1.925 | 12.300 |
| Doubles | 728 | 3.111 | 11.496 |
| Both charges | 1,455 | 5.037 | 23.796 |
| Singles | 1,128 | −2.720 | 15.473 |
| All | 2,583 | 2.317 | 39.269 |

For the charged comparison the 95% lower limit is above
0.085 and the 99% limit above 0.018. Dropping each history
in table order gives S about 2.945, 3.387, 3.817 and 4.962.
The first falls below $\log 20$. These are retrospective
sensitivity checks on reused histories. The bounds apply
to the specified test under its hypotheses. They give no
simultaneous guarantee across research choices. Different
scores for charges and singles do not establish that the
two clocks run at different rates.

## 2b · What exact probability agreement would force

Use the two triplet projections P onto the marked axis and
its perpendicular plane. Expanding each free turn into
$P_0+e^{-ix}P_1$ gives eight coefficients of the projected
triplet amplitude, one for each binary triple $(i,j,k)$,

$$
(P_k V P_j U P_i)_{00}/2 .
$$

There is one doublet coefficient from $(VU)_{33}/2$ with
the analyser phase. Squaring gives 13 distinct nonzero
triplet difference frequencies up to sign, and eight
doublet cross terms. Thus the plus probabilities are linear
in 42 real sine and cosine moments and a known constant.

For **each mark on each sphere** the first six active writes
already supply 42 independent rows. Choose the minor by
pivoted QR on the settings. Rebuild that minor independently
from the exact binary opening contrasts with 256-bit ball
arithmetic. The calculation follows each hand in forward
contact order, applies the [port formula](rank.py), and
uses the [link recurrence](../unison_loom/exchange_calibration.py)
on the Spindle inputs. All twelve determinant enclosures
exclude zero. The reader prints the selected writes and
destinations. An invertible minor does not make one sign
per setting a precise probability estimate.

Assume that all the exact conditional probabilities agree
with the ordinary hand on such a minor, with one common
joint distribution of nonnegative A, B and C. Restore the
specified doublet frequency ratio. All 42 moments then
equal the ordinary ones. In particular with $T=A+B+C$,
the two cosine deficits for $T-\pi/6$ and
$\rho(T-\pi/6)$ have mean zero. The
[two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
gives $T=\pi/6$ almost surely. The separate mean cosines
of B and C are one. Each must be a whole turn, and neither
can exceed T. Hence $B=C=0$ and $A=\pi/6$ almost surely.

This excludes a common positive in-flight duration at a
positive clock rate under **exact** agreement in this
three-stage placement. A different duration at each
setting, clocks that change during other operations and
the finite observed signs require separate tests.

## Replay

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.split_score"
python -B -m "$p.split_rank"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_split_clock.py
~~~
