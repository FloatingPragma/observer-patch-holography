# Can a clock with irregular ticks resolve a moving charge?

**2a · Yes on a bank of matched copies.** H and Y can undo the
mixing of different flight lengths at a tick. The two clock
settings recover all 2,166 separate material frequencies each,
within sampling error. Breaking the pairing of the records
preserves each side alone and fails 4,257 of 4,332 comparisons.

On the 96-home velocity line the two parts of one extended
preparation respond almost equally to a weak phase gradient.
The difference is resolved. Changing the time window changes
the response still more. The [zero-gradient measurement](LIMIT.md)
finds differentials of 10.0145 and 9.9715 in the positive
branch. Reading a common, constant inverse mass from those
slopes fails on this preparation.

On [a single tree](simultaneous/README.md), the charge
continues moving during every clock reset. An independent
field scan recovers the motion without matching a list
to a pair of rounds.

[Plan](PLAN.md) · [Simulation](experiment.py) · [Reader](reader.py)
· [Comparison](audit.py) · [Checks](test_motion.py)

## Which records are matched?

1. Use [D and the H,Y oscillator](../TICKS.md#what-the-observers-do)
   at Level 202 World fork 204, job 20261216-v5-r13952-02,
   seed 2026120202, shot zero, manifest SHA-256
   e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
   Reset in the actual number of visits required by the two
   signs and two bits. Use either word 01 or 0001011.
2. On separate replicas use the [eighteen homes](../../passage/README.md#who-compares-which-records)
   starting at 1597151109 in the same Level 202 run, and the
   [96 homes](../../../common/settled/velocity/README.md)
   from 3584 to 1024 on Level 4, archive SHA-256
   bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593.
   The archives supply the openings. All subsequent launches
   and readings are simulations using the [Collider columns](../../dimer/columns.json).
3. Match each completed pair at D to one service of the first
   contact on the motion replica, comparing at the ends of
   complete lists. The matching is supplied. The motion copy
   runs without waits added for the clock apparatus. All of
   its own waits pay the electric price. The simulations join
   independent preparations by the index of the comparison.
   This compares two procedures across replicas. No signal
   passes between spheres. It gives no conversion between their
   proper times.
4. Stop at tick five within 20 pairs on the shorter path. On
   the longer path take tick 21 or 17 respectively within 80
   pairs. A missing tick gives no joint yes and stays in the
   denominator. Between .42% and 19.65% of trials miss. The
   reader gets the bank size, terminal counts, trial total and
   phase calibration. It receives no individual lengths, trigger
   settings, phase table, clock history or propagator.

Use the [localized and standing inputs](../../dimer/FINITE.md) of
the negative and the vacancy among neutral singles. For the
localized input use the first current with zero slope. Use the
two standing inputs of alternating contrast one throughout.
In each case retain the same amplitudes under the
[deposited fields and price removal](../../dimer/TREES.md#what-changes-in-the-experiment).
The latter changes the law. Each home can report whether it
carries negative charge and whether it is vacant.

To measure a position on $n$ seats draw a uniform threshold
in $1,\ldots,n-1$ on a fresh copy. Ask whether the reported
seat reaches that threshold. The yes rate is the mean seat
divided by $n-1$. Use either charge or vacancy. On the localized
input ask also if both have reached the far region within three
seats of each other. The region begins at seat 8 or 48. A seat
on Level 4 is a step on an enrolled geodesic. On the shorter
World guide it is a path index.

## A clock reading that cancels the unknown waiting law

In setting $j$ append a fixed extra service on vacant XZ to
**each pair**. In the simulation its length is the nearest
integer to $216\pi j/M$, $0\le j<M$, in shuffled order,
for bank size $M$. The corresponding electric factor $z_j$
is measured separately. Let $w_t$ be the expected product
of the original HY phase factors times the indicator that
the required tick occurs at pair $t$. This includes the
cost of outcome-dependent resets. No renewal law enters
the inverse. We only need $\sum_t|w_t|\le1$ and the same
weights when changing the extra service.

Write $p_t$ for a material probability at list $t$. The
clock and material records must be independent conditional
on the matched list. The immediate two-pulse measurement
at Y has offset $a$ and complex amplitude $c$. On four
fresh banks take $i=0,1,2,3$ terminal delays of 170 vacant
visits each, of measured factor $x=\exp(-i\delta)$. The
joint frequency of a completed tick, charge at Y and the
material answer has the form

$$
 r_i=a\Pr(\text{completed and material yes})
 +\Re\left[c x^i\sum_{t=1}^M z_j^t w_t p_t\right].
$$

Set $D=r_0-r_2$ and $H=r_1-r_3$. The complex combination
$D+i(H-D\cos\delta)/\sin\delta$ gives the sum times
$C=c(1-x^2)$. The reference scan omits the material
question, replacing $p_t$ by one. Invert the matrix
$V_{jt}=z_j^t$ on each scan. At distinct nonzero nodes its
determinant is the product of those nodes times a Vandermonde
determinant. The two coefficients at $t$ are $Cw_t p_t$ and
$Cw_t$. Take their ratio only when the second magnitude has
a positive lower bound. Conjugating every phase leaves
the inferred probabilities unchanged.

Changing the order of the clock resets or the time taken
by individual answers can alter both coefficients. This
cancellation works for an arbitrary common distribution
on the bank. A change to the material triggered by the
choice of phase, or a dependence on the clock history at
fixed list, would break the factorization. The fixed-list
tests challenge just that prediction.

## What moved?

Use least-squares slopes of the two inferred mean seats
against list index, from 5 through 11 and 30 through 60.
The localized launch gives the following readings. The
first two columns are seats per list with simultaneous
errors below .0002 including rounding. The last is the
probability of a close joint arrival at the last list
with error below .0001.

| Guide and link setting | Negative | Vacancy | Together |
|---|---:|---:|---:|
| Level 202 alternating | .80063 | .86029 | .6639 |
| Level 202 deposited | .11230 | 1.03883 | .0060 |
| Level 202 price removed | .79383 | .87609 | .6631 |
| Level 4 alternating | .78292 | .79187 | .7783 |
| Level 4 deposited | −.06841 | 1.06633 | .0000 |
| Level 4 price removed | .88649 | .89447 | .8484 |

At each setting compare two positions on the localized input
and its joint arrival, plus both positions on each of the
eight shifted standing inputs. This gives 57 frequencies
per list over the three fields. Both clock reconstructions
agree on all 38 lists. The two clocks share the separate
fixed-list validation bank. The arrival readings at both ends
of each window also agree with the [earlier records](../../dimer/branches.json).
In the unpaired control, on completion replace the material
event by an independent one drawn from the completed bank.
Each arm keeps its frequencies, but the ratio now gives a
constant answer across dates.

## Calibration and finite precision

Use the [four immediate stops](../TICKS.md#recovering-a-phase-without-the-service-key)
to estimate the terminal cosine. Choose the convention of
positive sine. The complex differences above relative to the
immediate measurement give the phase of each extra service
and of the terminal delay. Repeat each on its own copies
with 8,192 repetitions before the terminal measurement.
The coarse measurement fixes the winding. Rotate by the
negative of its central angle times 8,192 and require the
coarse residual to lie strictly between $-\pi$ and $\pi$.
Check agreement of the two residuals. Divide the fine
residual by 8,192 and add back the central angle.
The reader uses 96-bit balls. At the same reference
frequencies with allowances for only $2^{24}$ trials,
the winding is unresolved.

All terminal questions including the [derivative](LIMIT.md)
use $N=2^{51}$ grouped simulated copies each. This precision
is expensive in individual shots. Use at most 120,000
frequencies with simultaneous allowance

$$
 e=\sqrt{\log(2\cdot120000/.005)/(2N)}+5\,10^{-9}.
$$

The first term uses Hoeffding and a union bound. The second
includes rounding the material probabilities before combining
records, then rounding the individual sampler inputs, each to
nine decimals. Sampling coverage concerns the simulated
probabilities. The [independent entry checks](../../dimer/ceiling.py)
compare every nonzero release entry with the analytic whole
matching within $10^{-12}$. At most four entries per row and
column give an operator difference below $4.1\,10^{-12}$
per step. Over at most 400 steps the probability difference
from these entries alone is below $3.3\,10^{-9}$. The clock
weights are separately checked against a return series.
The twelve earlier arrival questions use .0008 at $2^{24}$
copies. Their additional sampling budget is below .005.
Joint sampling coverage is at least 99%.

For measured cosine $b$ with error $d$, $|b|+d<.1$,
the complex difference errors are at most $2e$ on the
real part and $[2e(1+|b|)+2d]/.99$ on the imaginary part.
This uses unit bounds on the exact real and imaginary signals.
Take their Euclidean combination. Add $M u(1+u)^{M-1}$
for maximum node error $u$, since the exact coefficient
one-norm is at most one. Multiply by the largest absolute row
sum of the numerical inverse, below three, add its maximum
row residual against the identity and allow $10^{-9}$ for
floating products of length at most 80. Call the result $b_*$.

For estimates $s,r$ of the material and reference coefficients,
use $P=\min(1,(|s|+b_*)/(|r|-b_*))$ when $|r|>b_*$.
Then $|s/r-p_t|\le (1+P)b_*/|r|$. Test the imaginary
part and physical range against this bound. Propagate
the radii with absolute slope weights.

**2b · Scope.** This reads the finite history of a prepared
material distribution on the matched contact clock. It
does not determine the path on an individual copy, the
proper time of an inhabitant or a particle rest energy.

With the [same environment](../../dimer/README.md#reproduce) run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.source_time.motion
python -m "$m.experiment"
python -m "$m.audit"
python -m "$m.limit"
python -m pytest -q --noconftest -o consider_namespace_packages=true --pyargs "$m"
```
