# One end holder can exclude a split at any release count

**OW-13 and OW-14 · 2a.** On the [same occupied guide](SPLIT_COST.md)
one terminal stock frequency tests separation throughout the undisturbed
motion. Even a preparation that gives the entire initial charge profile
can fail. At higher precision the same reading predicts a positive
neutral centre and negative neighbours. It uses no duration price.

[Replay](end_watch.py) · [Receipt](end_watch.json) · [Checks](test_end_watch.py)

## The terminal report

The [seven receiver records](../world/README.md) identify the
[homes and priorities](GUIDE.md) in v5 job `20261216-v5-r13952-02`.
Use fresh simulations on the [OW-14 calendar](../row_14/README.md).
Keep the balanced cuts, zero exterior, parked shortcut and faces, and
fixed stock at seat 9. The other nine exchange at A (6,2), B (7,1,5),
C (4,0), D (3), including all electric waits. The trials may use **any**
input on the [singlet layouts](../row_13/README.md) in the specified
arm. This support, isolation and repeatable preparation are supplied.

On each copy sum eight independent uniform draws from 0 through 4095.
After this many four-count sweeps, ask **1557806147** at seat 0 if it
has 5 on N or 4 on P, the other stock of the 4,5 pair from the one
held at seat 9. Count all attempts. The draw is independent of the
preparation. The longest wait is 131,040 continuing counts on the
holder's clock. This is a sufficient choice, selected in analysis.

| Arm | Held at 9 | Target yes rate | Any other sweep line | Any history with a split |
|---|---|---:|---:|---:|
| N | 4 | .06964196 | > .10487 | > .08215 |
| P | 5 | .06045266 | > .09771 | > .07374 |

The targets are the two specified profile lines. The last column
allows an input wholly split at **any one** earlier or later count,
or mixtures over such histories using the same uninterrupted calendar.
Here a split means that conditional on each charge layout, the six
positive colours are a mixture of products of two alternating triples.
Any of the ten partitions may be used. A threshold of .0715 separates
the targets and these alternatives at .001 absolute error. Without
random delay the [split reset](SPLIT_COST.md) matches the target's
end rates at counts 0, 1 and 2 on both arms.

## Why a finite reading bounds every age

Write $w$ for the weight outside the target sweep line. The target
projector commutes with the sweep. Carry it by the same prefix at
intermediate stops, so $w$ is constant. Write $p_-=.0696418$ on N
and $.0604524$ on P. The finite calibration below gives the delayed rate

$$
p \ \ge\ p_-+.034w-2\cdot10^{-6}\sqrt{w(1-w)} .
$$

At each of the four offsets let $x_l$ be the target amplitudes at
layout $l$. For determinant products $d$ put
$b_l=\max_d|\langle d,x_l\rangle|^2$.
For a split with layout probabilities $a_l$, each diagonal block of
the target expectation contributes at most $a_l b_l$. Positivity
bounds each cross term by the geometric mean of its two diagonal
contributions. Even with arbitrary coherence between layouts,

$$
1-w \le \left(\sum_l\sqrt{a_l b_l}\right)^2\le\sum_l b_l .
$$

The largest offset sum is below .632 N and .609 P. Substitution
gives the table. Within the singlet this even covers every mixture
of product colours across a nontrivial division of the six ranks.
Indeed a product invariant under common SU(3) rotations must have
each factor invariant up to a character. SU(3) has no nontrivial
characters. Its centre forces each group size to be divisible by
three, and the invariant on three fundamentals is the alternating
tensor. A convex decomposition supported in the singlet has each
term supported there. Coherent sums across partitions on the same
layout can escape the product assumption.

**A tighter held prediction.** If the delayed rate including its upper
error is at most $p_-+10^{-6}$, the inequality forces $w<.000031$.
The trace distance to the line is at most $\sqrt w$ at every count.
Every one-site charge mean is then within $4\sqrt w/3$ in units of
$e$ of its target, by the range of the stock readings. Each cut
changes at most once per sweep, so on a repeating line its entire
distribution is fixed at every count. The same holds for the stock
frequency at seat 0. The N centre **1557804352** must read above
$.001e$, and both immediate neighbours below $-.112e$ given their
target means below $-.1198e$. Allow $10^{-5}e$ numerical uncertainty
on the line values. This tighter test requires sub-millionth rate
control, including preparation, timing and statistical uncertainty.
No sampling precision is inferred from the simulation.

## Finite calibration and limits

Let $U$ be the sweep, $R$ the yes projector. In the exact phase basis
each matrix element of the delayed effect is multiplied by the eighth
power of a geometric average. For unit multipliers $z_i,z_j$ its
magnitude is at most
$\min(1,2/(4096|z_i-z_j|))^8$ off diagonal. Within the other 1,259
lines the diagonal minus the sum of absolute off-diagonal entries
on each row exceeds $p_-+.034$. The coupling vector to the target
has norm below $10^{-6}$. Cauchy gives the displayed rate bound,
including on mixtures. The chosen width works despite close pairs.

The [v5 identification](../row_13/embedding.py) checks the primary,
cuts and swaps. Only the numerical representation and target phase
settings transfer from the [earlier calibration](../../../reciprocal_seam_v4/openwave/row_15/nine_meter.md#numerical-scope).
Diagonalizing a Hermitian part merely proposes trial columns. For each
normalized column use its unit-phase residual plus $1.1\,10^{-10}$
as radius $r_i$. Reduce each computed chord by $10^{-12}$ and let
$d_i$ be the smallest incident chord. Require $r_i/d_i<.005$ or stop.
The disjoint disks each contain a true phase by normality and exhaust
the space. All other phases lie at least $.995d_i$ from the trial
centre, so up to phase the column error is bounded by
$\sqrt2 r_i/(.995d_i)$. Use $1.43 r_i/d_i+10^{-10}$, add both column
allowances to each absolute effect entry and subtract both radii
from the interphase chord. Allow another $10^{-9}$ for the row and
norm sums and $10^{-5}$ on the split overlap. These are numerical
error assumptions. The tests also reject unresolved trial phases.

The receipt gives the four offset arrays in billionths and the split
rate floor directly. No approximate line is iterated for an all-time
claim. The test excludes complete colour separation on this preparation.
It leaves open breakup in other channels, constituent identification,
the physical radius and any assignment of absolute rest masses.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.baryons
python -B -W error -m "$p.end_watch"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_end_watch"
~~~
