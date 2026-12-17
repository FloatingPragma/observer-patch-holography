# Can any increasing recalibration restore a rest minimum?

**OW-14 · 2a.** On the [flat split](UNIFORM.md) a single question by
1557804352 lowers the conserved price on both N and P. It also lowers
**every nonconstant nondecreasing function** of that price on the tested
lines. Keep the reference fixed. Even shifting each line independently
by up to .098 radians per sweep before applying the function preserves
the conclusion under the numerical bounds below.

[Calculation](order.py) · [Receipt](order.json) · [Checks](test_order.py)

Use the same 252-layout lottery and first random delay as in
[the centre experiment](RECOIL.md), at a whole-sweep boundary.
The [World records](../baryons/GUIDE.md) locate the centre.
Local contacts and waits count the four layers. Copies, isolation
and the interventions are supplied on those v5 homes. Have the centre
flip the phase of positive charge, or skip the flip. Copying only
the positive bit and keeping both answers implements the equal
mixture of these trials. On separately stopped copies the second
random delay, electric cuts and supplied odd analyser estimate the
[conserved sweep price](SWEEP.md#what-survives). Other recalibrations
below are mathematical predictions, without a spectral detector.

| Flip minus skip | N | P |
|---|---:|---:|
| Price change in radians per sweep | −.344925 | −.306207 |
| Least gain below any nontrivial threshold, after allowances | >.000030 | >.000139 |

An unread bit gives half these differences. Any fixed same-arm
reference cancels from the change.

## Why all thresholds work

In the signed sector each sweep phase has a single line. Write $d_i$
for the conserved price there and $a_i$ for the change in line
probability on the flip. Sort by increasing candidate energy $h_i$.
If every proper nonempty prefix gains probability, then

$$
\Delta\langle h\rangle
= -\sum_{k=1}^{1259}(h_{k+1}-h_k)\sum_{i\le k}a_i < 0
$$

for any nonconstant increasing or stepwise recalibration. Only prefixes
at strict jumps matter. For a minimum gain $m$ the drop is at least
$m(h_{\max}-h_{\min})$.

The smallest computed **price** gaps are just .00000110 N and
.00000293 P. Allow every computed price to move by .1. In any true
lower set take the greatest **nominal** index included. Count that
line, count all lines more than .2 below it, and include only negative
changes among the intervening lines to get a lower bound. The last
nominal line forces the whole set because its gap exceeds .2 on each
arm. Testing every other index gives lower bounds .00023391 N and
.00034320 P before the population allowance. A four-line control
fails when two close prices exchange order.

## Error and physical scope

Use the [residual assumptions](UNIFORM.md#finite-bound-and-replay).
The computed line frame differs after phase alignment by at most
$\delta=.00002$ in Frobenius norm. A price has error below .0011
by $(2+\delta)\delta\,25$ plus $10^{-7}$ for arithmetic, leaving
room for the .098 shifts. For **any** subset the error in its
projector is at most $(2+\delta)\delta$ in operator norm.
The input at the first finite delay differs from the computed
diagonal approximation by less than .000121 in trace norm.
The difference between the flipped and original exact projectors
has norm at most one. Thus the error in any subset gain is below

$$
.000121+2(2+\delta)\delta(1+\delta)^4+10^{-6}<.000203
$$

using the computed input trace bound $(1+\delta)^4$ and the last
term for arithmetic. No extra delay error enters these conserved
predictions. The actual two-delay price readout has the separate
allowance in [RECOIL](RECOIL.md#finite-checks-and-interpretation).

In the original linear units one can bound an arbitrary conserved
correction too. The true flip drop differs from the table by less than
.0074 using $25(.000203)+2(.0011)$ and rounding. The total variation
between line distributions is below .12539 N and .10907 P by the same
subset bound. To make the flip cost nonnegative, a conserved correction
on the tested sector must therefore exceed **1.32 radians per sweep**
in operator norm even after subtracting its best constant. Its
contribution is bounded by twice this norm times total variation.

This excludes a minimum on this preparation for those calibrations.
A prepared excitation can shed internal energy. The test leaves the
work of controlling the phase, pure translational recoil, and the
[charged companion reference](../baryons/REACTION.md) open.

The receipt uses hundred-millionths except for counts. Replay from RER

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
python -B -W error -m "$p.order"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_order"
~~~
