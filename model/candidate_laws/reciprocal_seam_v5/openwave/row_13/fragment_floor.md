# An electric threshold against independent colour fragments

**OW-13 and OW-14 · 2a.** A single delayed electric mean, with two
colour balance checks, predicts three local tags at **every chosen
count**. It also predicts the shell signs and a second, independently
testable exchange price. No link needs to be opened. Unlike a
[specified separation channel](gap_channel.md), the independent
fragments here may divide the six positive ranks in any way.

[Calculation](fragment_floor.py) · [Receipt](fragment_floor.json) ·
[Checks](test_fragment_floor.py)

## What qualifies, and what to withhold

Use the [ten v5 World homes](../baryons/GUIDE.md) on 20261216-v5-r13952-02,
shot zero. The receipt gives the manifest digest and addresses. These
are simulated follow-ups on the [all-single primary](README.md).
Supply isolation, coherent prefix fields in thirds, zero exterior,
faces and shortcut withheld. Keep six positive singles on seats 0–8.
N adds 455 and parks 4 on seat 9, P adds 544 and parks 5. Their net
charges 0 and +1 follow from this inventory. Both tens are neutral.
Repeat A (6,2), B (7,1,5), C (4,0), D (3) by left seat on matched
holder counts, including waits. Use fresh copies with no interim marks.

* At a sweep boundary after the [independent delay](../row_14/UNIFORM.md#finite-bound-and-replay)
  of twelve summed uniform draws on 0…262143 sweeps, report
  $C=\sum_{j=0}^8\langle E_j^2\rangle/27$ including the parked cut.
  Separately require $W\le.0001$ including error, the sum of failure
  rates for two of each positive colour in the ordinary and supplied
  common Fourier bases of [the colour test](COLOUR_GUARD.md).
* Hold out $J$, π/2 times the sum of eight dressed odd frequencies
  on fresh trials just before each respective contact in a delayed
  sweep. This test requires the additional odd analyser. Both prices
  are in radians per sweep. Keep all misses.

| Arm | Accept C at most | Predicted J below | Independent fragments require C above | and J above |
|---|---:|---:|---:|---:|
| N | .8111 | 2.451 | .820 | 2.477 |
| P | .9930 | 2.028 | 1.009 | 2.127 |

Either price distinguishes these classes, as does any
nonzero nonnegative combination. The electric and exchange minima
coincide with the [parity-selected lines](../row_14/SELECTOR.md)
at (.80956, 2.34362) and (.99137, 1.97211). This new electric criterion
is a separate qualification. It does not require the parity intervention.

**2b.** The [seven receivers](../world/README.md) give radii
4,3,2,1,0,1,2,3,4 around 1557804352 in contact units. On independent
delayed copies sum the charges in each successive shell. The signs
must be **+ − − + +** on N and **+ + − + +** on P, with magnitudes
above .0038. The N rim here is positive. At any fixed count, even
without the delay, ask the three consecutive groups of three for
two positives each ($H$), with equal colour within each pair and
three distinct colours across groups ($T$). The predicted $T$ rate
exceeds **.047** per attempt. No proper lengths or tag trajectories
are assumed.

## Why this works for coherent inputs

Let $S$ denote the five signed colour dimensions at each of 252 weak
layouts. The [integer calculation](colour_guard.py) bounds the
weight outside $S$ by $r=W/(1-1/\sqrt3)<.00025$. It supplies the
projector $B$ onto the symmetric colour tensor on qualifying layouts,
with $STS=B/3$. Put $Z=B-H/2$. Even outside $S$, any product across
any nonempty division of the six colours has $\langle Z\rangle\le0$.
Allow a different division per layout or mixture component.

Use the [conserved comparisons](../row_14/SWEEP.md#what-survives)
of C and J, pinched on the sweep phases in $S$ and carried to each
offset. Each cut can change only once in a sweep, hence its mean
square on a phase line is the same at every offset. C thus equals
the sum of the four electric prices on that line. The test certifies
$F+\eta Z\ge cI$ on $S$ for each conserved price at all four offsets.

| Arm | C  $(c,\eta)$ | J  $(c,\eta)$ |
|---|---|---|
| N | (.822, .10) | (2.480, 1.10) |
| P | (1.011, .20) | (2.130, 1.25) |

For each price cap all lines at the 129th lowest value $m$. This
only lowers the operator. For the first 128 transported columns
$v_i$ put $Y_i=\sqrt{m-d_i}\,v_i$ using their prices $d_i$.
Then $G=(m-c)I+\eta Z$ is positive since $m-c>\eta/2$. The code
checks $I-Y^*G^{-1}Y\ge.0001I$ by Cholesky with Frobenius residual
below $10^{-9}$. Thus $G-YY^*\ge0$. This preserves interference
between lines in the fixed-count test.

Both price meters preserve $S$ and are positive outside it. With
the numerical and readout errors $e$ below, each reported price
satisfies $d+\eta\langle Z\rangle\ge c-(c+\eta/2)r-e$. This also
holds averaging a different putative split date for each component
of an input mixture, since the conserved means and $r$ stay fixed.
The table follows for independent fragments. Conversely acceptance
forces $\langle Z\rangle>.0815$ and $\langle B\rangle\ge2\langle Z\rangle$
at any count. The triangle inequality gives
$\sqrt{\Pr(T)}\ge\sqrt{\langle B\rangle/3}-\sqrt r$.

For the held means let $*$ minimize C and $u$ be the acceptance
ceiling. The available excess above the minimum is at most
$u+e_C-(1-r)C_*$. Multiply by the largest nonnegative slope
$(x_i-x_*)/(C_i-C_*)$ over all other lines to bound an increase
in $x$, using $J$ or a sign-reversed shell. Add measurement errors
and allow the outside weight its full range. The receipt gives
signed bounds towards zero and prices in hundred-millionths.

## Calibration, control and limit

Use the [residual assumptions](../row_14/UNIFORM.md#finite-bound-and-replay),
including distinct phase disks. The .000121 trace allowance covers
finite delay and two frame changes. In the exact frame replacing
the line prices by computed ones costs at most twice .00002 times
the meter norm, up to quadratic terms. Cap those values in that
frame. Replacing the transported low columns in the resulting
correction costs the same bound since the discounts are bounded
by the meter norm. This uses column errors after phase alignment.
No computed phase is iterated to late ages. With norms below 7
and 13, allow .0014 on C and .0021 on J
including .00001 arithmetic allowance and .00004 per normalized
$E_j^2/36$ or odd mean. Allow .00023 per site including .0001
readout error. These are required precisions. The matrix checks
are numerical under these assumptions.

On a fresh minimum-line preparation keep the whole reduced layout
density and replace the six colours by independent alternating
triples on ranks 135 and 246. Launch cut distributions agree and
both balance checks pass. Initial tag rates exceed .095.
This control saturates the product bound and gives delayed (C,J)
of (1.02473, 3.82921) N and (1.30893, 3.59042) P.

Within an arm the differences survive any common additive price.
Across arms the measured C orders P higher by over .178 and J orders
N higher by over .313. The registered sum orders N higher by over
.121. The [companion ambiguity](../baryons/REACTION.md) survives.
Neither a rest-mass ratio nor the physical cost of dissociation
follows. This excludes independent colour products on the intact
guide. Spatially separated fragments could remain entangled.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
python -B -W error -m "$p.fragment_floor"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_fragment_floor"
~~~
