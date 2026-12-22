# Which field cost does the probe pay?

**On Latch the probe supplies the central impulse under the radial
calibration.** A current round a closed route leaves an additional
field cost. Correcting the energy for the finite step reduces that
cost. It stays positive even when currents circulate in opposite
directions.

[Plan](LOOPS_PLAN.md) · [All 24 settlements](loops.json.gz) ·
[Delivered readings](loops.npz) · [Reader](loop_read.py) ·
[Four noise streams](loop_read.json) · [Proof](Flat.lean)

## 1 · Separate the impulse from the free motion

Use the [Loom action and energy conventions](../unison_loom/ACTION.md#work-and-stability).
Write $K$ for kinetic energy, $V$ for the loop potential, $B$ for
its gradient, $E$ for the electric reading and $h=1/3$.
The corrected energy is $K+V-T/2$, with $T=h\langle E,B\rangle$.

On opening 202612657 a single goes round a five- or nine-contact
circuit and returns to 0. In the idle arm it stays. The initial
entrance turns are all signed full turns. The initial link is
identity and $E=B=0$. For measured first gains $f$ the electric
reading after the write is $fY$ with
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$.
Both the initial and midpoint work conventions give
$\sum f^2/12$. This pays exactly the change in $K$.

## 2a · Read the additional cost

Use paired second-write loop readings with common noise and
subtract the idle arm, restoring its known identity traces.
There are twelve pentagons. On each, read the oriented integer
circulation $k$ from the triplet imaginary trace $3\sin(k/9)$.
The bound $|k|\le5$ selects the branch. Check the other three
channels and the circulation from the transfer words independently.

The central first drift gives three angles $k/9$ and two angles
$-k/6$. The measured real traces give $V$ and the imaginary
traces give its derivative along the drift, $T$. Per eigenphase
the correction leaves $6/25$ times

$$
g(\theta)=1-\cos\theta-\theta\sin(\theta)/2 .
$$

[Flat.total_pos](Flat.lean) proves strict positivity of the sum
whenever any circulation is nonzero on this domain. The phase
reduction and field price are inputs to the Lean result.

Reverse the raw common coordinate at every second comparison.
The mean of the two opening averages gives the first closing
central level. The mean of the two closes gives the second one.
The opposite residuals cancel. The field remains central through
these two writes because every face product and force is central.
These measured levels give $K$ and the signed residuals in the
[probe reading](../unison_clasp/Radial.lean). All four paired
noise streams reproduce these values to the displayed precision.

| Route | First probe loss | Additional $V$ | Additional $V-T/2$ | Second $\Delta K$ less impulse |
| --- | ---: | ---: | ---: | ---: |
| Idle | 0 | 0 | 0 | 0 |
| Short | 5/12 | 0.320980 | 0.012106 | −0.374072 |
| Long | 9/12 | 0.460824 | 0.005805 | −0.487805 |

## 2b · What the records exclude

Try $K+bV+cT$ with the same constants on all writes. The first
two moving routes require $bV+cT=0$ independently. Their two
rows $(V,T)$ have least singular value 0.006017. Even absolute
errors below 0.003 in each of the four entries leave the matrix
nonsingular, since the perturbation norm is below 0.006.
With exact first impulse balance this forces $b=c=0$.
Then the second kinetic change misses the impulse on both
routes. Holding the source fixed and varying every second
closing momentum by ±0.001 changes these discrepancies by
at most 0.000940 and 0.001327 respectively.

This excludes an exact universal price in that two-parameter
class at the stated calibrations. It leaves open another
field step, another energy functional or an additional source.
The perturbations are sensitivity tests on the named quantities.
The apparatus supplies matched noise and a calibrated ray.
The loop reading concerns a gauge connection. Identifying it
with gravitational curvature would require an independent
comparison of clocks and motion.
