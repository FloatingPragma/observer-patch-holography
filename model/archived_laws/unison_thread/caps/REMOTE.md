# Is the remote hand turning at the ordinary rate?

**The ordinary rate fits each arm.** Varying two measured pulse
angles rules out a hand that stopped or slowed by 20% in both
preparations, even allowing a different unknown relative phase
per arm, fixed across its settings. The comparison does not
resolve a rate shift between the preparations.

[Clock design](REMOTE_PLAN.md) · [Eight backgrounds](remote.json)
· [Release counts and bounds](rate.json) · [Two pulses](GRID_PLAN.md)
· [Frozen probabilities](grid.json) · [New results](sweep.json)
· [Draw audit](DRAWS.md) · [Replicate](REPLAY.md)

## 1 · Source and detector

The [two preparations](README.md) have the same charges after the
first write and different electrical readings. In the calibrated
three lowest modes their costs $e$ are zero in pp and 0.052849
in pm. In each preparation the hand starting at 3 stays single
through write 20 without a swap or reset. On 21 the double from
0 goes to 3. The hand from 3 enters 0 and is read there. Its
path misses the changed boundary. These facts follow from the
delivered slots, before and after loads and active read rule.
Every measurement is the actual sign at 0 on write 21. Receivers
0 and 79 agree at seal. They count once.

Vary the two-frequency rate by a single multiplier $r$ during
writes 2–21 alone. Write 1 retains its initial turn. The unit
is the ordinary $\pi/(6\log3)$ per origin write. This is a
comparison of detector predictions on the observed settings.
All runs use ordinary Thread. A phase setting, a free rate
and an elapsed optical time are distinct quantities here.

## 2a · Two experiments

* The [first test](probe.py) uses the eight held backgrounds
  per arm and 64 new hand streams per background, 1,024 whole
  repairs. Among the 16 binomial checks the smallest two-sided
  probability at the ordinary calibration is 0.01184.
* The [second test](grid.py) uses 1581001. Its two pulses were
  selected from the settings of the first test. We froze the
  new predictions before the first new trial. Hold the winner
  and mean of each opening pair fixed. At edge 66 on 2 and
  edge 64 on 20, take a fresh contrast magnitude in each of
  five [specified intervals](GRID_PLAN.md). These use the
  conditional distribution of a standard normal magnitude.
  Large angles are deliberately rare. The settings seen by
  3 are positive on the first edge and negative on the second.
  Each of the 25 pairs is used in each arm for 32 whole repairs.
  We verified all measured angles and the original contact words.
  Of 800 releases per arm, pp gives 147 positive and pm gives
  140, with 145.29 expected in each. The smallest two-sided
  probability among the 50 setting checks is 0.04296.

The [draw audit](DRAWS.md) reproduces all 270,272 active and
terminal answers across the two tests. Its retrospective check
finds unusually few matching active histories in the second
experiment. That shortage is already present when the tested
sign is omitted. We retain every trial. All statistical statements
assume independent hand draws conditional on the settings.

### Allowed rates

These are outer limits, rounded outwards. Each entry allows the
same rate across **all** settings in its arm. Zero rate means
no advance for the specified twenty turns. The two studies have
separate error budgets.

| Settings | Relative phase | pp | pm |
|---|---|---|---|
| Eight backgrounds | Calibrated | [0.3804, 0.4031], [0.6815, 0.7140], [0.9755, 1.0173] | [0.9848, 1.0193] |
| Eight backgrounds | Unknown | [0.2992, 1.1839] | [0.8124, 1.2261] |
| Two varied pulses | Calibrated | [0.9823, 1.0088] | [0.9840, 1.0103] |
| Two varied pulses | Unknown | [0.8380, 1.1405] | [0.8614, 1.1370] |

For the second experiment the difference $r_{\rm pm}-r_{\rm pp}$
lies within [−0.0247, 0.0279] with fixed calibration and
[−0.2791, 0.2989] with unknown phase. If we **supply** the
clock template $1/(1+\beta e)$ with $\beta\ge0$ and pp fixed at
one, the first experiment gives $\beta\le0.291$ or $\beta\le4.368$
respectively. The template fixes how cost and clock are related.
It supplies no gravitational coupling.

### Independent check using a phase that can fluctuate

The [mixed Fourier coefficient](MIXED.md) cancels a relative phase
common across the pulse settings. It also cancels an independent
phase drawn on each trial from a common distribution. Invert the
two five-point Fourier matrices at the actual angles. Use each
setting's measured positive fraction. The half widths below come
from coordinate-wise Hoeffding bounds at combined 0.01 over four
real coordinates, including a small arithmetic allowance. This
is a separate guarantee from the likelihood comparisons.

| Reading or prediction | Real | Imaginary |
|---|---:|---:|
| pp | −0.01678 ± 0.04573 | −0.02077 ± 0.04573 |
| pm | −0.00822 ± 0.04573 | −0.03292 ± 0.04573 |
| Rate 1 | −0.01043 | −0.01415 |
| Rate 0.8 | −0.02791 | −0.00023 |
| Stopped | −0.01840 | +0.03218 |

The stopped forecast misses both imaginary intervals. Both other
forecasts and zero coefficient remain inside. The stronger exclusion
of 0.8 in the full pattern relies on the fixed-phase model. A phase
chosen separately for each setting can invalidate both arguments.

## 2b · How the clock intervals were calculated

The [reader](remote.py) receives only the contact words, port
information, orders and two opening records. It checks the path
and independently evaluates the full native prediction before
returning the coefficients of

$$
 A_j=\sum_{k=0}^{20}c_{jk}e^{-ik\omega r}+z_j e^{i\phi},
 \qquad p_j=|A_j|^2,\qquad \omega=\pi/6 .
$$

Each triplet turn contributes either one power or none. The
doublet phase is $\phi=-20\omega(3+\sqrt5)r/2$ in the calibrated
test. The free test uses the entire circle for the total phase.
The largest difference between pp and pm coefficients in the
first test is $1.84\times10^{-14}$, as expected from the
[gradient calculation](README.md).

For each arm and model compare the fixed ordinary likelihood
with a rival at each specified rate and phase. Under that rival
the mean of their likelihood ratio is at most one. Thus an
observed ratio over 400 rejects that particular rival with
probability at most 1/400 when true. Inverting this test covers
the true parameter. Projecting over phase keeps every rate with
any surviving phase. A union bound gives at least 99% simultaneous
coverage for four comparisons within a study when their hypotheses
apply. No best looking rate is treated as fixed in advance.

The [interval calculation](rate.py) subtracts $10^{-7}$ from
each reference outcome probability and adds it to the rival's.
On a rate interval of half width $h$ use the central derivative
of the amplitude and the remainder bound
$\tfrac12 h^2\sum_k |c_{jk}|(k\omega)^2$.
Include the last term's derivatives for a calibrated phase. For
free phase add $|z_j|$ times the angular half width. These bound
the modulus change. Square the clipped end points for probability
bounds. The padded log likelihood is concave in each probability.
Its maximum is at the stationary point clipped to the interval.
Its minimum is at an end. Bound the best rival on each box and
certify retained rates with the phase at the box centre. Bisect
ambiguous boxes through depth 16 and retain unresolved boundaries.
Both inner witnesses and outer limits are recorded. Arithmetic
uses floating point with padding and independent checks.

The results apply to this calibrated hand with controlled
encounters. No single observer sees all the repeated histories.
There is no optical distance, common gravitational time or
inferred expansion in these data alone.
