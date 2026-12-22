# What one home can predict before receiving the survey

**Home 0 predicts part of its own next four writes.** It needs
only the four preceding closing readings and the intervening
transfers on its three edges. On a new complete settlement
the fixed rule beats a zero forecast on both instruments. It
also works when every local contact over the four target
writes is between two unit loads.

[Fixed comparison](BEFORE_PLAN.md) · [Execution](before.py)
· [Manifest](before_l3/manifest.json) · [Receipts](before_l3/receipts.json)
· [Forecast scores](before.json) · [Independent check](audit_home.py)

## 1 · Which observer has which information?

Use ordinary Shuttle on the first nonempty neutral L3 opening
from 1020001. Seed 1020040 gives 188 pairs among 1,280 homes.
No pulse or selection on contact order, outcomes or length.
The [runner](../run.py) uses the Collider on every active
write and checks a second legal execution through all records.
After 188 strict repairs and 4,128 active writes all homes are
at one. Home 0 seals at 4,176 and home 1279 at 4,172.

Each [active journal entry](../../unison/versions.py) commits
the local contact words, order, openings, closings, three
corner reports and hand result. One write advances home 0's
own reference by $\pi/(6\log 3)$. No synchronization is needed.
The [reader](home.py) copies out only home 0's active columns
from its [packet](../../unison/observer.py). The seed, other
homes' reports, final commitment and duration never enter the
forecast. Duration determines which targets can be checked.

The rule and calculation were fixed before the new execution.
Predictions were scored on replay. They were available from
the indicated prefixes. The simulation did not send predictions
to the observer or use them to change repair. At its own seal,
1279 independently checks the same records against the other
parties' reports. This checks the delivery and arithmetic.
It adds no independent measurements.

## 2a · A four-write forecast

For a start $t$ let $c_j$ be the three closing readings
and $f_j$ the signed gains from the three comparisons at
home 0. Sort these using that home's partner labels.
Take

$$
 M_n(t)=\frac1n\sum_{j=t-n}^{t-1}
 \left(c_j+\sum_{s=j+1}^{t-1} f_s\right),\qquad
 w_t=-M_4(t),\qquad p_t=w_t/64 .
$$

The factor $1/64$ is a forecast choice. It has no independent
interpretation as a physical coupling. Compare with predicting
zero for the cumulative impulse during writes $t$ through $t+3$.
The first prediction at 65 uses closings 61–64. The last at
4,124 uses closings 4,120–4,123. Use every overlapping start.

* **Magnetic estimate.** From the three local corners combine
  the imaginary channels with weights $2/5,-3/5$. Sum the
  resulting $-Bz$ over the four target writes. The local meter
  convention fixes $B$. Each ring begins at home 0 and goes
  first to the lower numbered of its two neighbours. Its
  two incident edges have opposite signs and magnitudes
  $2/m$ with local ring lengths 5, 6 and 6.
* **Electric estimate.** Take the difference of opening means
  $Y_{t+4}-Y_t$ and subtract the signed gains over the same
  four writes. Those later gains are used only in scoring.
  This test makes no prediction of the transfers themselves.

The quiet subset requires both endpoints of each of the twelve
local comparisons to remain at one. The observer can check that
condition after the target writes. It says nothing about what
the neighbours did at other contacts. On this subset no transfer
subtraction is needed. The electric prediction is directly for
a change between the observer's own opening readings.

| L3-1020040 | Starts | Magnetic gain | Electric gain |
|---|---:|---:|---:|
| All | 4,060 | 68.19 ± 30.26 | 52.42 ± 24.36 |
| Quiet | 3,627 | 58.09 ± 28.81 | 44.99 ± 23.16 |

Gains are reductions in total squared error relative to zero,
with simultaneous detector half-widths. The four gains are
positive even at their lower limits. On the full comparison
they amount to 0.35% and 0.072% of the two meters' expected
summed noise respectively. A small predictable component
can be resolved over a long record. No individual four-write
outcome is predicted precisely.

### Uncertainty with shared readings

Use the same [instrument calibration](../cycles/METHOD.md)
as for the shared survey. Condition on the ideal evolution,
opening differences and steering errors. This fixes all
weights, stopping and quiet membership. Set ineligible weights
to zero, including outside the test range. For horizon $h$
let $v_j=\sum_{t\le j<t+h}w_t$ and $b_j=w_{j-h}-w_j$.
For either measured impulse $o_t$ take
$C=\sum_t w_t^\top o_t$ and $W=\sum_t\|w_t\|^2$.
The respective variances of $C$ are

$$
 V_M=(39/25)\sum_j\|B^\top v_j\|^2,\qquad
 V_E=3\sum_j\|b_j\|^2 .
$$

With coefficient $a=1/64$ the gain is $2aC-a^2 W$ with
half-width $2|a|z\sqrt V$. Use $z=3.023342$ for a joint
allowance of 0.01 across four two-sided comparisons.
For scale the expected raw noise totals for $N$ four-write
windows are $4N(39/25)8(1/25+2/36)$ and $18N$. Overlap
affects the uncertainty of the sum. These are conditional
detector intervals on one realized history. The quiet and
full windows overlap and are never added.

## What the three earlier surveys established

The [earlier plan](HOME_PLAN.md) and [all 96 contrasts](home.json)
cover four durations, both subsets and both raw and centred
weights. The latter use $w=M_{64}-M_4$ to cancel any constant
offset on each closing meter. Use $z=3.880676$ across those
96 tests. Each cell gives the upper endpoint for positive
coefficients beating zero on **both** instruments, rounded
down to five decimals. The open interval runs from zero to
$\min_M 2(C_M-z\sqrt{V_M})/W$, taking the minimum over the
two meters. An empty interval gives no preference. No negative
coefficient beats zero on both meters. The forecast used
$0.015625$ throughout.

| Start | Writes ahead | Raw | Raw quiet | Centred | Centred quiet |
|---|---:|---:|---:|---:|---:|
| 717002 | 1 | 0.02968 | 0.03162 | 0.02323 | 0.02773 |
| 717002 | 4 | 0.08898 | 0.08989 | 0.08969 | 0.09053 |
| 919006 | 1 | 0.01099 | 0.01679 | 0.00769 | 0.01203 |
| 919006 | 4 | 0.04992 | 0.05695 | 0.06580 | 0.07147 |

All intervals are empty on 818010 and for 16 and 64 writes
on every earlier history. On 919006 only the quiet raw
one-write interval contains the fixed coefficient among
the one-write tests. On the reserved 1020040 the four-write
raw endpoints are 0.12759 and 0.11154, full and quiet.
The earlier results motivated the reserved choice of horizon.

## 2b · Which physical inference follows?

On the new quiet windows the electric contrast is 1,553.36
with standard error 245.14. The per-edge coefficients of
the openings sum to zero. Fixed electric offsets cancel. The
[finite flux inequality](FOCUS.md) with the new error allowance
gives a lower bound of 32.93 on the summed squared ideal
readings at these sampled openings. If the flux unit $e$,
Maxwell energy inequality and six-direction optical relation
hold on the same apertures, [the checked implication](Focus.lean)
gives $\sum_i a_iF_i/(\kappa e^2)>21.95$ on the coverage event.
The corresponding four-write raw quiet bounds on that ratio
on 717002, 818010 and 919006 are 83.58, zero and 3.11.
The sum counts each relevant opening once. Its factors are
defined in [the aperture comparison](FOCUS.md). Physical
areas, units, stress identification and optical coupling
remain open.

[Two local directions](AXES.md) can be distinguished in the
new full record. A surface with memory can give both directions.
Depth still requires an independent range prediction. The
test establishes neither a particle trajectory from home 0's
packet alone nor the focusing of an observed light ray.

[Replay](../REPLAY.md#replay-the-single-home-comparison)
