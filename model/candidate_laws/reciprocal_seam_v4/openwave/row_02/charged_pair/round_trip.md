# Would a different sphere or time unit fix this weighing?

**One rescaling cannot reconcile the two readings on Level 4.**
At 1950 the charge responds to a push and carries a signal to
4137. A choice there changes the later reading at 1950. If one
translation ruler and one limiting speed describe this exchange
and the slow recoil, the rest phase per count must exceed .6400.
The magnitude of the held shift is smaller by a factor above
5,212 on the first setting and 579 on the second. This test needs
no assignment of metres, seconds, light speed or keV.

[Flight](round_trip.py) · [Probabilities](round_trip.json) ·
[Tests including the three levels](test_round_trip.py) ·
[Collider comparison](gap.mjs) · [Replay](README.md#replay)

## 2a · Two local choices and one elapsed time

Use the [localized lower launch](send_line.md) on the Level 4
guide, release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The supplied stimulation and readout follow the six visits,
integer waits and final random delay. Keep the four strict
preparation reports, all reciprocal writes and the prices of all
fifteen links on every count. The other lower stays home.
Use fresh simulated copies. There is one lower on the receiving arm.

At each address count continuing records from the matched start.
The two visit groups A and B are the within-cell and between-cell
contacts from the [recoil comparison](source_push.md). Only the
receiving arm moves. Choose n from 1, 2, 3 before each trial.

1. At the start of one parked wait, 1950 chooses −i or +i on
   its lower. The other holders receive no setting message.
2. Run n sweeps AB. At this boundary the selected receiver
   independently chooses to record whether it has the lower or
   to leave the alternatives coherent. This terminal question
   and its setting are a single local operation. Both answers
   are retained. The next interval is a parked wait either way.
3. Release again from the resulting preparation for n sweeps AB
   and one A. At 1950 record whether the lower is home. Compare
   the records later. No trial is selected by a receiver outcome.

The setting operations at the named boundaries, equal continuing
rates and absence of a controller message are supplied. The meter
is inserted **between** releases. A local unread record on copies
with incident density matrix ρ replaces it by PρP + (1−P)ρ(1−P),
where P tests the lower there. The Collider replay sums the two
outcome probabilities separately over all delays.

On f = −1 the first two rates below are at the remote receiver.
The last two are at 1950 for the −i choice.

| Receiver | Counts at 1950 | Remote −i | Remote +i | Home without record | Home with record |
|---|---:|---:|---:|---:|---:|
| 4129 | 7 | .499669 | .000297 | .119150 | .376366 |
| 4130 | 11 | .124900 | .000074 | .084293 | .068019 |
| 4137 | 15 | .031221 | .000019 | .046880 | .052603 |

For every distance and all four settings, the first difference
exceeds .030 and the absolute second difference exceeds .004.
These are differences of unconditional probabilities within each
setting. As in the [two-message test](../../row_27/material_clock.md),
the contrasts concern pooled frequencies. Here the return choice
is whether to record. The calculation allows 10⁻⁹ per probability. A finite
sample would need its own uncertainty. Either unresolved direction
invalidates the inference. Setting the exchange gain to zero on
the same routing and alphabet removes both signals.

A second check uses only the active links. From 1950 to the nth
inner holder the first possible dependence takes 2n visits, first
A then B. On release from the far event the next A does not cross
back towards 1950. Reaching home takes 2n+1 visits. In the single
lower sector the electric terms are diagonal in position, so
they cannot extend this support. The measured differences show
that both dependencies actually occur.

## 2b · A necessary condition for a common rest energy

Test the following physical interpretation on this apparatus.

* The inner holders are stationary in one effective frame. The
  separation to the nth is n times the same positive length ℓ
  used for translation phase K. A sweep lasts τ on 1950's clock.
* A causal speed c in that frame bounds both influences with no
  shortcut through other records. The same c enters the small
  momentum relation E(p) − E(0) = c²p²/(2E(0)) + o(p²),
  with p = ħK/ℓ near zero and a positive rest energy E(0).
* The phase change of the [interior branch](gap.md#2a--release-both-arms-and-retain-the-other-sign)
  in one sweep equals τ times the energy change divided by ħ.
  The measured [inertia](source_push.md) I gives phase change
  K²/(2I) + o(K²) in the repeated interior.

Write v = cτ/ℓ. Both influences must fit between the first and
last events at 1950 through the same intermediate event. There
are 4n+3 counts including the two waits. The two legs require
at least 2nℓ/c, hence v ≥ 4n/(4n+3). This uses no one-way clock
offset and does not track a single charge trajectory.

Equating the quadratic coefficients gives

    E(0) τ / ħ = I v²,
    rest phase per count ≥ (I/2) [4n/(4n+3)]².

At n = 3 the bound uses v ≥ .8. On f = −1, −2 the measured
I exceeds 2.0001337 and the [held stabilization](single_end.md)
is below .00012279519. On f = 0, −3 the corresponding numbers
are 2.0012031 and .00110446614. The receipt uses the full
intervals. Even the shortest trip alone gives factors above
2,659 and 295. These comparisons use the magnitude of the
unwrapped shift relative to the two sharp waits.

The pulse can excite other branches. The speed bound concerns a
common causal description of all the named records. It need not
hold for an effective speed applying only after averaging over
many holders. Nonuniform ranging, a different momentum map,
a different collective excitation or a different rest reference
would need separate evidence. Neither the cell length nor the
small momentum relation has been established by the charge tests.

## 2a · Which ratio can we compare between spheres?

Compare the magnitude of χ/g, the electric price per squared
integer cut divided by the exchange gain, in the same charge
convention. This is a local ratio of the registered turn. Infer
it three ways without giving the readers a common clock period.
Each row uses simulated probabilities for the same release family.

| Level and observer | Input and inference | Enclosing interval for the ratio |
|---|---|---:|
| 1 · holder 40 | [Returns at counts 6 and 12](../one_calibration.md) on the short branch give separate intervals for the gain and absolute electric price. | .01178839 to .01179025 |
| 4 · 4131 and the four holders beyond its cut | The [charge push](source_push.md) gives K and g. A quadratic electric price gives K = 72χ in magnitude. | .0117892532 to .0117892569 |
| 202 · issuer A and booked B | The [isolated crossing and odd sign](catalogue.md) give d/g = (1/2−O)/p. Divide twice this by 6f+9 using the initial electric reading f. | .0117892536 to .0117892565 |

For Level 1 use seed 2026120113 and manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
For Level 202 use radius 13,952, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The twelve [issuer panels](../../rest_reference/energy_index.md)
include A = 1442341204 and B = 1442341207. Match f = −1 or 0
to the corresponding Level 4 setting. All twelve ratios of
Level 202 to Level 4 lie within .0000003 of unity under the
simulated probability allowances. The Level 1 to Level 4 ratio
lies within .0002. Increasing only the high-field cost in the
push changes the inferred ratio by over 8% against Level 1.

The same microscopic coefficients are supplied across these
simulations. Agreement checks the readers and their transfer.
A common change of both prices would cancel in this ratio.
A different effective mass, clock calibration or abundance of
formed particles on another level remains possible.

### Can an observer calibrate without knowing the launch age?

Use a second Level 202 preparation, radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
On the [age mixtures](../../row_23/held_scale.md) at 1557806851
and 1557806850 the two pulse signs cancel the initial weighted
sign. Divide the final mean by the inferred upper flow on
colour A. Allow 8 × 10⁻⁸ per raw mean, once for the numerator
and three times for the flow. This gives
.01177885 < r = χ/g < .01179966. Compare with the other sphere
using only the local electric setting and the contact form,

    t = (6f+9)r/2,       h/g = t²/(1+√(1+t²)).

For all four settings this interval encloses the measured Level 4
shift divided by the gain from the two waiting references. The
ratio of predicted to measured h/g differs from one by less than
.0018. This allows different durations per record across levels.
If the gain per count also transfers, measuring it at A–B on
panel 00 at radius 13,952 predicts the Level 4 shift within
.2% on all four settings. Both comparisons use simulated data.

In the opposite direction take only the Level 4 push at f = −1
for r. The [weighted sign identity](../../row_23/held_scale.md#why-it-works)
predicts all 32 Level 202 differences of left upper probability
from the two signed changes, without using the final upper answers.
Allow 4 × 8 × 10⁻⁸ for the sign differences, divide by the
smallest allowed r, include the full width of r times the absolute
prediction divided by that same minimum, then add 2 × 8 × 10⁻⁸
for the upper difference. Every allowance is below .0000274.
The nominal discrepancies are below 10⁻⁹. Increasing only the
last electric coefficient by 25% gives four discrepancies above
.000066. All comparisons retain misses and both launch lotteries.
This tests transfer of a local price between preparations. It
does not transfer a rest energy or a species label.

### Can Level 202 alone predict the Level 4 recoil?

Use the [two price changes](../../row_23/turn_scale.md) at the
same pair on radius 7,904. This time the initial order is recorded.
The common exchange rate g is positive and at most 1700π. For
the squared-cut changes −3 and 5, use the two tag frequencies,
the two flip frequencies and just the −3 signed mean. Retain the
10⁻⁸ allowance per reading. The second price resolves the
rotation ambiguity within this range. As in the
[star and guide test](../../row_23/price_transfer.md), assume the
generator per continuing count transfers. The targets were known
when designing the comparison. None enter the calibration.

Use t as above and w = g√(1+t²). The predicted push is 72rg,
between .6666652 and .6666682 radians per cell. The predicted
shift is w−g per count and the inverse curvature is
sin(2w) [w/(g sin w)]² in sweeps per squared cell. Propagate
the two fitted intervals with 10⁻¹³ extra outward padding.

| Level 4 f | Predicted shift | Predicted inertia |
|---|---:|---:|
| −1, −2 | .0001227946 to .0001227957 | 2.0001333 to 2.0001350 |
| 0, −3 | .0011044613 to .0011044708 | 2.0012027 to 2.0012044 |

All twelve measured intervals lie inside the respective forecasts.
The high-field control misses the push. The reduced gain control
misses the inertia. This identifies a common local calibration
for these tests while leaving the conversion to laboratory units
and the rest interpretation separate.

## 2b · What could the primary history resolve?

[Observer 0](../../slice202/window.md) has 13,952 elapsed intervals
from its own home record. Its 284,099,809 origin reports give
initial readings. Neither a cosmic age at home nor a history of
electron formation follows. The simulated preparations above
supply no observation of naturally occurring electrons.

Consider an optimistic separate instrument to distinguish zero
from a relative phase δ per count with equal prior probabilities.
Grant a coherent reference unaffected by the phase. Each exposure
acts by exp(−iδP) on one hypothesis and identity on the other,
where P is any projector. All other operations, initial records
and supplied ancillas are common. For N exposures with Nδ ≤ π,

    maximum difference in event probabilities = sin(Nδ/2).

Indeed, keep every measurement outcome coherently in an extra
register and control subsequent operations on it. For one common
input the two outputs have overlap (1−p)+p exp(−iδ) for a weight
p in [0,1]. Its modulus is at least cos(δ/2). The ray angle
arccos |overlap| obeys the triangle inequality by decomposing two
unit vectors along the middle ray and applying Cauchy to the
orthogonal parts. Common isometries preserve it. Each exposure
therefore adds at most δ/2 to this angle. For two pure outputs
the difference of their projectors has two possible nonzero
eigenvalues ±sin(angle), by its trace and squared trace. The
positive projection attains the largest event difference. Equal
arms and N coherent repetitions attain the angle bound. An energy
common to both arms instead gives zero difference for every N.

Only for this sensitivity calculation adopt the [declared
conversion](../slow_release.md#what-the-clock-converts) at
observer 0, varying the Planck time by one standard uncertainty.
511 keV would give about 4.1855 × 10⁻²³ radians per count.
One exposure per interval gives a difference below 2.920 × 10⁻¹⁹.
Even granting each origin that entire budget and combining them
coherently gives less than 8.296 × 10⁻¹¹. Those additional clocks
and exposures are hypothetical. For 95% correct binary decisions
the difference must reach .9, requiring at least 2 asin(.9)/δ,
over 5.350 × 10²² exposures. By contrast .00012279509 radians
per count would permit a difference above .75 on one such clock.

This bound concerns direct accumulation of the specified phase.
It leaves indirect inference from a calibrated response open.
It gives no constraint on whether electrons exist at any epoch.
