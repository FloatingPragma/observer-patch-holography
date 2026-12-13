# Can the same charged preparation supply a rest line and a recoil reading?

**Yes, and the two readings reject a constant free recoil response on this triple.**
On the first Level 202 booking the two stationary preparations give 1.04192 to
1.04193 and 1.28134 to 1.28135 sweeps per squared link when the observers
invert the first displacement response. The second displacement is smaller
than twice the first for every fixed position ruler with nonzero response.
The sign reverses within four sweeps. These are measurements of a charge
inside the prepared apparatus. Identifying either inverse response with the
mass of a freely moving electron fails this test.

[Reader](recoil.py) · [Count banks](recoil.json) · [Independent response calculation](test_recoil.py) · [Stationary reference](../rest_reference/README.md) · [Neutral guide](../transfer/shell.md)

## Which records are shared?

Use release `20261203-electric-seams-v1`, run `level202-r13952`, seed
2026120202, [manifest](../slice202/receipts/level202-r13952/manifest.json)
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [first triple](../slice202/long_13952.json) at footprint 79044327023612
has A = 1442341204, H = 1442341236 and B = 1442341207. A–B goes first.
Each holder counts its own continuing records from release. A sweep takes
two matched counts. The experiment supplies fresh copies of the enclosed
triple, the absolute incoming setting, coherent preparations and calibrated
phase pulses. The archive fixes the contacts and the strict electric write.

The [six issuer classes](../rest_reference/eligible.md) contain 164,592
eligible issuers. Two settings per class give twelve calculations. The same
prediction applies within each class under the prescribed follow-up.
The samples are simulated terminal counts for the representatives named
in the receipt. No measurement of this recoil in the original journals
is presumed.

## Stationary calibration

Keep one negative lower, one neutral upper and one vacancy, with all
reciprocal electric writes included. Use the even and odd superpositions
of the two orders of the neutral labels at each lower position. The
[order reduction](../rest_reference/README.md#how-an-unloaded-reference-survives-the-extra-stock)
gives one three-position evolution for each sign. Choose the lowest
sweep phase in each block on the reference branch (−.2, 3.6), called
e and o. This supplies stationary modes, with selection by a calibrated
preparation. The unobserved neutral order must remain coherent. The
dynamics has other modes and does not cool the sharp source into this pair.

At B score +1 on a vacancy, 0 on the lower and −1 on the upper. This is
1 + P(lower) − 2P(occupied) in the mean. Calibrate the relative launch
phase so the cross term at release is positive real. Use the same
two modes in the four preparations (e + z o)/√2, z = 1 or i, measured
at release and after a sweep on independent copies. The score T has
zero diagonal in each sector. The first mean minus i times the second
therefore gives ⟨e|T|o⟩ exp(−i n δ). Take minus the argument of the
ratio at one and zero. The first panel gives .862169 to .862174 radians
per sweep, consistent with the separate stationary delay series. Selecting
the low pair separates a coincidence with the high pair in that series.

## Impulse and return

Put X = −1, 0, 1 for the negative report at H, A, B. The two outward
electric readings at A satisfy 3X = E_AB − E_AH + h − f, with h and f the
readings for a lower at A. A calibrated phase on these links can therefore
supply exp(i q X) up to a common phase. Leave the charge reports unread.
The pulse is an instrument assumption. An impulse here means a spatial
phase slope in radians per link. The comparison does not assume a
momentum in SI units.

Prepare one stationary mode at a time. At each terminal stop n compare the
mean X after opposite impulses. Write D(q) for half their difference.
Since X has three consecutive integer values, D(q) is exactly a linear
combination of sin q and sin 2q, even after an arbitrary fixed release.
The following four banks measure its slope at zero without taking a
small-pulse limit.

    J(n) = 2 D(π/4) + (1−√2) D(π/2).

Copying the initial lower location destroys every such contrast. Halving
the exchange in both contacts while keeping the same preparations
reduces the return fidelity below .999 in all twelve settings. A price
of .73 per lower per count leaves both the clock and the impulse banks
unchanged. The full charged apparatus has one lower in every alternative.

| First panel | J(1) | J(2) | J(3) | J(4) |
|---|---:|---:|---:|---:|
| Even | .959762 | .905888 | .618072 | −.388872 |
| Odd | .780431 | .013507 | −.512835 | −.315574 |

## Why a change of position ruler cannot restore a free response

Let X be any real diagonal function of the lower position, used for both
the pulse and the displacement. It preserves the neutral order sector.
For a stationary launch v with the lowest phase, differentiate the
expectation of X at the terminal count in the kicked launch. Insert the
other two modes j of the same block with phase gaps dⱼ above v. This gives

    J(n) = 2 Σⱼ |⟨j|X|v⟩|² sin(n dⱼ).

The [interval check](../rest_reference/beat_test.py) encloses each phase
to 10⁻¹⁰. All gaps lie in (.847, 2.350) and the odd gaps exceed 1.409.
When J(1) is positive, J(2)/(2 J(1)) is a convex average of cos dⱼ.
It is below .662 for the even preparation and .162 for the odd one.
A constant ruler gives zero response. The result excludes uniform free
drift after a kick over the first two sweeps on this apparatus.
A confined particle could also fail that comparison.

The [same checks](test_recoil.py) give π/4 < d₁ < π/2 < d₂ < 3π/4 and
d₁+d₂ > π+.0079 in every block, with the gaps ordered increasingly.
Consequently cos(2d₁) < cos(2d₂) < 0. For a nonzero response let a,b
be the two weighted sine terms at sweep two, including the factor two.
Then a ≥ 0, b ≤ 0. If a+b is negative, the response has already reversed.
Otherwise a > 0 and J(4) = 2[a cos(2d₁)+b cos(2d₂)] is strictly negative.
This sign test uses the same ruler for the pulse and readout.

For a separate prediction put u = 2(cos d₁ + cos d₂) and
v = 1 + 4 cos d₁ cos d₂. Each sine in the response satisfies a
second-order recurrence. Multiplying the two recurrence polynomials
and using J(−1) = −J(1) gives

    J(3) = u J(2) − v J(1)
    J(4) = u J(3) − (1+v) J(2) + u J(1).

The first two gains and the independent phase spectra predict both
unused stops in both sectors of every panel. The interval widths are
below .0001. The code compares each forecast with the independently
sampled terminal reports.

## Does the spectroscopic difference set an inertial scale?

Take the first-sweep inverse responses as putative inertias M. If the
entire stationary splitting were (M_odd − M_even) times one common
squared speed, the first two settings at the same triple would require
3.60103–3.60117 and 3.78502–3.78517 squared links per squared sweep.
The intervals are disjoint in each of the six paired comparisons.
A setting-dependent interaction contribution to the line could change
this inference. Fitting the conversion separately would remove the test.

For each of 432 means use 2⁴⁶ independent simulated launches. A radius
r = √(2 log(1024/.01)/2⁴⁶) + 10⁻¹⁰ gives at least 99% simultaneous
counting coverage by Hoeffding and the union bound. The numerical
allowance covers rounding the probabilities for sampling. Each gain
has error at most (1+√2)r. Each clock argument has error at most
asin(√2 r/|observed cross term|). Reject an unresolved argument,
inverse or inertia difference. Propagate intervals through the
recurrence, allowing 10⁻⁸ per step for coefficient error. Each cosine
error is at most 2 × 10⁻¹⁰ and each measured gain magnitude is below 2.
The coverage assumes the specified preparations, phase settings and
sampling model. It excludes any systematic error of a physical apparatus.
