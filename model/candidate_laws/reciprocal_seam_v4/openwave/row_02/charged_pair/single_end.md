# Weigh the receiving arm without dividing a pair price

**On the first setting the single lower gives .00012279509 to
.00012279519 radians per continuing count.** This is the lowering
of a held contact line relative to the mean of two sharp waits.
Measuring the missing lower on the donor arm separately gives the
same result. Their sum predicts the [joint gap](gap.md), including
its electric cost on the balanced preparation. Changing the central
write can break that last prediction without changing either
single-arm reading.

[Sign experiment](single_end.py) · [Probabilities](single_end.json) ·
[Independent calculation](test_single_end.py) · [Replay](README.md#replay)

## 2a · Two receivers, four cells each

Use the [same Level 4 apparatus and exterior](gap.md#2a--what-the-holders-compare),
seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The observations are simulated follow-ups. Retain the strict
preparation, its four reports, every reciprocal write and all
continuing counts including waits. The launch and readout differ
from the joint gap test.

Adapt the [two exchange signs](../../row_23/scale_probe.md) to
the join at 1951–1950. The sign of S includes its electric write.
An initial sign σ on the packed word P gives (P+σT)/2 before
normalization, where T brings a lower to 1950. Keep both signs.
On the receiving trial transpose 1950 with one selected right
site. On the donor trial transpose 1951 with one selected left
site. Undo the transposition before the final comparison. Use
the booked swaps of the formation experiment.

* Live copy. Enable the four within-cell contacts on just the
  selected arm. The other arm waits. On a given trial there is
  at most one mobile change, a lower or its absence.
* Waiting copy. Hold every exchange after the initial sign.
  All fifteen electric links pay on every count on both copies.
* Measure the sign again at the join, requiring one lower and
  one vacancy. Score σ times this sign and zero on a miss.
  Repeat with a −i pulse on a lower at 1950 before the final
  sign. The ordinary score plus i times the pulsed score gives Z.

The two initial outcomes cancel the diagonal terms. If the
changed label fails to return, the two join labels agree and
the last question misses. Hence Z is the return of T relative
to P. On the waiting copy Z has modulus one. In the product
Z_live conjugate(Z_wait) the parked end, join and intervening
links cancel, even if an extra constant applies to the whole
transferred sector. The only surviving action is the local
contact relative to its sharp waiting position.

## Direct clock reading

For each shared delay make two binary comparisons. Write X,Y
for the ordinary and pulsed scores. Choose equally between
X_live X_wait and Y_live Y_wait for the first, and between
Y_live X_wait and −X_live Y_wait for the second. Resolve a zero
score by a fair coin. With plus probabilities x,y the complex
product is (4x−2)+i(4y−2). This uses independent copies conditional
on the same delay. It retains all trials. The receipt gives these
expected binary rates for the inner and outer starts. All four
cells give the same rates within 3 × 10⁻¹¹.

Average over the sum of ten independent uniform delays from zero
through three. Add 0, 1 or 512 counts. The local frequency
convention is exp(−iω). Write t for the signed half detuning from
the starting position, g for the exchange gain, w = √(g²+t²).
Diagonalizing the two-order contact gives frequencies g+t±w with
weights (1∓t/w)/2. The delay multiplier is the tenth power of the
mean over the four delay phases. For the tested slopes the upper
frequency differs from π/2 by less than .045. Its multiplier has
magnitude below .045¹⁰. The lower contribution has magnitude above
.42. [Checks](test_single_end.py) retain both frequencies explicitly.

Take the phase increment from offset zero to one on the short branch.
Use it to lift the phase at 512, then divide by 512. The 10⁻⁹
resolution per binary probability gives complex error below
6 × 10⁻⁹. Include 10⁻¹² for leakage. Sum the arcsines of this
error over the two observed magnitudes and add 10⁻¹¹ for phase
arithmetic before dividing. Require the long and short intervals to
overlap. The short error times 512 is below .00002, so the lift
is unique within the calibrated band.

The observed increments a and b from the inner and outer starts
are h−d and h+d, with h = w−g and d the inner half detuning.
Each arm alone then gives

    h = (a+b)/2,    d = (b−a)/2,    g = (d²−h²)/(2h).
    I = sin(2w) [w/(g sin w)]²,    w = g+h.

This uses the registered contact form and its
[interior implication](gap.md#2a--release-both-arms-and-retain-the-other-sign).
The inference takes no numerical gain, electric setting, joint
price or moving probability as input. The short frequency domain
and the rotation check in the reader are calibration assumptions.

| f | Each measured h per count | Predicted I in sweeps per squared cell |
|---:|---:|---:|
| −1, −2 | .00012279509 to .00012279519 | 2.00012982 to 2.00013851 |
| 0, −3 | .00110446603 to .00110446614 | 2.00120303 to 2.00120405 |

The [moving readings](gap.json) lie inside these intervals. At
f = −1 the two observed increments are about −.01376609 and
+.01401168. Their signs matter. The local mean is a specified
comparison with both waits. It is neither sharp price alone.

## Does this shift give 511 keV on the declared clock?

**No.** This is a conditional unit check on Level 4. The
[round trip](round_trip.md) tests the two readings even if
the conversion varies across levels.
Under the [declared clock and phase conversion](../slow_release.md#what-the-clock-converts),
one continuing interval at 1950 takes one Planck time. A 511 keV
energy then corresponds to 4.1855 × 10⁻²³ radians per interval.
The [calculation](test_single_end.py) converts the measured shift
with the [same constants](../planck.py), including the nominal
time plus and minus one standard uncertainty. It gives
1.499 to 1.500 × 10²⁴ eV on the first two fields and 1.348 to
1.349 × 10²⁵ eV on the other two. These are energy equivalents
of a difference between two local preparations.

The smallest shift exceeds the proposed anchor by a factor
above 2.93 × 10¹⁸. In fact |2f+3| ≥ 1 for every integer f,
so the unwrapped shift √(g²+d²)−g has its minimum at −1 and −2.
Moving the held contact farther down an alternating arm cannot
reduce it. This bound concerns that generator and reference.
It gives no bound on a different collective frequency or an
arbitrarily aliased angle.

Using 511 keV to set the first shift would require about
1.582 × 10⁻²⁵ seconds per continuing count. The [two-arrival
test](two_lowers.md) uses that separate anchor only to compare
ratios. It cannot simultaneously use the declared time conversion.

## 2a · Can one arm predict the Level 202 comparisons?

**All 960 probabilities at the published stops lie within the
propagated bounds.** This is a retrospective cross-check against
simulated comparisons on the same law. It uses no laboratory data.
[Calculation](transfer_clock.py) · [Input hashes and errors](transfer_clock.json) ·
[Independent contact calculation](test_transfer_clock.py)

Use just the six receiving-arm binary rates per starting position
at f = 0. This setting gives the larger h and hence the tighter
gain calibration. On its first right contact the outward reading
changes from 0 to 3. For an electric price χ times the squared
reading, 2d = 9χ. The two measured intervals imply

    .7853981277 < g < .7853981991
    .00925925924 < χ < .00925925928.

Use these constants without recalibration on the [eligible triples](../../rest_reference/eligible.md)
at Level 202, radius 13,952, seed 2026120202, shot zero, manifest
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The [address index](../../rest_reference/energy_index.md) selects
two gate settings for each of 164,592 issuers. They share twelve
distinct panels. For example issuer A = 1442341204 compares with
strict partner H = 1442341236 and booked holder B = 1442341207.
The [source and stop table](../../slice202/long_13952.json) supplies
initial charge, electric writes, gate setting and order. The
alignment and visits are supplied local operations. The two clocks
need no common origin. The test assumes identical count-normalized
contact coefficients on both preparations.

The [certified Level 202 window](../../slice202/window.md)
counts 13,952 elapsed intervals for observer 0. Its origin
reports carry initial readings. The ten stops here belong
to the subsequent simulated triple comparisons. They are
neither a series of fresh replies in that journal nor an
independent physical calibration of elapsed time.

Enumerate the six orders of lower, upper and vacancy. Relative to
the lower at A, the two other sharp prices are χ(6e+9), using
the corresponding link reading e when the lower is at A. For AH
subtract three from the starting write if the lower starts at H.
Add the active exchange g(I−S) and alternate contacts in the given
order. Compare the three lower probabilities, occupancy at B and
odd sign on AB. On separate copies mark every word at every visit
and compare the lower and occupancy at B and the odd sign on AB.
Each of these eight numbers is tested at ten stops through local
count 13,952. Repeated addresses give no extra independent tests.

Use the full interval diameters G and X for g and χ as bounds on
their midpoint errors. The exchange norm is two and the diagonal
coefficients have magnitude at most nine. Integrating the difference
of the two unitary actions bounds the one-count error by 2G+9X.
For an outcome with operator norm at most one, the expectation
error after n visits is at most 2n(2G+9X). The same bound holds
with records copied at each visit by trace-norm contraction.
Allow 2 × 10⁻⁸ more for numerical error. The largest radius is
below .004. The checks reconstruct each native contact from its
actual electric writes at all four calibration corners.

**A control that every charge count misses.** Reverse χ globally
on the Level 202 trials. In the six-word basis let D have entries
given by permutation parity. Each swap reverses parity. Thus the
changed generator equals 2gI−DHD, where H is the registered one.
Starting sharply, every amplitude is conjugated and rephased by
parity and a common phase. All sharp rates and marked histories
agree. The odd AB sign instead changes from p to 1−p. Every panel
has a stop that rejects the reversed price by more than .18 after
the error allowance. This distinguishes the signed response even
when the charge histories alone are identical.

## What makes the sum fail?

At all four balanced settings the predicted sum encloses the
independently measured joint gap with a prediction width below
2 × 10⁻¹⁰ per count. At f = −1 changing the join from −2 to −1
leaves both local readings unchanged. The joint phase per count
falls by 1/18 to within 10⁻⁸. A constant .237 on every transferred
word during live and waiting measurements also cancels from the
single-end comparison. Such a price would shift the joint gap.
The two tests together constrain that offset for the specified
reference. A price on **every lower** cancels from both.

The lower carries negative unit charge relative to the packed
right arm. The apparatus resolves a one-charge stabilization
energy. It does not measure a cost for creating one lower out of
vacuum. The [matched sign comparison](gap.md#2a--does-the-negative-exchange-sign-select-a-different-mass)
and [receiver test](reception.md) specify which other attributes
the holders can associate with this signal.
