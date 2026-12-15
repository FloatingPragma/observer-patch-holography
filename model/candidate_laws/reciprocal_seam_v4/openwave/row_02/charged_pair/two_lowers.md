# Do two separated negative arrivals cost twice as much?

**Yes for two matched receiving contacts.** A joint four-sign
comparison gives .00024558991 to .00024559065 radians per continuing
count. The [single-end measurement](single_end.md) predicts this
interval to contain twice its price. Supplying 511 keV as the unit
anchor gives **1021.998 to 1022.002 keV** for the measured double
response. This is a calibration test. The experiment does not
predict 511 keV. The [direct clock comparison](single_end.md#does-this-shift-give-511-kev-on-the-declared-clock)
excludes that assignment under the model's declared time convention.

[All settings](two_lowers.json) · [Detector](two_lowers.py) ·
[Separate spectral and field checks](test_two_lowers.py) ·
[Collider check](gap.mjs) · [Replay](README.md#replay)

## 2a · Prepare two negative receivers

Take the [Level 4 path in formation order](formation.md#one-contact-supplies-both-alternatives)
on release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The archived path and priorities support simulated follow-ups.
Use continuing counts including waits on every holder from the
joint launch. On the matched preparation put lowers at indices
0 through 5, 7 and 11. Leave the other sites vacant. Set the
electric readings to f, −3−f alternately starting at link zero,
for f = −1 and −2 separately. Use the same exterior routing with
these loads, 24 held colours and the strict repair at 1951–1948.
Keep both collar and both charge outcomes.

The two launch pairs are 1951–1950 and 4131–4130, indices 7–8
and 11–12. Measure the sign of each full swap with its reciprocal
writes. Keep both signs σ and τ. With P the original word, L and
R the two individual transfers and T both transfers, the branch is

    (P + σL + τR + στT)/4

before normalization. On T one lower is delivered to each receiving
cell. Each donor has lost one. Both receiving charges have the
same negative sign. Fresh sharp questions can distinguish all four
possibilities. Do not mark the alternatives on a continuing trial.

Take the first cell at 1950–1938 and the second at 4130–4142 or
4137–4139. Transpose each arrival site with the inner or outer
site of its chosen cell through whole exchanges. The routes have
no shared link. Release the two receiving contacts together, pay
all fifteen link costs, and retain every observer wait. On a
matched copy hold the exchanges and pay the same electric waits.
Undo the transpositions. The two launch pairs read their signs
again, requiring one vacancy and one lower at each. A miss at
either pair contributes zero. The [field check](test_two_lowers.py)
reconstructs the divergence at every one of 5,120 holders for
both transfers at every target placement.

## One joint probability test

Before the terminal signs, pulse the lower on the two arrival
sites by x and y. Multiply the four signs including σ and τ.
Write S(x,y) for the unconditional score. Denote the four return
amplitudes by the same letters as their launch words, with the
launch signs and factor 1/4 removed. Summing the four first
answers cancels products except those with both signs reversed.
The surviving comparison is

    2 S(x,y) = Re[x y T conjugate(P) + conjugate(x) y R conjugate(L)].

A second question in each quadrature eliminates the unwanted
single-transfer interference. With q = −i,

    Z = S(1,1) − S(q,q) + i[S(q,1) + S(1,q)] = T conjugate(P).

The joint detector uses no product of two previously measured
single-end prices. On independent live and waiting copies at a
common delay form Z_live conjugate(Z_wait). Each component is
a signed sum of eight score products. Pick one of those eight
terms uniformly, scoring its sign and resolving zeros by a fair
coin. The two plus probabilities give the real and imaginary
parts divided by 16 and shifted by one half.

Use the sum of sixteen uniform delays from 0 to 3, then the
additional stops 0, 1 and 512. The [single-end phase reader](single_end.py)
uses the one-count comparison to choose the lift. The allowance
of 10⁻⁹ per expected binary rate gives complex error below
23 × 10⁻⁹. Allow another 10⁻¹² for leakage. The observed contrast
exceeds .12. The receipt gives the four starting pairs in order
inner-inner, inner-outer, outer-inner and outer-outer. Average
their four **signed** increments. The 511 keV input enters only
after this measurement, by dividing the result by the measured
single calibration and multiplying by 511 keV.

## 1 · Lowest lines and the matched domain

For cell j let dⱼ = (2fⱼ+3)/72 for its actual outward reading
fⱼ before the within-cell motion. Set g = π/4, wⱼ = √(g²+dⱼ²)
and hⱼ = wⱼ−g. With the choices sⱼ = +1 for inner and −1 for
outer, the four frequencies against the sharp wait are

    Σⱼ (g + sⱼ dⱼ ± wⱼ).

The local contact gives weights (1∓sⱼ dⱼ/wⱼ)/2. The two
contacts have disjoint support and neither transfer changes
the other's active link on this preparation. Their generators
therefore add on T. The least T line is the product of the
two lower eigenrays, each populated by the sharp launch with
positive weight. Its position probabilities hold at every count.
All three other lines are retained. The [independent calculation](test_two_lowers.py)
bounds the magnitude of the sixteen-delay multiplier below 10⁻¹²
for each unwanted line in each setting and checks each reported
probability. Averaging the four lowest increments gives h₁+h₂.
This selection is within the two-arrival sector. The launch also
includes zero and one arrival.

## When does doubling fail?

| Preparation | Predicted by doubling the anchor | Joint reading in anchored keV |
|---|---:|---:|
| Matched, either separation and field | 1022 | 1021.998 to 1022.002 |
| Routed donor, f = −1 | 1022 | 25456.74 to 25456.77 |
| Routed donor, f = −2 | 1022 | 13262.11 to 13262.14 |
| Added joint price, f = −1 | 1022 | 980.38 to 980.39 |

* **Same law, different electric preparation.** Start with the
  original packed formation word and its own compensating exterior.
  Send the lower at index 6 to 11 by a whole transposition. The
  launch loads agree with the matched run. The writes add three
  to links 6 through 10, including the first receiving contact.
  This changes its detuning and preserves the second. Both
  separations give the indicated discrepancy. Independent field
  readings distinguish the preparations before any price inference.
* **Changed law with identical single-arm readings.** As a
  sensitivity control charge .00001 radians per pair of active
  mixed contacts per held count. The term is invariant under
  exchanging the labels and the two contacts. Routing, writes
  and alphabet are unchanged. This control is nonlocal. It
  vanishes on the isolated calibration and charges T alone on
  the two-cell hold. The measured mean decreases by .00001.

The matched result is additivity of contact stabilization energies.
It relies on isolation during the hold and the specified reference.
No physical duration per count or electron identity follows.
Releasing the intercell contacts is a different measurement with
[lower finite-end lines](gap.md#2a--release-both-arms-and-retain-the-other-sign).
