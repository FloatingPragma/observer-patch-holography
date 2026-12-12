# Which way does the field turn around 664?

**Reversing two ordinary openings reverses a persistent direction signal at fixed radiation work and fixed final charges.** A second preparation with no charges reproduces the free signal. The measured frequencies price the two field modes. They leave the negative single’s rest energy undetermined.

[Readings](readings.json) · [Collider replay](meter.mjs) · [Inference](measure.py) · [Independent controls](test_pair.py) · [Opening on one contact](../light_balance/support/ringdown/README.md)

## Three pairs compare signs

Use footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. The [archive](../light_balance/support/receipts.json) supplies the contacts. The archived 664–688 transfer was zero. The following are calculations on prepared replicas.

On the three hexagons meeting at 664, put a double and vacancy at 664–688 and another at 665–998. Supply one colour each at 644, 666, 691, 996, 999 and 1016, upper singles elsewhere, a stationary gradient and c5 fluctuations. Park the exterior. Open the first pair, advance one field record, then open the second. Keep both collar coins. Each transfer is independently zero or +3 thirds with equal probability. All subsequent ordinary contacts are quiet.

At 968→644, 998→999 and 691→689 read signed electric means e in that order, with opposite signs at the peers. Use matched copies at ages 0 through 5 under [c2–c6](../../../SPEC.md#declared-construction). Each seam belongs to a single face. Neither opening writes there. Thus Bₙ = 3(eₙ−eₙ₋₁) gives three face means. Form the signed area Sₙ = det[1, Bₙ, Bₙ₊₁], using the all-ones vector. Average the four conditional results for the all-outcome column.

| Launch | Lower sites if both move | S₁ with both moves | All outcomes |
|---|---|---:|---:|
| First then second | 688, 998 | −2 | −½ |
| Second then first | 688, 998 | +2 | +½ |
| Together | 688, 998 | 0 | 0 |
| First then second, double starts at 688 | 664, 998 | +2 | +½ |

With both transfers in the first row, B₁ = (1,0,−1), B₂ = (11/9,−1,−11/9). The uniform projection and its perpendicular plane obey Bₙ₊₁ = rBₙ − Bₙ₋₁ separately from n = 2. The first three vectors give r below and predict vectors four and five. The face Gram matrix 7I−11ᵀ gives r = 2−λ/9 for eigenvalue λ. Only the plane enters the determinant, so the recurrence preserves S exactly. A single transfer gives zero.

## Energy carried by the two lines

For projected consecutive vectors X,Y the [conserved quadratic](../dressed_charge/PATH_CLOCK.md#full-field-calculation) gives excess work W = (‖X‖²+‖Y‖²−rX·Y)/(4λ). Substitute 3(X−Y) for projected electric circulation. Common vacuum fluctuations cancel. On the principal branch θ = acos(r/2) the one-quantum work spacing is 3 sin θ and the discrete time generator spacing is 3θ. Other logarithm branches differ by multiples of 6π. All four double-transfer preparations give the same W.

| Face pattern | r | λ | W | Work spacing | Generator spacing |
|---|---:|---:|---:|---:|---:|
| Uniform | 14/9 | 4 | 1/48 | 1.885618 | 2.039021 |
| Rotating plane | 11/9 | 7 | 2/21 | 2.374634 | 2.739998 |

Decompose X + i(Y−X cos θ)/sin θ in the two normalized circular patterns exp(±2πij/3)/√3. Squared amplitudes times sin θ/(12λ) give mean occupations. Their difference is S/(42√3). The first row gives 0.006307 and 0.033800. On this displaced vacuum the probability of exactly one quantum across both lines is 0.048604. A turn does not count a particle.

## What distinguishes the explanations?

Add the enrolled face across 996–999. The first turn stays −2 while the second becomes −1438/729. The double eigenvalue splits. For those turns |B| ≤ 2 componentwise. Electric means with absolute errors ε ≤ 1/12000 bound each area error by 144ε + 216ε², below half the separation. This is a sensitivity requirement.

On an empty copy replace each write by its projection onto face circulations. Its difference from the original write has zero curl. All free changes after the second launch agree at every age, including the measured direction. Outward sums distinguish the charges. Neither a momentum calibration nor an identification of the turning signal with the negative stock follows.

From RER with the adjacent Collider and [mounted archive](../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.directed_pair
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair"
~~~
