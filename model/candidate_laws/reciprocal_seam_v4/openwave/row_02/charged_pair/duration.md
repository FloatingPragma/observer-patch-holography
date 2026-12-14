# Which stationary charge has the lowest duration response?

**There is one pure stationary line below the mean sharp wait
in each fixed neutral inventory on the eight receiving holders.**
Two consecutive visits separate its duration response from every
orthogonal input, even if the neutral companions change the charge
motion. Observer 1950 can read the line from a sharp transfer.
Its clock angle and duration response differ at all four settings.

[Measurement](duration.py) · [Probabilities](duration.json) ·
[Independent calculation](test_duration.py) · [Replay](README.md#replay)

## 2a · Two readings of one released lower

Adapt the [finite duration comparison](../../row_13/finite_threshold.md)
to the [formation guide](formation.md). Use the balanced Level 4
preparation, release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [calibration](source_push.json) binds all holders, the four
strict reports and the order. The experiments are simulated
follow-ups. Keep the donor fixed, the join closed during release
and all fifteen electric prices, including waits. On the right
use the two full receiving matchings A then B. One sweep takes
two continuing counts at each holder.

Use the [two exchange signs](single_end.md) at 1951–1950 with
the right arm initially empty. The first sign launches a sharp
transfer and the packed alternative. On each terminal copy
transpose one selected right site with 1950, retaining all
reciprocal writes. Pulse the lower there, then ask for the sign
again requiring one lower and one vacancy. Multiply the signs,
scoring zero on a miss. Resolve zero by a fair coin. Keep all
trials. No stationary line is supplied.

Let 2d be the change of electric cost from inner to outer in
each cell. Relative to packed the first transfer costs −2d
on an inner site and zero on an outer site. Use the mean of
these **sharp waiting** prices, −d, as reference. From the
[charge counts](source_push.md) take the estimated half-price
d₀ and gain g₀. Their errors are below 1.6 × 10⁻⁸ and 8.5 × 10⁻⁸.
All subsequent prices in this comparison use radians per count.

1. Choose n as the sum of twenty independent uniform delays
   from zero to 63 sweeps. Use stops after n sweeps, after the
   next A visit and after the next full sweep. Each stop uses a
   fresh trial. Call the number of completed sweeps N.
2. Use a pulse exp(−2iNd₀) and on separate copies multiply it
   by −i. For each of the eight sites the two plus probabilities
   p,q give (2p−1)+i(2q−1). The sign cancellation leaves the
   transfer amplitude relative to packed with the programmed
   pulse. The same probabilities averaged over n give one
   eight-component vector at each stop.
3. Normalize each vector. The first two give the two incident
   profiles. For a profile v, sum d₀ times the outer minus inner
   charge weight and 2g₀ times the odd weight |vᵢ−vⱼ|²/2 on
   each active pair. The two profiles use A and B respectively.
   The mean is the duration response D. Minus half the argument
   of the inner product of first with last gives the separate
   sweep clock C. The extra A at the middle stop can leave a
   common phase, irrelevant to the weights.

| f | First visit | Second visit | D per count | C per count |
|---:|---:|---:|---:|---:|
| −1, −2 | .00002859 | −.00037729 | −.00017435 | −.00022249 |
| 0, −3 | .00024956 | −.00338394 | −.00156719 | −.00199843 |

The clock matches half the [two-ended phase](gap.md#2a--release-both-arms-and-retain-the-other-sign)
with its sign expressed as a price. The duration response uses
the two incident records of this same line. Averaging the
single-visit cost of just one of the layers would even allow
the wrong sign.

### How the reader separates the line

For the single lower take the chord distances from 1 of the
eight sweep multipliers after the programmed phase. These are
the singular values of identity minus that sweep. One lies
below .0041 and the other seven exceed .141. The code checks
both singular bases and their reconstruction with Frobenius
errors below 10⁻¹⁰. Replacing the bases by their nearest unitary
factors changes the reconstruction by less than 10⁻⁹. Each
delay average attenuates a multiplier at chord r by at most
2/(64r), by the geometric sum. Thus the whole unwanted vector
has norm below 10⁻¹² after twenty averages.

Each calculated binary probability allows 10⁻⁹ absolute error
including rounding. The eight-component error norm is at most
8 × 10⁻⁹ before leakage. Each measured vector has norm above
.25, so normalization costs less than 6.5 × 10⁻⁸ in vector
distance. Each generator has norm below 1.62 and the active
odd projectors on this one-lower space have sum of norm one.
Allow 5 × 10⁻⁷ on D including the contact calibrations, and
2 × 10⁻⁷ on C including d₀. The clock branch is within .005
of zero after centring. These are numerical allowances for
ideal probabilities. The detector comparison contains no
trial-count estimate.

## 1 · A lower bound even with neutral companions

Fix one lower and k neutral uppers among eight sites, with
vacancies elsewhere. Keep the same exterior. Drop the reference
above. The electric term V is −d on inner positions and +d on
outer ones. Denote the two generators by Hₐ,Hᵦ. The exchange
part is g times the sum of I−S over each matching, with S
the whole swap. On this tree the retained writes are uniquely
determined by the positions.

For a two-count comparison beginning at A let Uₐ = exp(−iHₐ).
The observed mean D measures

    (Hₐ + Uₐ† Hᵦ Uₐ)/2 = Uₐ† H Uₐ,
    H = V + (g/2) Σⱼ (I−Sⱼ),

where the sum includes every adjacent pair once. This follows
by differentiating the ordered product when both durations
are scaled together. Interchanging A and B gives another
unitary conjugate of the same H.

**Exact floor.** For any even open length with alternating
prices, put a = g/2, h = √(a²+d²)−a, r = (a+h−d)/a.
Combine V with just the within-cell terms. The occupied cell
has floor −h, all other terms are positive semidefinite.
Give the lower positions successive amplitudes

    1, r, r, r², r², r³, r³, r⁴

on eight sites, truncating or extending by the same rule.
Use uniform neutral amplitudes at each lower position. Every
within-cell pair realizes its minimum. Each intervening swap
fixes the vector. This attains −h. Equality forces the ratio
r across each within-cell lower hop, equality across the
intervening hops and invariance under neutral exchanges.
Adjacent swaps connect every word at fixed inventory, so the
minimizer is unique. This is a minimum over two counts. It
need not be a stationary line of the whole sweep.

**All other directions.** On n sites the adjacent-swap sum
without its coefficient has gap at least 2(1−cos(π/n)) off
the constant word amplitudes. To see this, take the span of
the indicators of a given symbol at a given site. The sum
acts on their site index by the ordinary path Laplacian.
Its cosine modes cos(πj(i+1/2)/n), i from 0 to n−1, have
eigenvalues 2(1−cos(πj/n)). Only constants have zero cost.
The orthogonal complement has zero mean at each fixed last
symbol. Omit the last link, which is positive, and apply the
same result on each remaining length n−1 inventory. Its bound
is at least as large. This proves the claim by induction from
one site, including repeated labels.

At length eight the second eigenvalue of H therefore exceeds
δ = .018 by the min-max principle, since
g(1−cos(π/8))−|d| > .018. Also h < .00221. The measured
stationary ray has D < 0 and hence squared overlap with the
two-count minimizer greater than δ/(δ+h). Any orthogonal
state has overlap at most h/(δ+h), so its D exceeds δ−h,
above .0157. The same proof applies starting at B on the
advanced ray.

**Check for a coincident clock.** The uniform neutral embedding
preserves the single-lower sweep. Test all 280 words with three
uppers. After removing the mean waiting price, precisely one
sweep chord lies below .0041 and the next exceeds .021. The
[neutral inventory embedding](neutral_seats.md#what-this-excludes)
includes every other fixed k. Therefore the measured line is
simple in each such sector. All different stationary rays are
orthogonal to it. Mixtures may have negative mean response,
but the unique stationary minimum is pure. Suppressing neutral
exchanges preserves the bare measurements and gives 35 copies
of the low frequency at k = 3. This control keeps the charged
contacts and all electric writes.

The selected mode depends on the finite ends. It is distinct
from the [moving interior](source_push.md). This separates
two meanings of a price on a free release without forcing a
common energy zero. A two-state spin degeneracy at this
stationary minimum within one inventory is excluded. The
[other colour singlet](singlet.md) allowed at net charge −1
has strictly positive response on every input. No
absolute electron rest energy or physical time per count
follows from that exclusion.
