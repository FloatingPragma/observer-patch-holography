# What must a meter supply to locate the vacancy?

**At any free age on the two low lines, the finite meter below gives the guide more than .1236 angular units on N and .1725 on P.** The meter pays for a single terminal position record on the closed guide. The work can have either sign on other preparations. A distinct lower bound concerns the spectral range the apparatus must cover if it resolves both positions on a calibration contact.

[Checks](test_vacancy_record.py) · [Preparation](../row_14/mobile_charge.md) · [Active price and store](switch_receiver.md) · [Different stationary price](rim_price.md)

## 2a · Read only the incident exchange

Use the ten holders from 1557806147 to 1557806862 with 1557806145 parked on the left. The [wiring](switch_receiver.json) comes from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Keep the same signed inventories, electric writes, fixed exterior, parked faces and continuing records including waits. Stop just before one matching M. Keep every attempt.

Ask each active pair **whether one place is vacant** without recording which. If yes, read its full exchange sign including the write. Count an even answer as a hit. Use a fair coin when the vacancy is idle. On separate copies let a blank pointer copy just the vacancy address and ignore the pointer. This ideal operation removes only coherences between distinct addresses.

For hit probability p, the resulting [active price](../../SPEC.md#switching-contacts) gain in radians per record is

    W = g(2p−1) = g Σₑ∈M ⟨Vₑ Sₑ⟩,    g = π/4.

Vₑ marks an incident vacancy and commutes with the exchange Sₑ. The address record kills exactly those exchange terms with Vₑ=1. Electric prices and all other exchanges survive. This fixes the mean supply for an ideal copy with no other disturbance and exact work balance. The ideal copy itself is a reference. Swapping the relative sign of the two vacancy orders beside an upper changes W from +g to −g. A sharp address has W=0.

| Minimum ideal gain over both low lines and all coherent sums | Before A | B | C | D |
|---|---:|---:|---:|---:|
| N | .230098 | .349642 | .334258 | .123792 |
| P | .287750 | .340987 | .285812 | .172636 |

The checks recover each minimum from both lines and their equal sums at relative phases 1 and i, and independently apply the full price after all ten position projections. For means a,b,u,v the minimum is m−√[(a−m)²+(u−m)²+(v−m)²] with m=(a+b)/2. Mixtures obey it too. Under the [stationary line calibration](free_pair_gap.md#numerical-scope) whole free sweeps change only the two phases. Use the unrounded minima in the test. Allow .00001 per hit rate including preparation and numerical error, 10⁻⁷ on [g](receiver_scale.md), and 10⁻⁷ on each tabulated minimum in the test. The minimum loses at most four times the per-setting error 2g×.00001 + 10⁻⁷, plus the rounding allowance. This assumes the exact free law through the chosen stop.

## 1 · A separate requirement on a conserving apparatus

Test the same meter on an upper and a vacancy in either order, equally likely, on an active link of either guide. Choose the same spectator energy eigenvector for both. This is possible because the two neutral orders have identical electric readings and the other active links are disjoint. The two orientations are equal sums with opposite relative sign of levels separated by 2g.

Let the independent finite apparatus including references have price range B. Require a unitary commuting with total price and a readable flag commuting with apparatus price. Resolving both neutral orders in this calibration is a separate demand beyond the low-line comparison. Even destructive readout has mean error at least

    (1−cos(π/(n+1)))/2,    n = 1+floor(B/(2g)).

Indeed the pulled-back binary sign of the answer is a contraction commuting with total price. The two input densities differ only by unit off-diagonal entries between the material levels. For a pure apparatus preparation with norms rₑ in its price sectors, the difference of the two expected signs is therefore at most 2 Σₑ rₑ rₑ₊₂g. Mixtures follow by averaging. The sectors form disjoint chains of length at most n. The quadratic form on each has off-diagonal entries 1/2, with largest eigenvalue cos(π/(length+1)) by the sine recurrence. The ideal sign difference is two. Thus zero error needs unbounded range in this class. Even .0001 error needs n≥157 and B≥156×2g, over 245. This is spectral range, separate from the mean debit on the prepared lines.

Even without a commuting flag, an exact repeatable copy on both orders is impossible for a finite conserving apparatus. The total price matrix element between these inputs is −g. On the outputs the guide term vanishes by orthogonal pointer answers and the apparatus term by orthogonal guide addresses. This contradicts conservation.

## 2a · A finite meter with a readable flag

For each active vacancy pair use its two orientations with price h=δZ−gX up to a constant, δ the absolute difference of squared cuts divided by 216 with the larger first. Let w=√(g²+δ²). Supply one ladder for each needed gap 2w with the [sine packet](switch_receiver.md) on L=157 consecutive rungs and one guard rung each side. Use a degenerate address pointer. In the energy basis take the ideal copy amplitude from level i to j and shift the ladder by i−j. This preserves the total price. Within each total price the columns are orthonormal by the ideal copy, so extend them to a unitary there. Only one vacancy pair can be active. Control by these invariant blocks without leaving another record. An idle vacancy can be copied exactly. On the neutral calibration alone the ladder uses just two more rungs than the lower bound.

Adjacent translates overlap by c=cos(π/(L+1)). In the sum and difference basis of the two pointer addresses the ideal arms are I and Z divided by √2. The first arm never shifts. In interference with it the second arm replaces Z by Z′, retaining the diagonal of Z in the energy basis and multiplying its off-diagonal by c. The Hermitian part (ZZ′+Z′Z)/2 is (1−(1−c)g²/w²)I. Thus the flag disagrees with an immediate address check with probability (1−c)g²/(2w²) below .0001. The same bound holds separately for reporting the wrong input address on a sharp launch. These are distinct checks on fresh copies.

The ideal outgoing mean uses δZ because the address record removes X. In the finite meter, tracing the initial level-controlled raise multiplies energy coherences by c. The final controlled lowering preserves h. Hence the mean gain changes by at most ‖δ(Z′−Z)‖=(1−c)δg/w ≤ (1−c)/6 < .000033, included in the opening bounds. The test compares the actual ladder loss to the guide gain for every integer squared-cut difference from 0 through 36. The apparatus assumes matched gaps, coherent control and an independent fresh bank. Its preparation and reset remain unpriced. No minimum to cause a split or hold the fragments apart follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_vacancy_record"
~~~
