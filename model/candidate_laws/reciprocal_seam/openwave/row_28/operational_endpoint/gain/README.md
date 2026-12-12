# What clock factor can an electric rim measure?

[All 959 nontrivial corner counts on Level 2](patches/README.md) fail an exact test with independent free frequencies. The closest pair misses by 12.9 to 13.4 billionths.

**The proposed squared lapse is exactly the maximum squared response
per unit magnetic cost when the entire chart can participate.** Restrict
the probe to one rim and the maximum is smaller. At observer 0 on Level
202 the three sharp local values are 12/13, 11/12 and 14/19. The first
two rims have equal area. Their different maxima distinguish this
response from a universal clock calibration based on area alone.

[Recorded comparisons](record.json) · [Replay](read.py) ·
[Controls](test_gain.py) · [Whole-chart identity](../README.md)

## A normalized measurement

Use the [registered construction](../../../../SPEC.md#declared-construction)
on the closed chart. Let C be oriented seam-by-face incidence, A the
diagonal of face weights, K = C A⁻¹ Cᵀ, u a patch indicator, a its weight
and X = C u. Write z for an electric launch difference against a parked
copy, with zero magnetic difference. For h = 1/3, the next magnetic
difference is −h A⁻¹ Cᵀz and the next electric difference is r=z−h²Kz.
Compare

    gain² = (Xᵀz)²/(a zᵀKz),       zᵀKz = 9 zᵀ(z−r).

The numerator uses the signed rim sum. The denominator measures twice
the magnetic energy of the **difference field** divided by h², times
a. This is one contribution to the action. It is distinct from the
difference of total energies of the two preparations. Under c4 the
commutator of zᵀE with patch flux uᵀΦ is iκ zᵀX. This gives a second
meaning to the same numerator. The experiment uses only electric reads.

For any z with positive cost, Cauchy–Schwarz on the positive modes of K
gives gain² ≤ J/a, J = XᵀK⁺X. Equality holds for z=K⁺X. Indeed
Cᵀz = A(u−a/W) for this choice, since the connected dual has only the
constant null mode and the components of Cᵀz sum to zero. Thus
**J/a = 1−a/W**. The maximizing magnetic change extends over the
complement. This is a sharp result over real detector coefficients.
Realizability by a single stock preparation is a further question.

## A local maximum observers can reach

Take one face and orient all its rim edges along the turn. Let bⱼ be the
weights of the **distinct** adjacent faces. For a rim-supported probe let
sⱼ be the sum of z over edges meeting neighbour j, L=Σsⱼ and B=Σbⱼ.
Then

    Xᵀz=L,    zᵀKz=L²/a + Σ sⱼ²/bⱼ ≥ L²(1/a+1/B).

Equality requires sⱼ proportional to bⱼ. The local maximum is B/(a+B).
Changing an outside weight away from these neighbours can change the
global response while leaving every entry of this local test fixed.

Use the [two-cut survey and verified boundaries](../../redistribution/local/README.md)
of release 20261203-electric-seams-v1. Both manifest hashes and the
survey and input digests are in the record. These are follow-up
simulations on the supplied c2 chart. Every seam belongs to two
verified faces. The first-step result uses no unobserved completion.
Observer 0 is 1597151118. Rim owners pool their signed electric readings
after the trial. Each index below refers to the cycle in the receipt.

1. For calibration on each edge, put a neutral weak stock followed by
   three colour stocks and a −3 weak stock in cyclic order. Other
   positions are neutral. Balance initial divergence by cumulative
   charge around the ring. Swap just the first two labels. Record all
   rim changes at release and after one free step relative to parking.
   With z the unit edge write, 9(z−r) is one column of the restricted K.
   Between edges with different neighbours the entry is 1/a. The
   diagonal exceeds this by 1/bⱼ. These reads set the optimum before
   the combined settings are evaluated. The reader receives no chart
   weights. An independent corner count checks the inference.
2. Use separate balanced copies with the larger exchange words in the
   receipt. A booking index swaps the indicated rim holder with the
   next one. Each step checks the stock and divergence exactly. The
   combined settings were designed with the known geometry and held
   out of the calibration. They are a consistency check on that design.
   The inferred matrix predicts the entire next rim record in each
   combined comparison.

| Face | a | B | Squared gain for equal rim coefficients | Calibrated maximum and measured result | Cost zᵀKz |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 12 | 1080/1201 | 12/13 | 156 |
| 2 | 1 | 11 | 1080/1189 | 11/12 | 132 |
| 5 | 5 | 14 | 324/479 | 14/19 | 266/5 |

Faces 1 and 5 attain the optimum with one exchange word each against
its parked reference. On face 1 the six increments are (2,1,2,1,5,1).
Face 2 uses the sum of two separate launch contrasts from matched copies,
giving (3,2,2,2,1,1). The cost is evaluated on that summed signal,
including the cross term. This vector cannot be one change from a
single initial stock per site: its first divergence change is 2, absent
from the differences of charges 0, 1 and −3. The result on that rim is
a detector maximum. Doubling the weight of face 1's first neighbour in
a separate control changes the inferred maximum to 14/15.

## Is there a clock at that frequency?

Resolve the electric launch X into K eigenmodes of positive eigenvalue λ.
Normalize their squared components by G=XᵀX. In these weights

    mean(λ) = M/G,     mean(1/λ) = J/G,     M = XᵀKX.

The arithmetic-to-harmonic mean ratio is MJ/G². It is one exactly for
a single distinct frequency. Here λ is the squared **step-difference**
frequency 2(1−cos φ)/h² of the mode at phase increment φ. Dividing
the bare G/a by the harmonic mean G/J gives J/a exactly. A mean over
several lines has no automatic status as the frequency of a local hand.

The [Level 202 measurements](../../redistribution/local/record.json)
supply M from the first return and verify W≥26 on every completion.
Using J≥a(1−a/26), the excess MJ/G²−1 is at least 389/5616,
329/5616 and 545/2808 on faces 1, 2 and 5. On the complete
[Level 2 chart](../../redistribution/record.json) the 187-read
reconstructions give J/a = 191/192, 159/160 and 153/160. All three
spreads are strictly positive there too. A two-face control with three
shared edges and weights 1 and 3 has precisely one line, λ=4, and
attains the full squared gain 3/4 with a single rim.

[Selecting individual clock lines](LINES.md) gives a further check. On the
complete Level 2 sphere even the closest pair of free phase lines misses
the proposed ratio for each of the three rims.

The [static implication](../README.md#which-premise-would-identify-the-horizon)
still needs an independent stationary clock comparison q²=J/a and a
properly surveyed shell on the same vacuum branch. Neither optimizing
the commutator nor taking this frequency moment establishes that clock.

From the repository root with the research Python dependencies, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.gain.read
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/operational_endpoint/gain
~~~
