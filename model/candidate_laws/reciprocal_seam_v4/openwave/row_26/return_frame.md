# Do returns select the entropy reference?

**No interior weight is selected by these return comparisons.** On the same six homes, sorting trials by a charge match after two sweeps favours the two modes. Sorting after three favours the uniform placement. Checking after every sweep until the first match conserves the original weight in the mean. The only stationary comparison within the two modes then gives them equal weights.

[Rates](return_frame.json) · [Reader](return_frame.py) · [Controls](test_return_frame.py) · [Proposed entropy reference](frame_entropy.md)

## 2a · One check at a chosen age

On Level 202 group 4077605815 use release `20261203-electric-seams-v1`, radius 13,952, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups. Use the same two supplied exterior fields separately, same three vacancy alternatives and [home numbering](member_duration.md). Start just before A. Each full sweep U = BA takes two continuing records, including waits.

Homes 0,2,3 (1359201938, 1359201950, 1359203431) each report a lower flag. All three answers zero mean that the original lower pattern has returned, since exactly three lowers remain. Preserve coherence between a vacancy and an upper. No earlier measurement enters this first test.

Write s for the uniform vacancy placement on these three slots and Q for its two [orthogonal alternatives](action_frame.md). Let K be the launch restricted to Q and m its trace. On fresh copies measure m as two thirds of the sum of the three [odd probabilities](neutral_collision.md) on these slots. The same procedure on matches measures the conditional weight m′. Record match and joint odd rates per launch, with all failures counted.

For a given terminal age measure the match rate b on s, and the two by two match effect D on Q. Four pilots suffice for D, the two Q columns and their equal sums with relative 1 or i. Uniform placements within *each* lower pattern form an invariant sector. Exchanges transport them and electric writes treat both neutral labels alike. The sector projector commutes with both layers and every lower-flag reading. Thus even with launch coherence between sectors,

    match probability = b(1−m) + tr(DK)
    [m′/(1−m′)] / [m/(1−m)] = tr(DK)/(mb),     0 < m < 1.

The extrema are the eigenvalues of D divided by b. Retaining every branch preserves the total sector weight. Conditioning changes it.

| Check after | Field 0 odds factor | Field −1 odds factor |
|---|---:|---:|
| One sweep | 1 | 1 |
| Two sweeps | 1.698…5.189 | 21.012…31.088 |
| Three sweeps | .610… .722 | .616… .756 |
| [Finite random delay](aged_signs.md) | .356… .413 | .467… .533 |

The last line averages the probabilities before conditioning. If Eⱼ is a sweep line projector restricted to the launch slots, the delayed match effect is Σ Eⱼ². Repeating this lottery on successive successful matches reduces the odds by a factor below .534 at each stage, at the cost of selecting increasingly rare histories. This procedure favours the sector with zero excess action. It cannot select the proposed interior reference.

The numerical extrema assume exact settings. The signs at two, three and delayed ages survive absolute error .0001 per pilot probability, including timing. The two by two reconstruction costs at most four times this by the row sum bound, and b another .0001. The smallest gap to b exceeds .0023. This sign tolerance does not preserve the ratios to their displayed precision.

## 2a · Retain the first return of every trial

Now measure the three flags separately **after every sweep** until 000. Use the projective detector that preserves all alternatives within each answer. Record the first match time and compare the 02 odd sign at that match. No earlier vacancy or sign check is allowed. One can preselect terminal sweeps on separate copies, retaining each joint event of first match and odd sign per launch. Sum these mutually exclusive probabilities through the chosen horizon. Only the two-site sign test is needed beyond the local flags.

Use the proposed inverse of the positive [duration response](action_frame.md) P, so K = m P⁻¹/tr(P⁻¹). On matched copies compare the odd probability directly at launch. The table gives probabilities **divided by m** for any m > 0.

| Field | Launch odd | First match and odd through sweep 8 | Same test with flags at 1,4,5 |
|---|---:|---:|---:|
| 0 | .112341 | .132108 | .120418 |
| −1 | .118028 | .133087 | .121250 |

Even assigning zero to every later outcome leaves a strict excess. With m ≥ .45 the local comparison tolerates .003 absolute error on each of the two probabilities before dividing by m, including preparation and detector errors. These are required tolerances. The other team needs tighter errors. Measuring all six flags also gives an excess by eight. A supplied coherent binary detector distinguishing only match from miss crosses by sweep three. Erasing a detailed report afterwards would not implement that detector. Equal modes give launch probability .5 per unit weight and cumulative rates below .25 for every monitor here.

## Why the local return has no other stationary orientation

Let Π project to the three launch words. For the other flag outcomes Fⱼ let L(X) = Σ Fⱼ U X U† Fⱼ. The first-return channel R sums ΠU Lⁿ(X) U†Π over n ≥ 0. Since L(I) = I−Π,

    Σ from n=0 to k of Lⁿ(Π) = I − Lᵏ⁺¹(I) ≤ I.

For any launch ρ ≤ Π the sum of the survival probabilities is at most 60. Eventual return is certain. The displayed bound gives R(Π) ≤ Π, and trace preservation forces equality. R preserves both sectors and is unital on each.

For Hermitian X on the launch slots and return amplitudes Bⱼ labelled by full histories,

    tr(X²) − tr[X R(X)] = ½ Σ ‖Bⱼ X − X Bⱼ‖²_F.

Thus stationarity forces commutation with each return amplitude. Two histories suffice. Write Tᵢⱼ = (I+i Swapᵢⱼ)/(1+i) on neutral slots.

* **000** returns immediately with amplitude proportional to T₀₂. A serves 02 and 45. None of the three B contacts moved a lower.
* **111 then 000** exchanges all three lowers on B, then exchanges all back on the next B. In between, A serves the neutrals now at 45, originally at 2 and 3. The return is proportional to T₂₃ T₀₂.

Both probabilities exceed .01 independently of launch. Commuting with these two turns implies commuting with both transpositions. All diagonal entries then agree, as do all off-diagonal entries. Conversely the sector projectors are fixed. The stationary launches are exactly

    (1−m) ss† + m QQ†/2,    0 ≤ m ≤ 1.

This classifies stationary returns and does not assume convergence after a particular number of trials. If every lower flag is recorded each sweep, a stronger control applies. On a tree the two successive patterns fix the lower flow on each edge by counting on either side. Each edge serves once. Thus cross-charge moves are fixed, while neutral-neutral turns are unitary and preserve the symmetric slot. Every one-sweep block is a scalar times such a unitary. Tests check all 400 blocks, 212 nonzero per field. Even full lower histories then have probabilities independent of the neutral input. They do not determine the odd signs.

## 2b · What this tests about the generator

On two modes the proposed K equals m[I−P/tr(P)]. Apply the commutator identity to P on that block. The change of tr(PK) on averaging all first returns is m/(2 tr P) times the summed commutator squares. The two displayed histories alone force an increase above .0023 m radians per matched count in either field. This is a change under monitoring. The conserved response for undisturbed release remains conserved.

At the stationary equal modes the entropy derivative vanishes for fixed-weight perturbations, even when the two distinct prices give a nonzero action change. The positive fixed-weight slope in [the original comparison](frame_entropy.md) still holds at its supplied preparation. Neither ordinary return protocol selects that preparation or its special weight cancelling the sector term. Other detectors or independent preparation mechanisms remain possible. No measured area response or physical stress calibration follows here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.return_frame"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_frame"
~~~
