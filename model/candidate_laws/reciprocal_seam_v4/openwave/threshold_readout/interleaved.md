# Two moving charges can nearly erase a fringe at constant interaction strength

**When the probe paths overlap for eleven links, the interference falls to .05880 of its full strength. At thirteen it recovers to .34771.** One two-link measurement predicts both results. The connected phase grows linearly through the dip. Its strength per link is the same at all six lengths and agrees with the [independent charge calibration](../rest_reference/refraction.md). The coefficient also predicts a later sharp charge return with both lowers moving.

[Sign and charge records](interleaved.json) · [Calculation](interleaved.py) · [Checks](test_interleaved.py) · [Earlier separation reading](../consensus/RUNNING.md) · [OW-23](../row_23/README.md)

## What moves and what the holders record

Take the first 22 positions of the [200-holder guide](../rest_reference/step.md#which-reports-are-compared), 4174 through 3887. The contacts and priorities come from release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Enrol the 21 path contacts, hold the other 178 colours and the previous exterior fixed, and park faces. Starting with the original lower at 0, replace the colour at 21 with a second lower. Add four held colours at 4162, 4169, 3884 and 3873. Each supplies one unit on its recorded path to an endpoint. Add integer circulation u to all active links and close it from 3887 to 4174 on the recorded bypass. The checks sum the charges on all 5,120 holders for all 231 possible pairs.

For lower locations x < y the forward reading in thirds is u+4 on cuts before x, u between them and u−4 from y onwards. The charge difference from a colour is −4 in these units. Keep the corresponding electric writes in every alternative. The first matched count from release activates pairs starting at positions 0, 5, 7, 12, 18 and 20. Each trial starts two lowers, each at the left of a different active pair. Both can move. They have no direct contact at this count.

Choose starts a < b < c < d with a = 0 and d = 20. In the **interleaved** experiment one lower takes A = a or C = c and the companion takes B = b or D = d. Capital letters name alternatives, with no private mark of which lower is which. The common length of the paths A to C and B to D is L = c−b, counted by enrolled links. In the **ordered** control take A,C = a,b and B,D = c,d on the same four pairs. These paths have no interval in common.

With the companion at J = B or D, prepare the equal superposition of (A,J) and (C,J) with relative amplitude z = 1 or i. At the first count require the companion at J+1. Compare the sign of exchanging A+1 and C+1 when the other lower is at one of them. Carry the electric writes, undo the route and leave no record of the alternative. This is a supplied coherent measurement, including calibrated phases independent of J. It can use a path transposition through intermediate holders with their labels restored. Score all misses zero. The receipt records both sign probabilities per original trial.

Write Tᵢⱼ for the amplitude that both lowers hop right from i,j. The sign mean is F(z) = Re[z conjugate(T(A,J)) T(C,J)]. Thus

    Zⱼ = F(1) − i F(i) = conjugate(T(A,J)) T(C,J),
    Φ = −arg[conjugate(Z_B) Z_D] modulo 2π.

Any common one-body phase T(i,j) → exp(iλᵢ+iλⱼ) T(i,j) cancels. A product of independent one-body transfers gives Φ = 0. A fixed phase of the A,C analyser also cancels. An error depending on J can imitate the response. In a control at u = 17 adding .25 radian on just the (C,D) launch changes the ordered null to −.25.

## The electric prediction

Write χ for the electric coefficient, g for the balanced exchange angle, and P(x,y) for the electric phase per count. Up to a constant common to the trial,

    P(x,y) = 16χ [21 − (y−x)] + 8uχ [x+y−21].

Within the four possible outputs at this count the two active rotations factor because the positions remain ordered. A right hop changes P by 16χ+8uχ on the left and −16χ+8uχ on the right. Write these increments as 2δ₊ and 2δ₋. A single rotation contributes the hop factor i g sin ω/ω with ω² = g² + δ² and the phase of its midpoint price plus g. Therefore

    T(x,y) = −exp(−i[2g + P(x,y) + δ₊ + δ₋]) · ∏₊,₋ (g sin ω / ω).

The phases from either individual placement drop out of Φ. This includes any extra additive price at each site, using its two-site average at the hop. Such a price can change the magnitudes. The phase cancellation assumes nonzero transfers with known sine signs, here both positive. The tests also add nonuniform site prices. For the interleaved settings the remaining combination is

    P(a,b) + P(c,d) − P(a,d) − P(b,c) = 32 χ L.

For the ordered control the same alternating sum vanishes. L measures the overlap of the two changes in electric writing. It is neither a particle radius nor necessarily the instantaneous separation of the two charges.

**A separate reading.** Now allow both B and D equally, with the same A,C phases. Read the sign at the two possible companion destinations, summing the reports. This gives Z = (Z_B + Z_D)/2. No coherence between B and D is needed for this particular sum. With the common circulation, |Z_B| = |Z_D| = q, the probability that both hop. The normalized contrast |Z|/q is |cos(Φ/2)|.

## One short calibration and five held lengths

At L = 2 and u = 0 the measured phase is .59259259. This gives χ = 1/108. Use the same lift [−.5, 2π−.5) on every setting, allowing 0 ≤ χ < .012 before comparison. This interval includes the independent one-winding calibration. At L = 13 the largest allowed phase is 4.992. Without a branch restriction the phase determines χ only modulo 2π/(32L). The last two lengths in the table wrap past π.

| L | Lifted phase | Normalized contrast | Sign modulus at u = 0 | At u = 17 |
|---:|---:|---:|---:|---:|
| 2 | .592593 | .956424 | .238195 | .179980 |
| 5 | 1.481481 | .737969 | .183789 | .138871 |
| 6 | 1.777778 | .630275 | .156968 | .118605 |
| 7 | 2.074074 | .508773 | .126709 | .095741 |
| 11 | 3.259259 | .058799 | .014644 | .011065 |
| 13 | 3.851852 | .347712 | .086597 | .065432 |

The first zero of the interpolated contrast is π/(32χ) = 10.60288 links. Only integer lengths are prepared. The ordered controls give unit contrast. The [standing-wave mass](../rest_reference/refraction.md#why-three-readings-determine-the-curvature) M = 2 cot g = 2 in two-link cells and sweeps fixes the exchange angle for predicting q. The larger circulation lowers q from .249047 to .188180. Both the held moduli and the phases agree with the full registered generator within 10⁻¹¹ in ideal probabilities. This is a comparison within a known model.

## A sharp consequence without a coherent terminal analyser

At u = 0 release the two lowers sharply at positions 0 and 20. Do not observe during flight. At count 20 ask holder 4174 for a lower. Each holder counts waits as well as visits. The measured contact order gives five counts per sweep. Allowing every stay or transfer through four sweeps, the left lower reaches at most 10, the right reaches no farther left than 14. On this whole support the electric price is 16χ x + 16χ(21−y). Each active exchange moves at most one of the charges, and their supports stay disjoint. Thus the released amplitude factors for this input at every count through 20.

Use only the inferred χ and g in the left one-body rotations with price 16χ x. The predicted and directly calculated two-lower probability at 4174 is **.744362**. A single lower on the same balanced path gives .0703125. Two separate *biased* single launches, using the original exterior without the four extra colours and circulations +2 and −2 respectively, reproduce the entire two-lower amplitude up to a common phase. Their squared cuts give exactly the two terms above. This explains why a single ordering is ambiguous. The interleaved comparison excludes a common additive site price for identical movers. A price allowed to depend on left or right rank can still reproduce the phase, since that rank fixes which gradient applies.

## Precision and row scope

An absolute error of 10⁻⁵ per sign probability gives complex error at most 2√2 × 10⁻⁵ per Zⱼ. Since each magnitude exceeds .188, the phase error is below .000301 by summing the two disk angles. The short calibration error in χ is below .000301/64. With |δg| < .0013 from the [sharp standing-wave detector](../rest_reference/refraction.md#precision-and-scope), subtracting the central constant from the left price gives a generator error at most 2|δg| + 168|δχ| per count. Telescoping bounds the sharp prediction error by .068 through count 20. These estimates assume the indicated launch phases, coherent sign apparatus and native order. No laboratory accuracy is claimed.

**[OW-23](../row_23/README.md) stays open.** This experiment isolates a connected response and tests a new mobile-charge reading. Its contrast minimum is explained by accumulated phase at constant χ. The independently inferred inertia enters the transfer probability. It supplies no independently selected lightest charged scale for a change of coupling. An intrinsic transition after accounting for overlap length, charge order and the detector would be a further result.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.interleaved"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_interleaved"
~~~
