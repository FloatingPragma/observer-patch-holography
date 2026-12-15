# Can one spatial calibration follow opposite entropy changes?

**The two central triples have opposite entropy slopes, even when every retained shared-basis end histogram stays fixed.** Their signed-port triangles always have equal area. Adding a common point outside the plane gives equal tetrahedral volumes as well. This rules out using those triangle areas to balance the two entropy changes separately at fixed volume. A proper boundary measured another way remains open.

[Checks](test_opposed_areas.py) · [Ordered reference](ordered_reference.md) · [Separate end readings](individual_ends.md) · [Port geometry](triangle_area.md)

## 2a · Prepare a sign the pooled detector misses

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480 indexed 0…5, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups with supplied equivalent copies, aligned colours, equal charges and fixed exterior. Count continuing records including waits. Start just before A on 12,34, followed by B on 01,23,45.

The [ordered reference](ordered_reference.md) at this stop includes more than .034 uniform weight. For |t| ≤ 1/64 replace **2|t|** of the total preparation, drawn from that uniform part, with one of the following inputs. Specify it at the A/B boundary and prepare its A preimage. Leave the ends uniform. No intermediate record is made.

* Positive t selects an odd 12 pair with probability 1/3 or an even 13 pair with probability 2/3. Use the uniform mixture in the chosen subspace, and uniform unused colours.
* Negative t exchanges the two pair names. Keep the same odds and leave the preparation choice unread.

On the four interior trits put Pᵢⱼ=(I−Swapᵢⱼ)/2, L=P₁₂, M=P₁₃ and C=P₂₃. The odd and even ranks are 27 and 54. The two arms are (I ± (L−M))/81 at the boundary, so their mean is exactly uniform. The perturbation there is **2t(L−M)/81**. This is one linear family through the reference with positive preparation probabilities, including both signs.

Let Tᵢⱼ=(I+i Swapᵢⱼ)/(1+i). At the end of the first central B contact, T₂₃(L−M)T₂₃† = −2i[C,L]. This is the blind contrast of the [individual end test](individual_ends.md), now applied around the ordered reference. The commutator has zero diagonal in every shared product basis. All accepted histories of that shared-basis instrument agree and so does its pooled failure flag. Using the distinct terminal bases in the four-visit protocol lets 288 and 480 read both initial ordered means separately.

At the A/B boundary the pulled-forward A scores are

    q₁ = L + 2 T₃₄ C T₃₄†,     q₂ = P₃₄ + 2 T₁₂ C T₁₂†.

Tracing out site 1 kills L−M. Also tr L² = tr M² = 27 and tr LM = 9. Thus the first slope is 2(27−9)/81 = 4/9. For the second, the real symmetric part of 2 T₁₂ C T₁₂† is C+M, giving −4/9. At t=±1/64 each score differs between endpoints by 1/72 in magnitude. The earlier decoder's bound 158ε per arm suffices for ε ≤ .00004 total variation per accepted histogram, including preparation error.

At the reference the 27 resolved labels of each triple have probabilities proportional to exp(−βq), β=2 ln(2)/3. Unit normalization gives **H₁′=4β/9 and H₂′=−4β/9** in nats per t. The argument fixes the derivatives alone. The [pooled balance](exterior_balance.md) has zero first variation here. It averages the two overlapping triples. Treating them as independent contributions to a single volume would double count their common records.

## 2b · Add a common point to the measured port triangles

Place 290 at the origin. The central positions in path order are −a, 0, b, b−a, since their [port pairs](triangle_area.md) are (1,2), (0,3), (2,1). Under any common reciprocal assignment of vectors to the port pairs the two oriented base areas coincide,

    a ∧ b / 2 = b ∧ (b−a) / 2.

For **any** common apex c, wedging both with c/3 gives equal oriented volumes. The four central positions alone are coplanar. The equalities survive a different common affine calibration on each arm and any motion of the common apex. This also applies to a larger survey if it leaves these three bridge increments unchanged.

Suppose these base areas are taken as the boundary readings and the same triple labels supply the interior entropy throughout. Require both assigned volumes fixed along the variation, or restored by a common rescaling at nonzero volume without changing those entropy slopes. Then the areas have one derivative d. Write h=4β/9. Even for different positive coefficients,

    max(|h + η₁d|, |−h + η₂d|) ≥ h.

The larger absolute local stationarity residual therefore reaches or exceeds 8 ln(2)/27 nats per t under that identification. The [fixed-volume theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1026-L1041) requires an admitted physical variation through saturation and identification of the entropy and proper boundary on that same region. Changing the region to restore proper volume could also change the entropy derivative. The bases are only one face each. Equal tetrahedral volumes do not force equal full surface areas. A shared metric that varies from place to place can also assign different lengths to repeated port pairs.

## A comparison that would separate the alternatives

As an illustration in the port units take b=(1,0,0), a=(1,2,0)/√5 and a common c=(0,2,2)/√5. Allow the proper displacements on the two outer edges to differ from the common port calibration. Replace a by a+sc on the left and a−sc on the right. Both absolute volumes remain **2/15**. The squared base areas become ((1±s)²+s²)/5, with opposite area slopes at zero. Either sign of s is possible in this geometric example. No dynamics assigning s to the source has been measured.

A discriminator is the difference of the squared proper ranges on 291–290 and 481–483. Its prediction is zero for the common ruler and 16s/5 in this example. Calibrate those two ranges independently of the port assignments on the same signed preparation. A gravity inference still requires an identified physical region, its proper volume and its full boundary. [The current access test](../row_27/survey_access.md) explains why more outside shortest delays do not supply them.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_opposed_areas"
~~~
