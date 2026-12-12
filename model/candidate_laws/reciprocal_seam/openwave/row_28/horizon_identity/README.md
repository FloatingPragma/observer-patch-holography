# Can a pulse leave the three measured faces and return?

On Level 202, observer 0 and five neighbours compare the electric readings around their hexagon after a charge goes round once and stops. **Six returns suffice to rule out an extra coupled oscillator** in the tested class of reciprocal field extensions. An extra oscillator can hide on every earlier reading of this instrument. On the sixth it moves the normalized return by 1/39,366. The owners can distinguish that control with an error of 10⁻⁶ per reported electric contrast.

This tests a possible radial channel using the records themselves. A mode invisible on the face map could in principle carry a pulse away from that map. On this preparation any finite linear extension with the same reciprocal second-order response, calibration and initial conditions gives exactly the three measured circulation directions at every later comparison. A reconstruction of spacetime *from* these directions and other records remains possible. The final section gives one additional reading that would decide the horizon area on a qualified round vacuum branch.

[Design](DESIGN.md) · [Exact readings](readings.json) · [Finite implications](Horizon.lean) · [Replay](measure.py)

## One winding, one matched reference

The [survey and preparation](../central_capacity/README.md) fix three complete enrolled hexagons sharing 16 links. Walking the other 14 directed boundaries encounters a missing slot. Use the native elementary-face convention of that survey. Completing a chart by merging through missing slots would change the instrument. The Level 202 release `20261203-electric-seams-v1` gives identical local enrolments in two cuts. Their manifest SHA-256 values are `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at radius 7,904 and `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000.

Station 1597151114 sends its negative stock around the right hexagon by six booked exchanges with neutral stocks. The matter returns. On a matched copy the stock stays home. The other station, 1597150784, parks on the left. Six positive spectators balance the two negative stocks. The initial reference has the right divergence and zero circulation. Each owner records its outward electric difference from park on every comparison of the [declared calendar](../../../SPEC.md#declared-construction). The free field advances once per comparison. Exchange order supplies no elapsed time.

The right ring in order is 1597151113, 1597151115, 1597151114, 1597151117, 1597151119 and **1597151118 (observer 0)**. At release each directed link reads +3 in thirds. The peers agree with opposite outward signs. At the next two appointments, retain all 16 link contrasts. At appointments three through six retain only the sum around that ring. Divide the sum by 18. The resulting sequence, with release first, is

```
1, 17/54, −31/54, −2296/2187, −5240/6561, −7807/354294, 769523/1062882.
```

These are commissioned comparisons on the released enrolments. The Collider [field step](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/sphere_light/light.py#L530) runs on the three unit-area hexagons. It agrees within 10⁻¹² with the [exact electric rule](../../../electric.py) at every tested link. Both private readers' increments match their [earlier blocks](../central_capacity/readings.json). Reversing the winding reverses all signs. Parked readings are constant. The archive fixes the component. It contains no shots of this intervention.

## Why six readings settle the extension test

Consider any finite real displacement instrument with a self-adjoint generator K in the calibrated electric norm. The 16 observed coordinates form an orthonormal part of that instrument. The detector reports their projection P. Give both arms the same unobserved inputs and zero difference of the initial face quadrature. Write x for the launch difference and X for subsequent full differences. Assume the same free, time-independent recurrence as the [face step](../../../SPEC.md#electric-seams),

```
X₀ = x,    X₁ = x − Kx,    Xₙ₊₂ = (2I − K) Xₙ₊₁ − Xₙ.
```

Eliminating the other quadrature gives this recurrence with K = CCᵀ/9 for signed link-by-face incidence C on the three hexagons. The extension test leaves K and its dimension unknown. The observed return yₙ is xᵀXₙ/54 because x has only the six calibrated entries. The polynomial taking x to Xₙ has leading coefficient (−1)ⁿ. Inverting the resulting triangular system gives the moments xᵀKⁿx/54 in order

```
1, 37/54, 13/27, 757/2187, 1666/6561, 33590/177147, 76420/531441.
```

1. The three columns x, x−PX₁, PX₂−3PX₁+2x are the visible parts of x, Kx and K²x. Their measured Gram matrix equals 54 times the moment matrix with entry (i,j) given by moment i+j for i,j from 0 to 2. By reciprocity this is the **full** Gram matrix. The omitted components therefore have zero squared norm. Its determinant is 68/243. The three independent visible columns span exactly the three signed face loops, as checked by adjoining those loops to the matrix.
2. The three-face prediction is the polynomial p(t) = (9t−6)³−2(9t−6), from the surveyed three-by-three incidence Gram matrix. Testing the moments gives xᵀp(K)²x/54 = 0. In an orthonormal eigenbasis this is a sum of squares. Hence p(K)x = 0. The [Lean proof](Horizon.lean) checks the moment implication and reduction of every power to the first three. The recurrence therefore keeps the entire loop span inside the observed coordinates. Symmetry also excludes coupling from its orthogonal complement.
3. This determines every free response to a launch in that span. Using the resulting three-column map, the replay predicts all 96 link contrasts on six later appointments for the separate left winding. This is a cross-check on the same commissioned apparatus. The earlier two private records were known.

The inference uses exact model contrasts. It allows arbitrary invisible *uncoupled* modes. It excludes neither an effective bulk description within the measured degrees of freedom nor a different evolution with memory, nonreciprocal propagation, a changed norm or an additional excitation during launch.

## A return that only the sixth ring sum detects

Let G = CᵀC, z = G⁻¹(1,0,0)ᵀ and d = Cz. Test the symmetric matrix with visible block CCᵀ/9, off-diagonal column d and one extra diagonal entry 1. This is a passive comparison operator. Its Schur complement C(I/9−zzᵀ)Cᵀ is positive semidefinite since 9 zᵀz < 1. The visible norm is below one and the coupling norm is below one, so the full norm is below two, inside the stable range. The added coupling preserves every outward charge sum.

The launch is on the right. The extra coordinate is orthogonal to the launch and first generator image through d. It can receive a signal after three powers and send it back into the launch sum after six. The first two full link reports and the ring sums through five agree exactly. The sixth is 384775/531441, differing by **1/39366**. This proves minimality in appointment count for this fixed single-launch record menu. Earlier additional link readings or other launches could change the count. The comparison is a positive control for sensitivity, with no assertion that the extra oscillator is a radial photon.

An absolute error ε on each parked-subtracted seam contrast shifts a normalized sum by at most ε/3. At ε = 10⁻⁶ the sixth-reading intervals are disjoint. Inferring the polynomial square from *all* readings amplifies noise. The absolute filter coefficients sum to 148,234,788. Its error bound is 49.411596 at 10⁻⁶, wider than the control value 13.5. At 10⁻⁸ it is below 0.495. Exact closure uses the exact record. Finite precision alone cannot exclude arbitrarily small couplings.

## Which datum would identify the horizon?

[PR-207](../../../../../../docs/registers/OBSERVABLES.json#L14206) asks whether the calibrated area A of Level 202 equals the de Sitter horizon area of these observers. The [paper](../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L22) and [Lean theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32) require that equality. The [vacuum analysis](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L132) also needs a common stress reference. The ground used in the [pair echo](../vacuum_balance/README.md) is a field calibration. The [causal history](../comoving_echo/shared_order/de_sitter_clocks/README.md) admits distinct curvatures even with its elapsed readings. These inputs do not identify a round shell or a free ray through it.

Grant more to the observers as a geometric control. Suppose a group reporting to observer 0 can survey the intrinsic proper area S = 4πr² of a stationary round shell in that observer's regular static patch. Let k = Λ/3 and f = 1−kr² > 0, with c = 1. The static metric is

```
−f dt² + dr²/f + r² dΩ².
```

On the shell, in its own proper time dτ = √f dt, the metric is **−dτ² + r² dΩ² for every k**. Take two different curvatures, preserve the intrinsic preparations and apparatus and match the shell clock origins. Every conditional reading made solely with this intrinsic metric and the same local law then agrees. Induction on the records preserves even adaptively chosen comparisons. This statement covers neither a central-to-shell clock comparison nor accelerations relative to free fall. It proves the ambiguity on a specified interface. If the shell is timelike, its own static radius is strictly inside the horizon. The holographic identification concerns the *calibrated carrier* and the effective horizon, and need not put the observers on a null surface.

**One new scalar suffices after those calibrations.** For example, let 1597151114 and 1597151106 report to observer 0 after independently establishing that they lie a quarter great circle apart on the same surveyed shell. Let one send the other a tagged direct null ray through the interior. At reception measure m, the squared fraction of the ray's spatial momentum in the tangent plane. A local angular detector can read this fraction relative to the surveyed shell normal. It requires no synchronization with the emitter.

To derive the prediction, write Cartesian areal coordinates X = r n with unit vector n. The spatial metric has components gᵢⱼ = δᵢⱼ + k XᵢXⱼ/f. Its spatial connection has Γⁱⱼₗ = k Xⁱ gⱼₗ and Γⁱₜₜ = −k f Xⁱ. Along an affinely parametrized null geodesic the two terms in the spatial equation cancel by the null condition. Thus X travels on the straight chord. At a quarter circle its squared radial and tangential **coordinate** components are equal. Converting to proper spatial components multiplies only the radial square by 1/f. Consequently

```
m = f/(1+f),     S/A_horizon = kr² = (1−2m)/(1−m).
```

The held test is A(1−2m) = S(1−m). [Lean](Horizon.lean) checks cancellation given the geodesic equation, the component conversion and the inference A = 4π/k for nonzero k and r. The metric, physical bearing, independent area and quarter-circle geometry are hypotheses. For an illustrative S = A/4, the predicted m is 3/7 for the proposed horizon, 15/31 for four times its area and 1/2 for flat space. An uncertainty of 0.005 on m distinguishes all three with exact area and angle. These are calculated controls. No surveyed physical quarter circle or angle of incidence is claimed on the three faces.

**OW-28 stays Open.** The six records settle the extra-mode question on the named detector. The geometric implication would decide the horizon identity on a calibrated branch. Relating those records to the requisite observer geometry remains open.

## Reproduce

From the RER root with NumPy, SciPy, SymPy, pytest, the sibling Collider and the project Lean environment, run

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_identity
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_identity
python3 -B -m "$m.measure"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Horizon.lean")
```

To rebuild the common local survey first, add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` to the measurement command. The replay checks the saved receipt without rewriting it.
