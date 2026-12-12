# A late receiver reconstructs a third reading

Observer 0 and a neighbour start listening long after a charge has gone around a hexagon. They know neither the launch time nor the waveform. **Nine consecutive readings on one private link and three on the other recover a unique three-site wave equation** in the tested optical class. It predicts all 30 withheld readings on the link between them. The receivers can recover the initial data for that equation from six private samples at a late checkpoint.

A three-site description does not identify three physical radii. Even if we grant the optical spacing and a free Maxwell multipole, flat space and different positive vacuum curvatures can give exactly the same response to **every** initial wave and subsequent drive. This requires different passive end responses. Equal responses at the two ends fail. One independent end calibration would break the ambiguity on this branch.

[Design](DESIGN.md) · [Late records](late.json) · [Inverse](inverse.py) · [Finite proofs](Late.lean) · [Conditional geometries](radial.json)

## The shared record

Use the [three elementary hexagons](../central_capacity/README.md) in the radius-7,904 and radius-3,000 Level 202 surveys. The respective manifest SHA-256 values of `20261203-electric-seams-v1` are `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` and `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These cuts agree on the same local enrolments. The charged winds and optical reception are commissioned comparisons.

Observer 0 (1597151118) reads its private link to 1597151119. Neighbour 1597151106 reads its link to 1597151107. They both read their shared link, with opposite signs. Each records the change of its outward electric reading from the preceding local appointment, in thirds. For a common orientation reverse the first private sign and use observer 0's side of the common link. Call these three channels right, left and middle. The channel names say nothing about where the observers are in a physical sky.

One charge at 1597151114 completes one positive winding. The second charge at 1597150784 stays home. The [earlier preparation](../horizon_identity/README.md) gives the stocks, six compensators, reference and signed exchanges. After 61 free comparisons the receivers retain increments for the next 30. The first retained increment gets local index zero. The count before that index stays out of the inverse. The [declared c3 calendar](../../../SPEC.md#declared-construction) aligns the two records by comparison labels. The exact electric update and the [Collider step](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/sphere_light/light.py#L530) agree within 10⁻¹². Observer 0's time origin remains its first home record. No absolute age or common proper clock is inferred.

## Reconstruction from the two ends

For a record r define Dr at index n as 2rₙ−rₙ₋₁−rₙ₊₁. Test a free wave Dy = Jy with three canonically normalized locations. J has diagonal a,b,c and adjacent entries −u,−v with u,v positive. The end gains can be any constant positive numbers. The earlier [return proof](../horizon_identity/Horizon.lean) supports dimension three on this launch interface. Here we test the stronger ordered nearest-neighbour interpretation. The two receivers identify the same appointments. They supply no intervening matrix or start signal.

From right readings 0 through 8 form the three rows (r, Dr, D²r) at indices 3, 4, 5. This matrix is invertible. Solve against −D³r for the lower coefficients of the monic cubic P with P(D)r = 0. Solve against the three left readings at those indices for the transfer Q with left = Q(D)r. The [receipt](late.json) gives

```
P(t) = t³ − 2t² + 106t/81 − 68/243
Q(t) = 81t² − 108t + 35.
```

Eliminating the other two readings gives the monic part T of Q and the factorization

```
T(t) = (t−a)(t−b) − u²
P(t) = (t−c)T(t) − v²(t−a).
```

Polynomial division first recovers c, v² and a. T then gives b and u². The [Lean calculation](Late.lean) checks the elimination and uniqueness for the observed coefficients. The recovered matrix has **a = b = c = 2/3 and u = v = 1/9**. The leading coefficient of Q times uv is the relative gain. It is one. Multiplying the private reports by seven and three returns the same matrix and gain ratio 3/7.

The right record gives the middle in its own gain units as (ar−Dr)/u. Applying the middle equation gives the left in the same units. Six right samples suffice for two consecutive complete vectors. Each next vector is twice the current vector minus the preceding one minus J times the current one. The same formula runs backward. The recovered vectors therefore give Cauchy data, the readings that determine the entire free history.

* In the first trial this predicts 30 middle, 21 unused right and 27 unused left readings. The other side of the common link confirms the middle sign. Each of the other eight allowed windings, including park, supplies its own six right samples. All 672 remaining readings agree with that same equation. These counts refer to correlated deterministic checks.
* The four single-writer arms recover the same matrix independently. Equal simultaneous turns give rank two, opposite turns rank one and park rank zero. Those records alone cannot identify the cubic. Advancing the left labels by one comparison spoils all 26 transfer checks. Even refitting Q on three of the shifted readings misses all 23 remaining checks.
* The short inverse is sensitive. For absolute error ε per increment, the fit matrix error in infinity norm is at most 21ε, and the two right-hand errors are at most 64ε and ε. For inverse norm η and solved column w, the coefficient error is at most ηε(d + 21‖w‖∞)/(1−21ηε), with d = 64 or 1 and positive denominator. Here η is about 15,508.2. Rational intervals through the divisions keep both squared couplings positive at 10⁻¹² and are inconclusive at 10⁻⁸.
* A [follow-up](CHECKS.md) uses the now disclosed middle readings. Put the vectors at 4, 13 and 26 into the columns of X. The measured matrix is (DX)X⁻¹. This retrospective choice minimizes ‖X⁻¹‖∞ over all triples of interior indices. With η = ‖X⁻¹‖∞ the entry error is at most (12 + 3‖J‖∞)εη/(1−3εη), since the errors on DX and X are bounded by 12ε and 3ε. At ε = 10⁻⁶ this gives **9.130 × 10⁻⁶**. The diagonal and the products of opposite entries survive arbitrary constant detector gains by diagonal similarity. The [numerical bounds](radial.json) use the reported units.

## Can this wave measure the proper area of a shell?

The [new CMB source paper](../../../../../../cosmology/oph_cosmology_finite_source_cmb_program.tex#L380) requires agreement of the effective reconstruction on overlapping measured records. The [inflation paper](../../../../../../cosmology/oph_inflation_without_inflaton_observer_screen_synchronization.tex#L416) keeps the radial interpretation separate. [RadialModeReadout](../../../../../../Lean/Geometry/RadialModeReadout.lean) also requires an identified physical endpoint and calibrated mode response. The calculation above supplies a shared optical equation. We now grant additional hypotheses and ask how far that equation can take the observers.

Consider a regular static vacuum with horizon radius R and areal radius r. Write f = 1−r²/R². In optical distance x from the centre, dr/dx = f, hence r = R tanh(x/R). The metric is f(−c²dt²+dx²)+r²dΩ² with t the central proper time. A source-free axial Maxwell multipole has angular potential L f/r² where L = ℓ(ℓ+1). To see this, write the angular vector potential as U(ct,x) times a divergence-free unit vector harmonic on the unit sphere. Its integrated squared angular curl is L by integration by parts. In the Maxwell action, the two derivative terms of U each cancel the factors f and r² in the volume element. The angular curl term retains f/r². The resulting one-dimensional action density is proportional to

```
(∂_{ct}U)² − (∂ₓU)² − L U²/[R sinh(x/R)]².
```

Test its centered finite differences on three uniformly spaced optical samples with pitch δ, time step Δt and the same kinetic normalization. The finite grid is a hypothesis. No continuum accuracy or identification of the recorded channel with a particular sky multipole follows from this calculation. The adjacent magnitude is (cΔt/δ)², so **δ = 3cΔt**. In units of this adjacent coefficient the measured diagonal is six everywhere.

Put h = δ/R, z = x/δ and S(z) = sinh(hz)/h with flat limit z. S is the optical circumference radius in pitches. The proper areal radius in pitches is S/√(1+h²S²). The middle diagonal is 2 + L/S₂², so **S₂ = √L/2**. Let s₁ and s₃ be the extra restoring forces per unit displacement at the two ends in units of the neighbouring coupling. Each end has one neighbour, giving

```
1 + L/S₁² + s₁ = 6,       1 + L/S₃² + s₃ = 6.
```

Equal end responses fail since S₁ < S₃. With unknown passive responses sᵢ ≥ 0 the inner end needs S₁/S₂ ≥ 2/√5. But S(z−1)/S(z) < exp(−h) for z > 1, including flat space by the limit. This proves **h < ½ log(5/4) = 0.111572…**. Even at h = 0 the condition requires √L/2 ≥ 5+2√5, hence ℓ ≥ 19.

### Exact ambiguity of the entire optical comparison

Fix ℓ = 24 as an illustrative control. For each h choose z₂ = asinh(hS₂)/h, z₁ = z₂−1 and z₃ = z₂+1. The limiting flat construction uses z₂ = S₂. Compute the end terms from the equations above. For 0 ≤ h ≤ 1/20,

```
S₁/S₂ = cosh h − √(h² + 1/S₂²) sinh(h)/h
       ≥ 1 − √(1/400 + 1/150)/(1−1/400) > 2/√5.
```

The lower bound uses the positive series for sinh. Both end terms are passive throughout. These are different candidate explanations of the same detector, with the supports supplied separately in each. The resulting matrix J is **identical**. For any initial two vectors and any common later drive, induction gives identical optical records, even if each drive is chosen from the preceding comparisons. This is an equality of complete transfer maps on this interface. It does not rely on the finite precision or short duration of one pulse.

| Assumed pitch / horizon radius | Inner restoring term | Outer restoring term | Both passive |
|---|---:|---:|---|
| Flat limit | 0.25710831 | 1.58109718 | Yes |
| 0.05 | 0.12118768 | 1.67630846 | Yes |
| 0.25 | −1.82303158 | 2.62274891 | No |

The [220-digit calculation](radial.py) includes the proposed Level 202 value and a fourfold horizon area. With one Planck time per **central** step, the proposed h is 2.89687 × 10⁻⁶¹. The inner restoring term differs from flat by 4.88649 × 10⁻¹²⁰. These estimates use the [declared area](../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L22). Neither restoring term is measured separately by this comparison.

### Which comparison would decide?

* **One extra scalar for a known multipole.** Independently measure the inner restoring response, keeping the angular potential unchanged. This fixes S₁. With S₂ already known the pitch equation is ∫ from S₁ to S₂ of (1+h²s²)⁻¹ᐟ² ds = 1. The integral strictly decreases for increasing nonnegative h. Thus there is at most one answer. A measured separation inconsistent with this equation rejects the interpretation.
* **A second angular channel on the same grid.** With two independently distinguished multipoles, identical supports and the same spacing, the diagonal differences dᵢ in coupling units equal (L′−L)/Sᵢ². For L′ > L, set uᵢ = 1/√dᵢ. Then (u₁+u₃)/(2u₂) = cosh h. The scale, both supports and the angular gap cancel. This is a held comparison, and the tests check its algebra on synthetic controls. Changing the winding on the measured channel leaves the diagonal unchanged. It supplies no second angular response.

If the reporters are also identified as physical stationary clocks at distinct radii, their proper rates relative to t must be 1/√(1+h²Sᵢ²). A common optical appointment is compatible with different local elapsed times. Identifying equal record counts with equal proper durations **and** the same central time interval at both radii would force h = 0. The ambiguity above concerns virtual optical samples decoded from the histories. It does not posit unequal elapsed times on a pair already measured to have equal proper rates. At the nominal h the predicted outer-to-inner clock deficit is 2.06 × 10⁻¹²⁰.

**OW-28 remains Open.** With the clock, radial and vacuum identifications established, h would give H = h/(3Δt), and the [horizon test](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32) would compare 4πδ²/h² with the calibrated carrier area. The two observers can already predict their shared channel from private records. An observational identification of that channel with a separated Maxwell multipole, the central proper-time calibration and an independent radial comparison remain open. No horizon rate has been fitted.

### How accurate would a second angular reading have to be?

A [separate calculation](resolution.py) uses private samples 11 through 19 and 14 through 16 of the four full-rank launches. Reconstruct each transfer separately. **All six pairs of launches give (0,0,0) for the diagonal gaps.** The inverse square roots are undefined. This is no measurement of zero curvature. The winding changes the excitation of the same channel. Reversing one winding simply reverses the signal, so the six comparisons are dependent. [Measured gaps and sensitivity controls](resolution.json)

Suppose a second angular mode really can be resolved in the same optical comparison. Allow a common positive gain in the three diagonal gaps and an arbitrary relative error of at most e on each individual gap after subtraction. The gain cancels. For C = cosh h the measured contrast belongs to [C/r, Cr] where r = √((1+e)/(1−e)). The extremes occur when the two outside gaps share one extreme error and the middle has the opposite error. All intermediate values are attainable by continuity.

For a comparison of two specified radii with contrasts A > B, the two intervals are disjoint exactly when **e < (A−B)/(A+B)**. At fixed pitch, quadrupling the area halves h. With u = cosh(h/2) and k = (1+e)/(1−e), separation requires 2u² − ku − 1 > 0. The [finite algebra](Precision.lean) checks cancellation, separation and the reduction of this inequality. The numerical calculation uses 230 decimal digits and positive half-angle products for the small differences.

| Synthetic clock setting, ℓ = 24 and 25 | C − 1 | Relative gap error required against flat | Against four times the area |
| --- | ---: | ---: | ---: |
| Level 202, one Planck time per central step | 4.196 × 10⁻¹²² | below 2.098 × 10⁻¹²² | below 1.573 × 10⁻¹²² |
| Optical pitch 0.05 of the horizon radius | 0.0012503 | below 0.0006247 | below 0.0004685 |

The table rounds thresholds. At one part in 100,000 on the **differences**, the pitch would have to exceed approximately 0.00730301 of the proposed radius for this statistic to distinguish the fourfold area. This is a design constraint for an equally spaced optical grid. The larger spacing is a synthetic control. Neither spacing, a shared boundary calibration nor a second angular channel has been established by these windings. The earlier absolute error estimate on entries does not certify this relative accuracy.

## Reproduction

From RER with a sibling Collider checkout, NumPy, SciPy, SymPy, mpmath, pytest and the project Lean environment, run

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.late_inverse
d=model/candidate_laws/reciprocal_seam/openwave/row_28/late_inverse
python3 -B -m "$m.inverse"
python3 -B "$d/radial.py"
python3 -B -m "$m.resolution" --check
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Late.lean" && lake env lean -DwarningAsError=true "../$d/Precision.lean")
```

Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` to the first Python command to rebuild both surveys. The default commands check the deposited readings without changing them.
