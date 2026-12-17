# Can six surface settings fix the sign of curvature?

**Fifteen signed correlations fix a curvature scale on the scalar prescription.** A reader given only these numbers can locate two further settings from five comparisons each and predict their mutual reading. On the prepared v4 guides the inferred scale is within .000055 of +1. Removing the gain detectors gives .000548. Both experiments use the same delays.

[Instrument and reader](six_cuts.py) · [Measurements](six_cuts.json) · [Independent checks](test_six_cuts.py) · [Scalar construction](../../openwave/row_28/current_field.md)

The [surface interval identities](InsideSky.lean), [guide sums](../../openwave/row_28/GuideCurrent.lean) and [affine calibration](../../openwave/row_28/AffinePatch.lean) give parts of the argument. The six-cut dimension proof below uses elementary matrix elimination. [Clocks and echoes](CapEcho.lean) give a separate test of a physical interpretation.

## 2a · What the observers record

Use release `20261203-electric-seams-v1`, [run level202-r13952](../../openwave/slice202/receipts/level202-r13952/manifest.json), seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Group 4077605815 gives the six [homes and contact order](../../openwave/row_26/member_duration.json). The release supplies placement. Reports, triggers and guide signs are simulated follow-ups at Born frequencies, in incoming fields 0 and −1. This preparation is separate from the nine-station experiment on the radius-3000 run.

* Homes 1359201938, 1359201950 and 1359203431 report the words 0, 70, 350 and 770. The [local calibration](../../openwave/row_28/local_gain.md) gives four means (m,r). A cut is one list of requested delays m − r·n across angular directions n. For settings i from 0 to 7 aim at m=(3+2i)/20. Take 20r in order as 0, e₁, e₂, e₃, 0, −e₁, −e₁/2, 0. The reader receives none of these settings.
* Follow the [surface instrument](../../openwave/row_28/surface_readout.md) with 1024 sweeps per delay, 16 Gauss–Legendre latitudes and 32 longitudes. Each guide sweep costs two continuing records. Use one common rounding offset within a direction. Holders at the four central taps on each of two prepared colour paths record the signs that give the ordered return. An independent [six-return trigger](../../openwave/row_28/return_limit.md) supplies twice the odd rate at each end, with each return capped at 256 sweeps. Timeouts count as zero. The released paths, exterior, timing conversion, angular correspondence and gain choice are supplied.
* Let W be the real part of the angular mean of the smoothed return, multiplied by π times 1024² and the two trigger gains. The [detector](../../openwave/row_28/surface_readout.py) uses no distance formula. All 28 distinct pairs are strictly timelike in the proposed description. The reader sets Dᵢⱼ=1/Wᵢⱼ off the diagonal and Dᵢᵢ=0 by the chord convention. These are signed squared chords in the unit of the calibrated kernel. They need a separate clock comparison to give proper durations.

## 2b · Six cuts and the two further predictions

Take S=(0,1,2,3,4,7). In a four-dimensional de Sitter reading the unit embedding vectors X have Lorentz products Gᵢⱼ=1−κDᵢⱼ/2 for positive curvature κ. If D on S is invertible, a null vector of G on S must be proportional to D⁻¹1. Therefore

    κ = 2 · 1ᵀ D⁻¹ 1      on S.

**Why three spatial directions?** The six-cut D has two positive and four negative eigenvalues in both experiments. Call the displayed value κ★. For any proposed k>0 form the bordered matrix

    [ −kD/2    1 ]
    [    1ᵀ   −1 ].

Eliminating its last entry gives G(k)=11ᵀ−kD/2 plus one negative direction. Eliminating the first six gives four positive and two negative directions plus the scalar κ★/k−1. Hence G(k) has five positive eigenvalues and one negative for 0<k<κ★, four positive and two negative for k>κ★, and four positive, one negative and one zero at equality. In the class of de Sitter embeddings with one time dimension, κ★ is the largest allowed curvature. It alone attains the minimum of **three spatial dimensions**. Smaller positive curvatures fit the six in a higher dimension. This argument tests the class selected by the chord prescription.

The corresponding flat and anti-de Sitter chord models each need at least four spatial directions. In the flat case, −D/2 on coefficients summing to zero gives the Gram of differences. Its normal −2D⁻¹1 has squared norm −κ★, leaving four positive and one negative directions on that subspace. For k<0 the bordered calculation gives G(k) two positive and four negative eigenvalues. Its normalization reverses the ambient sign, so four spatial axes are necessary. This comparison concerns embedding chords, without a restriction on the lift of anti-de Sitter time.

At equality, use a nonsingular five-cut basis B. Signed factorization realizes the six vectors on the unit hyperboloid. Matching five independent vectors fixes the Lorentz change of frame. With only five cuts and nonsingular G, small changes of κ preserve inertia. The sixth is necessary for this rank test when no further locations or clocks are given.

For any two extra cuts i and j, predict the product Pᵢⱼ=Gᵢᴮ Gᴮᴮ⁻¹ Gᴮⱼ. Demand Pᵢᵢ=1 as well. Each of two bases makes this test on the same records. Neither uses D₅₆ to predict it. The two bases check consistency within the survey. They do not establish that unrelated receivers have observed the same physical events.

| Field | κ | Basis | Largest absolute product error | Predicted D₅₆ | Observed D₅₆ |
|---|---:|---|---:|---:|---:|
| 0 | 1.00005414 | 01234 | .00001819 | −.01920752 | −.01922679 |
| 0 | 1.00005414 | 01237 | .00000713 | −.01922219 | −.01922679 |
| −1 | 1.00005385 | 01234 | .00001819 | −.01920752 | −.01922680 |
| −1 | 1.00005385 | 01237 | .00000713 | −.01922219 | −.01922680 |

**What fixes the sign?** In the limiting scalar formula write η=diag(−1,1,1,1), x=(m,r), Q=xᵀηx. Then Dᵢⱼ=Q(xᵢ−xⱼ)/(AᵢAⱼ). The six rows Mᵢ=(1,xᵢᵀ,Qᵢ)/Aᵢ give D=M H Mᵀ where H interchanges the first and last coordinates and has middle block −2η. For A=a+bᵀx+cQ, M(a,b,c)ᵀ=1 gives κ=4ac−bᵀηb. This includes the [affine gain](../../openwave/row_28/affine_patch.md) at c=0 and gives +1 for A=m. For a further cut the same law requires Dᵢₛ Dₛₛ⁻¹1=1. A gain containing cQ can satisfy this test. The correlations alone do not select the centred gain.

**Recovering the view from inside.** Let δ be the largest absolute entry of P−G. Divide every Pᵢⱼ by √(PᵢᵢPⱼⱼ) to get an exact unit hyperboloid Gram L. The correction relative to G is bounded by δ(1+max|Gᵢⱼ|)/(1−δ) for δ<1. The largest actual difference here is below .000021. Choose 0 as origin and 7 earlier on its central geodesic. For q=L₀₇ set

    1/uᵢ = Lᵢ₀ − (qLᵢ₀ − Lᵢ₇)/√(q²−1),
    |yᵢ−yⱼ|² = (uᵢ−uⱼ)² + 2uᵢuⱼ(1−Lᵢⱼ).

The first expression pairs Xᵢ with the null vector X₀−(qX₀−X₇)/√(q²−1). This fixes the flat slicing and scale. With metric (−du²+|dy|²)/(κu²), fixed y separations grow exponentially in −log u. The eight delay ratios u agree with mᵢ/m₀ within .00054. The recovered spatial squares agree with |rᵢ−rⱼ|²/m₀² within .00032. Their Gram centred on 0 has three eigenvalues above .11, all others below 10⁻¹¹ in magnitude. The assigned orientation, event interpretation and physical clock need independent checks. This recovers the preparation chart. It supplies no observation of comoving matter or gravitational response.

**Controls and accuracy.** Reversing one bearing convention gives D₅₆ near −.00896. Multiplying each gain by 1+10|r|² gives positive κ near .90349 but product errors above .004 for both bases. Unit triggers target the flat limit. The finite residuals include the guide, angular and timing approximations. The simulation does not give an exact constant-curvature fit.

Allow a further absolute error ε=10⁻⁹ per D, including calibration. This is a resolution requirement. An error below 5×10⁻¹¹ on W suffices here since |W|>.25. On six cuts let v=D⁻¹1 and σ be the smallest singular value. The inverse perturbation identity gives |Δκ| ≤ 10ε‖v‖²/(1−5ε/σ), below 8×10⁻⁸. Bound the eight-cut Gram perturbation in operator norm by E, seven times the worst entry bound. For i outside B set zᵢ=eᵢ−Σⱼ∈ᴮ(Gᴮᴮ⁻¹Gᴮᵢ)ⱼ eⱼ. In this basis the anchor cross terms vanish. The direct residual perturbation costs at most E‖zᵢ‖‖zⱼ‖. Subtracting the perturbed anchor projection adds at most E²‖zᵢ‖‖zⱼ‖/(σᴮ−E), where σᴮ is the least singular value of Gᴮᴮ. The sum is below .000004. These bounds concern the reader at fixed experimental design. They do not bound the continuum approximation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.six_cuts"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_six_cuts"
~~~

## Three comparisons for time and expansion

**2a · Can the same records give a curvature and a duration?** Use the three central settings 7, 4, 0 of group 4077605815 from the release above. They are separate preparations. The mean delays are .85, .55 and .15. The four word rates measure their ratios. Twice the odd frequency on the capped six-return instrument gives an inverse scale \(W\). The same uniform component gives zero, so the calibrated reading is proportional to the mean delay. A constant trigger leaves the optical intervals unchanged and yields zero expansion. This is a choice of instrument that another measurement must justify.

In a spatially flat comoving interpretation with conformal time \(t\), \(d\tau=dt/W\). Suppose \(W\) is convex or concave across the three marks. If both measured drops divided by their optical gaps equal the same \(H>0\), the scale is affine in inverse units and \(T_{ij}=\ln(W_i/W_j)/H\). [Proposition N.171](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=385) bounds the error. Without the shape condition a smooth change between marks can alter the duration. With constant curvature and three marks on one timelike geodesic, [N.172](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=386) gives a second route from three chord lengths. [Lean identities](JointTime.lean) check the algebra. The two routes use common readings.

At 1,000 sweeps per optical unit the two adjacent gaps add to the third within \(10^{-11}\) at the calculated centres. The fitted durations in these units are .435337, 1.299339 and 1.734676. The two field settings give curvatures .99991358 and .99991329. The departures from the line are bounded by \(4.71\times10^{-9}\) with the stated gain and sign allowances. These numbers describe the central settings under the supplied scale and geodesic hypotheses. They do not test whether consecutive writes have these durations.

**Is testing acceleration easier?** Under the provisional clock identification \(k=1/W\), the two successive rate ratios obey \(1<r<8/5\) and \(s>3\). The second optical lag is less than twice the first, including the [error allowances](test_sky_acceleration.py). Thus \(s>r^2\) and \(v<2u\). The [Lean inequality](JointTime.lean) gives \(\ln(r)/u < \ln(s)/v\) with central values 1.4511 and 3.2482. Proposition N.176 gives the [acceleration implication](RECONSTRUCTION.md#which-measurements-make-observers-infer-acceleration). This step uses no constant curvature or convexity assumption. Using a gain as a clock and spectral standard on a continuous observer history remains an open premise.

**2b · Can the second group confirm a common modular conversion?** The [longer v4 guide returns](joint_time_signs.json) give one fixed algebra at A for each window. B measures two moved probes. The ratio of their integrated responses, divided by its value at rest, is \(e^{-2\pi s}\) in the current limit by [N.173](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=387). Match the measured ratio to the word comparison without using the fitted durations. The comparison uses the same six homes and the same central settings in both preparations.

| Interval | Cells at resolution 1/1024 | Possible duration per modular unit with interpolation bounds |
| --- | ---: | ---: |
| 7 to 4 | 71–72 | 6.27064–6.27459 |
| 4 to 0 | 211–212 | 6.27974–6.28537 |
| 7 to 0 | 282–283 | 6.28135–6.28922 |

The columns use the 2,560-sample window. Grid cells alone allow a common conversion of 6.277. Bounding continuous crossings between samples excludes every common conversion on this instrument for each of 320, 640, 1,280 and 2,560 samples. The [calculation](joint_time.py) bounds the curvature of each finite exponential sum on every grid cell and propagates errors of \(10^{-15}\) per home sign probability, \(10^{-12}\) per remote probability and \(10^{-9}\) per word and gain. These are numerical tolerances on simulated probabilities. The [independent check](joint_time_check.py) uses the guide’s momentum integral and a different matrix factorization. The three crossings disagree with addition by .000230 modular units.

**Scope.** An actual receiver would need to encounter the three comparison marks on its own history and measure the clock on that same history. The exact limiting calibration depends on that identification. The finite failure concerns the specified guide, detector and resolutions. The [astronomical comparison](RECONSTRUCTION.md#which-measurements-make-observers-infer-acceleration) needs only dimensionless ratios and admits varying expansion rates.

[Results](joint_time.json) · [Independent numbers](joint_time_check.json) · [Checks](test_joint_time.py) · [Four actual marks](BIRTH.md#clocks-and-motion-at-the-two-ends)
