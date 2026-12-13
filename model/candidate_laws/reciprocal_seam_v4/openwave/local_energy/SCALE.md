# Can the same clock calibrate the charged line and the two complete sources?

**Yes, in phase units per matched count, with a calibrated field pulse.** Observer 0 measures the effect of the pulse on 0–3. Holders 16 and 12 report a transfer and a sign. Together these determine both coefficients of the registered release generator without choosing its shortest phase branch. They predict the timing response on 100–103 and a new interference measurement on the two complete ten-holder preparations.

[Calculation](scale.py) · [Readings](scale.json) · [Checks](test_scale.py) · [Registered v4](../../SPEC.md) · [Previous calibration](../../research/common_source/README.md) · [Row 15](../row_15/README.md) · [Row 23](../row_23/README.md)

Each holder counts continuing records from its own preparation. The comparison assumes equal counts, the same electric units and one inherited field step per count. The field, isolated contact and complete-source trials are on separate copies. They use no simultaneous circuit release. The pulse and the terminal comparison of the two sources are supplied instruments. Both coefficients under test are declarations of this model. These simulations check what would identify them.

An [independent two-setting test](BRANCH.md) also fixes the phase branch on exact registered probabilities without a field kick. This permits testing the shared scale by holding out the field response.

## One response and one transfer

Start with the [calibrated field matrix](../../research/observer_clock/ACTION.md#2-a-discrete-field-action-and-its-independent-recovery) K = h² C A⁻¹ Cᵀ. On R = 0–3 apply exp(−iη E_R) before one free count, using η = ±1/4 radians per electric unit. The c4 bracket gives a face flux shift −κη C_R. This pulse preserves charge and needs an independently calibrated phase per unit of electric reading. It leaves the initial electric mean unchanged.

Take the negative-setting reading minus the positive-setting reading and divide by two. At any seam j the result is

    yⱼ = h κ |η| (C A⁻¹ Cᵀ)ⱼR = |η| KⱼR / (2χ),    χ = h/(2κ).

This works for any common input with finite means. Observer 0 gets y_R = 1.060344828 with K_RR = .078544061. Hence χ = 1/108. All remaining responses agree with that coefficient. A pulse on the bridge 0–16 gives zero and cannot calibrate it.

Now use one [detuned transfer](../../research/contact_price/README.md) from a colour at 12 into a vacancy at 16 with initial internal reading zero and fixed exterior. The link square increases by one on transfer. At count one, on separate copies, the holders obtain transfer frequency p = .499996272 and odd exchange frequency o = .497052708. Conservation of the fixed contact generator gives χ p = g(1−2o). Thus g = .785398163. This inference assumes that the field and bridge share χ, including the parent's extension of the electric price to bridges. It does not follow from propagation on a bridge.

**Control for a hidden phase turn.** Put w² = g² + χ²/4. Multiplying both coefficients by s = 1 + π/w ≈ 4.999931 adds π to w while keeping the rotation axis fixed. At every integer count the two-word unitaries then differ by a scalar. No comparison on that contact alone sees this change. Keeping the declared relation between χ and κ would change the pulse result to .212071913. If the pulse strength were also unknown, multiplying it by s could hide this difference again.

## What a frequency measures

In the [Level 3 visitor trial](../../research/scale/README.md) on 100–103, the two settings have opposite electric differences of magnitude 3χ. Hence the charged line and the half setting for the geometric distribution of exposure ages are

    θ = 2√(g² + (3χ/2)²),    r_half = 2 |sin(θ/2)|.

The predictions 1.571041917 radians per count and 1.414387210 agree with the independent terminal calculation within 10⁻¹². With K and the phase pulse exact and absolute errors up to 10⁻⁶ each on y_R, p and o, interval division gives .7851294 < g < .7856671. The resulting half setting lies between 1.414007 and 1.414768. The known settings 1.4 and 1.44 still straddle it. This is a scale in a timing apparatus. The same interaction coefficient produces the whole response.

The field gives a second caution about energy. For each [free line](../joint_field/LINES.md), let λ be the eigenvalue of K, ω = arccos(1−λ/2), and Y its unit electric projection. The [c5 vacuum](../joint_field/ACTION.md#two-ways-of-calculating-the-same-readings) predicts

    Var Y = √(λ/(1−λ/4))/(4χ).

The calculation independently projects the c5 preparation onto all 26 calibrated axes. One variance would give χ if that preparation were guaranteed. With the bracket divided by s, a stationary Gaussian mixture of mean occupation (s−1)/2 per mode restores all the original symmetrized electric covariances. The [test](test_scale.py) checks a five-count comparison. The signed pulse distinguishes the two brackets even in this case.

As a conditional calibration consider a one-quantum addition on a single axis. The harmonic oscillator raises each of the three stationary electric second moments by 2 Var Y. In the [three-acquisition energy identity](../joint_field/ENERGY.md) this gives

    χ ΔQ = 2χ Var Y [4−(2−λ)²]/(2λ) = sin ω.

The phase gap of the free step is ω modulo 2π. Thus even after fixing χ, converting the quadratic gap to the smallest positive phase gap requires ω/sin ω, ranging from 1.022681 to 1.192141 on this chart. The four columns of `field.lines` give ω, variance, quadratic gap and this ratio. A one-quantum preparation is hypothetical here. No work transfer or preferred physical energy follows from assigning the phase gap. The variation of this ratio with scale would survive a fixed interaction price.

## One phase for the complete ten, with an exact companion subtraction

Use the [signed ten-holder preparation](../../research/contact_price/release.py) from 1557806147 to 1557806862. Start with zero incoming field. Call the two normalized alternatives N and P, including their respective upper and lower companions. Both have six colours, two uppers and two lowers. Let Y interchange upper and lower everywhere while reassigning all internal electric readings by the cumulative charges. The fixed exterior agrees. This is an involution on the balanced sector and Y N = P.

Use the first registered matching, cuts 7 and 3 counted from one. The companion stays parked. Call one count U. Supply coherent preparations (N + P)/√2 and (N − i P)/√2 on fresh copies, with no record distinguishing their alternatives. The holders compare the sign of Y at count one, including every electric change. This is a collective interference detector. Its implementation and phase reference are additional assumptions. Each separate arm gives zero mean sign because Y changes the parked companion. Thus the two sign means give the real and imaginary parts of

    Z = ⟨U N | Y | U P⟩.

The prediction uses 81 charge patterns per source. On a disjoint matching the unordered labels of each active pair stay fixed. A colour-colour rotation on such a pair acts alike in both arms, commutes with the remaining operations and cancels from this overlap. Other exchanges preserve colour order. The calculation keeps the signed charge-pattern amplitudes and evaluates each two-word exponential. A separate replay retains all 113,400 colour-resolved words and computes the two positive-sign frequencies directly.

| Comparison | Real sign mean | Imaginary sign mean |
|---|---:|---:|
| Prediction from the field and bridge | .959703891 | −.192871348 |
| Complete word calculation | .959703891 | −.192871348 |
| Extra phase turn on the calibration contact | .487994134 | −.485999124 |
| Mark which source was prepared | 0 | 0 |

The visibility is .978893 and the phase is −.198328 radians. The ninth cut reads zero on N and +3 on P throughout this count. Its exact contribution to the phase is −9χ = −1/12. Multiply Z by exp(9iχ) to remove it. The remaining phase **−.114994 radians** agrees with recomputing the overlap using only the eight internal electric cuts. This removes the specified electric contribution of the parked companion. An unmeasured portable price of that companion remains possible. The nonunit visibility also warns against identifying the interference phase with a single energy eigenvalue.

With the same input error as above, use the largest deviations δχ and δg in the recovered intervals. Each of nine link squares is at most 36 and each of two exchange terms has norm at most two before weighting. The unitary difference bound integrated over one count gives at most 2(324δχ + 4δg) < .002157 in either component of Z, including both arms. This covers calibration propagation alone. Detector precision, sampling, phase-setting and matching errors would be additional.

## What still needs a measurement

Adding b per occupied seat and a per upper changes the complete generator by the same 10b + 2a in both arms. Even this phase-sensitive test loses that common contribution. The assigned separate nines would shift by 9b + a and 9b + 2a. A distinct rest reference such as a calibrated recoil measurement of an identified persistent body is still needed. The charged line above belongs to a prepared transfer. An intrinsic change of the interaction and its onset from the lightest charged excitation remain open. This comparison supplies neither a conversion to seconds or MeV nor a new grade.

## Replay

The archives supply the wiring for new simulated trials. Release `20261203-electric-seams-v1`, seed 2026120113, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, Level 3 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The ten use the existing `level202-r7904` path with manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From RER omit `--mounted` to use the deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.scale --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/test_scale.py
