# Can one optical ruler account for a field pulse and an echo?

**The pulse calibration would put the outer readers at least 2.71 counts away. Observer 84 resolves both returns by count four.** These readings rule out the proposed common radial ruler with nondecreasing cross section. The calculation uses neither a fitted radius nor a gravitational coupling. It tests the identification of a field response with a radial optical survey.

A second reading on the same cap **does** predict a source contrast. One launch gives the sign and size of a later difference of squares. Redistributing three spring weights reverses the sign while preserving the proposed ruler and the return counts.

[Readings](harmonic_probe.json) · [Replay](harmonic_probe.py) · [Independent checks](test_harmonic_probe.py) · [Harmonic survey for gravity](../row_26/volume_mass.md#exact-finite-comparison)

## 2a · Field measurements

Use the [Level 3 cap](../row_26/flux_pair.md#two-local-impulses), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. These are simulated follow-ups on archived wiring. Hold matter fixed and use the [registered free field](triangle_echo.md#one-clock-three-readings). Each station counts continuing records from a supplied alignment, one per field step. Take fresh terminal copies, retaining every outcome.

Observer 84 uses face 40. Its four neighbours 7, 39, 41, 47 have readers 87, 104, 344, 116 respectively. Readers 114 and 121 use exterior faces 33 and 49. A signed launch adds ±.1 times a potential profile with no raw flux change. Use the difference of the two means divided by .2. In coordinates divided by √18 the raw face flux p and potential differences obey

    p′ = p − Lq,    q′ = q + M⁻¹p′,    L = Cᵀ diag(w) C / 3,    M = 3 diag(area).

C is signed seam incidence. The registered weights w are one.

1. **Harmonic reading.** Set H to 1 on 40 and zero outside the five faces. Choose intermediate values to give zero signed flux there after one step. Equivalently solve the four middle rows of LH = 0. The block is strictly diagonally dominant. Freeze the chart solution (83,150,140,153)/607 before the trials. The impulse gives J = −LH. All four intermediate readings vanish and **K = −J₄₀ = 960/607**. This is the finite Dirichlet energy HᵀLH with unit boundary difference. The [volume comparison](../row_26/volume_mass.md) takes U = 1−H.
2. **Local kinetic readings.** Send only from 40. At count one the four signed fluxes are (2,1,1,2)/3. Divide each by its signed potential difference from a still blind neighbour, on seams 104, 435, 472, 176 oriented towards the middle potential. These differences are 2/63, 1/9, 1/9, 1/9. This [one-count calibration](../row_26/crossing_action.md#measure-the-coefficients-without-the-diagonal-echoes) gives Mᵢ = 21, 3, 3, 6. Thus **I = Σ MᵢHᵢ = 3531/607** on the four intermediate faces.
3. **Held returns.** Again send only from 40. On separate trials enable the [unit mirror](triangle_echo.md#one-clock-three-readings) at 33 or 49. It adds its raw flux to its potential coherently after each step. Subtract the disabled signed response. At 40 each difference is zero through count three, then (4/189)² or (1/21)². Each first echo is the square of the two-hop transmission by reciprocity. These mirror and launch operations are supplied and can do work.

## 2b · Can the observers agree on a radial geometry?

Try the following precise correspondence. The inner face and the exterior readers represent the boundaries of one annulus. In units of the inner clock let u be outward optical distance from 0 to d. Give the radial wave action the weight S(u)>0 multiplying both squared time derivative and squared optical gradient with opposite signs. For example a minimally coupled radial scalar in a static spherical metric with radial part N²(−dt²+du²) has S proportional to proper sphere area. The lapse cancels between volume and the inverse metric. A scalar on the optical spatial geometry instead uses optical area. Neither identification follows from a face label.

Require K and I above to measure the capacity and the first kinetic moment of that same radial action up to **one common gain**, with the four middle cells representing the full intervening region. Require prompt optical speed one in these units. This assumes a common sample conversion for the kinetic readings, the capacity and the echo. The harmonic profile has constant flux −S dH/du = K. Thus for harmonic level h increasing from the exterior towards the inner boundary and g(h) = S(u(h))/K,

    d = ∫₀¹ g(h) dh,     I/K = ∫₀ᵈ H S du / K = ∫₀¹ h g(h)² dh.

If S is nondecreasing outwards then g is nonincreasing. Therefore

    d² = 2∫₀¹ g(h) ∫₀ʰ g(v) dv dh ≥ 2 I/K = 7.35625.

Any reflected causal signal crossing the annulus twice takes at least 2d. The detected return by count four gives d ≤ 2 if the inner clock starts at emission and the terminal count bounds arrival from above. Additional nonnegative waits only strengthen this contradiction. Even allowing g(v) ≥ .545 g(h) for v < h would force d > 2. The test needs neither a synchronized remote reflection time nor identical angular paths.

**How large a calibration change would be needed?** For either propagation the optical first moment divided by optical capacity must be at most 2. The error budget below allows I as low as 3531/607 − .0007 and K as high as 960/607 + .000001. The receipt also allows 10⁻¹² for each displayed reading.

- **Rescaling.** If the optical quantities are aI and cK with positive gains, then a/c ≤ 2K/I < .5439. The kinetic gain must be less than **54.39%** of the capacity gain.
- **Omitted contributions.** Keep the common gain and the measured harmonic profile fixed. In the original units, completing the readings to I + ΔI and K + ΔK requires ΔK ≥ I/2 − K + ΔI/2. Even at ΔI = 0 the missing capacity must exceed 1.3266 units, or **83.88% of the measured K**. Adding a positive omitted kinetic moment alone increases the discrepancy.

These are necessary conditions for the two readings and the echo time. Constant S at d = 2 attains the moment inequality, with K = S/2 and I = S. Matching the full waveform or the total kinetic weight is a separate test. Extra paths that change H or the echo assignment require a fresh calibration.

**Control.** Drop the restriction on S. Set g = .1 except on an interval of width .12 where g² increases by (33/K−.01)/.12. Centre that interval at (I/K−.005)/(33/K−.01). This positive piecewise profile retains K, the total kinetic weight 33 and I, yet gives d ≈ 1.67003, so a prompt return falls in bin four. It tests the moment bound and the bin only. The sharply varying profile need not reproduce the waveforms. Finite graph fronts, a different radial assignment or a different relation between the kinetic and optical calibrations also remain possible.

## A signed prediction that survives the ruler failure

Use the [two source dipoles](../row_26/flux_pair.md) on the c5 vacuum. In addition to the probe, displace raw flux on 40,41,33,49 by x,−x,y,−y. Take x fairly ±1, hidden, with y=x or y=−x, independently of probe sign. All four driven areas are one. Each signed probe and mirror response above stays unchanged by linearity. Measure the **mean square of the joint reading** Hᵀp across the five faces, subtracting a matched blank with the same probe. The equal-time fluxes commute. Common quantum variance cancels and the hidden sign removes cross terms.

For the H launch, at counts zero and one the source shift of that joint reading is (1−H₄₁)x. After two steps its shift is ax+by. Indeed the source contribution is p₂ = p₀ − LM⁻¹p₀. Symmetry of L gives a prediction from the **first** probe reading alone,

    a = 1−H₄₁ + (J₄₀−J₄₁)/3,    b = (J₃₃−J₄₉)/3.

| Propagation | J₃₃ | J₄₉ | Excess at two, equal signs | Opposite signs | Difference 4ab |
|---|---:|---:|---:|---:|---:|
| Registered | .091159 | .129599 | .052607 | .065019 | −.012412 |
| Changed weights | .125343 | .095415 | .063580 | .053916 | +.009664 |

For the supplied control set w to 11/8 on seams 104 and 166 from 7 to 33, and 1/4 on seam 177 from 7 to 49. This preserves their total weight and the entire middle block. The returns change amplitude and retain count four. The extra signed exterior readings distinguish responses that the integrated calibration misses.

Allow 10⁻⁷ error per raw mean with the prescribed profiles fixed. Signed readings err by at most 10⁻⁶ and echoes by twice that. A threshold of .00001 separates the measured bins. Each kinetic weight errs by less than .0007, and so does I since the four H values sum to less than one. Even the lower distance bound exceeds 2.71. The error in predicted 4ab is below 10⁻⁶. An independent tolerance .0001 per excess square still resolves both signs. These are required resolutions with exact chart and drive calibration. There is no finite sampling claim.

The source changes the measured correlation. A source-induced change of travel time or light bearing is still unestablished. Using the harmonic inversion for gravity requires an independent optical survey and proper volumes on the same region, or a proved link to them.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.harmonic_probe"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_harmonic_probe"
~~~
