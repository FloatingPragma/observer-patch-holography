# Can clocks separate an ordinary source from Λ without a sphere survey?

**Three supported clocks and one radial echo suffice on a qualified static spherical exterior** if the observers can change the complete mass in equal steps. The clock ratios recover the unknown ratios of the radii. One receiver times an echo to fix the absolute scale. Neither an area survey, a calibrated source mass unit, a value of G nor a horizon census enters this inference.

The Level 202 [R–B–A–L comparison](../lapse_line/README.md) gives a bound even with an unknown nonnegative ordinary source. Under the radial interpretation below, the vacuum rate cannot exceed **0.050528 per B hand radian**. At fixed positive source mass, both zero and a positive vacuum rate of **0.005** reproduce all 36 elapsed-time intervals used here. The source changes needed to separate them remain unestablished. This is a test of one reading of these simulated clocks. **OW-28 stays open.**

[Receipt](record.json) · [Recovery and controls](read.py) · [Tests](test_read.py) · [Scalar proofs](SourceClocks.lean)

## One stationary preparation on Level 202

Use the [prior clock records](../lapse_line/readings.json) on these ports in order.

| Station | Home | Peer |
| --- | ---: | ---: |
| R | 1597151114 | 1597151117 |
| B, observer 0 | 1597151118 | 1597151113 |
| A | 1597151106 | 1597150785 |
| L | 1597150784 | 1597151104 |

On matched copies each caller times both a prompt reply and a delayed reply. The remote station also measures its own wait. The two home durations differ by the remote wait times the ratio of the home clock rate to the remote rate. This uses matched stationary transfers with equal flight delays on both copies. The half prompt duration supplies a radar distance under the additional assumption of prompt direct light. The clock conversion to proper time must be common or independently corrected. No clocks share a time origin.

The ordered line was known before this calculation. It is a **conditional radial interpretation of four stations**, including the placement of B between R and L. Adding the fifth station already fails the [joint direct-ray test](../lapse_line/README.md#can-e-supply-another-direction). The aperture, markers, controlled exchange duty, measured hands and their statistical assumptions are those of the earlier comparison. No archived release of a gravitating mass or new samples enter here.

### A bound with ordinary matter inside

Use c = 1 with one unit of proper time equal to one calibrated B hand radian. The [static exterior argument](../../experiments/static_exterior/README.md) on the [constant vacuum branch](../parity_lapse/README.md#which-implication-would-suffice) gives

    f(r) = 1 − 2μ/r − λr² > 0,      λ = Λ/3,
    ds² = −f dt² + dr²/f + r² dΩ².

Here μ is the complete spherical source mass in length units, constant in each exterior. The equation presumes the same vacuum reference through the region and no other exterior stress. The normalized inverse lapse is F = √(f_B/f). Let w = log F. Use the signed radial optical coordinate x with B at zero and dx/dr = ±√f_B/f. A prompt round trip on B's clock to a station at x takes 2|x|. Differentiating along this line gives

    w′ = ∓ f′(r)/(2√f_B),
    w″ = −f f″(r)/(2f_B) = (λ + 2μ/r³)/F².

This is a radial statement. An arbitrary bent path does not give this second derivative. Take λ, μ ≥ 0. Then w is convex and F is bounded by the larger endpoint value M. Write x_R = −a, x_L = b. On both sides w″ ≥ k = λ/M². On the smaller-radius side this improves to k+h with h = 2μ/(r_B³ M²). If μ = 0 the bound uses only k and applies also across a regular centre.

For example, if the left is the smaller-radius side, subtract (k+h)x²/2 on the left and kx²/2 on the right. The residual has a continuous first derivative at zero and is convex on every segment. Its value at zero is at most the linear interpolation between the endpoints. Interchanging sides exchanges the weights a and b. Either way,

    λ + [min(a,b)/(a+b)] · 2μ/r_B³ ≤ 2M² [w_R/a + w_L/b]/(a+b).

The same inequality can be used with a certified proper-time calibration independently of any postulated map from the screen to a horizon. The replay rechecks all the input hands, marker signs and the [original analysis](../lapse_line/read.py), then retains these outward boxes.

| Quantity | Bound |
| --- | ---: |
| a | 0.99658 to 1.0035 |
| b | 1.99684 to 2.0037 |
| F_R − 1 | ≤ 0.0024641 |
| F_L − 1 | ≤ 0.0026527 |

Use log F ≤ F−1 with each positive upper endpoint, M ≤ 1.0026527 and min(a,b)/(a+b) > 0.33. Thus

    λ + 0.33 · 2μ/r_B³ ≤ 0.002553065.

The simultaneous 99% coverage concerns the original 1,080 virtual count banks and specified model of the hands. Geometry, clock universality, prompt paths and spherical stationarity are assumptions. For a conversion T seconds per radian, λ here means c²ΛT²/3. The rate bound is far above the [conditional Level 202 rate](../static_cap/README.md) of about 9.66 × 10⁻⁶² per Planck time if one radian is assigned one Planck time.

### Two compatible exteriors at the same ordinary mass

Set r_R,r_B,r_A,r_L to 4,5,6,7 and 2μ = 0.001 as a control. Compare λ = 0 and λ = 1/40,000. For each of twelve ordered pairs the calculated home, remote and delayed times are

    Pᵢⱼ = 2√fᵢ ∫ dr/f,      Dⱼ = 8,      Wᵢⱼ = Pᵢⱼ + 8√(fᵢ/fⱼ),

where the integral is between the smaller and larger radii. Every calculated time lies inside its corresponding hand interval, with minimum clearances above 0.004392 and 0.000425 radians respectively. The comparison uses interval membership, without a likelihood claim or a statement that the exact, unrounded time distributions coincide. A flat control also passes. Changing λ to 0.01 at μ = 0 on these radii fails. The integration bounds use the separate minima and maxima of 2μ/r and λr² on each of 32 subintervals. The two examples prove that this test cannot identify the vacuum term.

## How to obtain an absolute answer

Choose three clock stations on the same side of a source. Call them 0, 1, 2 in increasing radius order, with 0 the inner station in this derivation. Its local time sets the units. Across stationary settings j = 0,1,2 let the complete mass satisfy 2μⱼ/r₀ = m + kj, k ≠ 0. Keep the same radii and λ. Define ρᵢ = rᵢ/r₀, l = λr₀², and Tᵢ = (ρᵢ−lρᵢ³−m)/k. Compare squared proper clock ratios to station 0 using the same two signals in each setting. They are

    zᵢ(j) = fᵢ(j)/f₀(j) = (Tᵢ−j)/[ρᵢ(T₀−j)].

This replaces the two supplied radius ratios of the [earlier mass-step inference](../parity_lapse/README.md) with **independently calibrated relative clock gains**. An unknown constant gain difference would enter the coefficient 1/ρᵢ. One unresolved gain is enough to spoil the reconstruction.

For either row (a,b,d) of three ratios, the [finite identities](SourceClocks.lean) give

    T₀ = 2(d−b)/(d−2b+a)           for a nonconstant row,
    1/ρᵢ = T₀a − (T₀−1)b,         Tᵢ = ρᵢ T₀a.

At least one row must change by the [three-radius theorem](../parity_lapse/Calibration.lean). Both changing rows must give the same T₀. With ρ₀ = 1 define

    u = (T₁−T₀)/(ρ₁−1),          v = (T₂−T₁)/(ρ₂−ρ₁),
    A = 1 + ρ₁ + ρ₁²,             B = ρ₁² + ρ₁ρ₂ + ρ₂².

Then ku = 1−lA, kv = 1−lB, and B > A. Hence

    k = (B−A)/(Bu−Av),    l = (u−v)/(Bu−Av),    m = 1−l−kT₀.

Finally, at setting zero station 0 times a prompt radial return from station 1. Let D be half that duration. Writing J = ∫₁^ρ₁ dy/(1−m/y−ly²), require positivity throughout the route. Then

    D² = r₀²(1−m−l)J²,       λ = l(1−m−l)J²/D².

A fourth setting gives both held predictions zᵢ(3) before it is used. Near-constant ratios can make the inversion ill-conditioned. A bounded-error application needs a nonvanishing denominator and bounds on the full mass step, gains and echo. A violation of either held ratio after these calibrations falsifies the proposed common exterior.

**Synthetic control.** Radii 2, 3 and 4, 2μⱼ = 0.36 + 0.10j and λ = 1/400 give the three input ratios and held readings below. Separate interval integrations with 768 and 1,024 subdivisions for the echo and reconstruction enclose λ in [0.002499504, 0.002500496]. The clock ratios alone are scale invariant. Multiplying every length and mass by a positive number and dividing λ by its square leaves them unchanged.

| Station | j = 0 | j = 1 | j = 2 | Predicted j = 3 |
| --- | ---: | ---: | ---: | ---: |
| 1 | 343/324 | 989/912 | 949/852 | 101/88 |
| 2 | 29/27 | 169/152 | 82/71 | 53/44 |

The [driven release](../../row_26/vacuum_release/retarded/NOTE.md) has two work increments in the ratio two. Its [matched control](../../row_26/vacuum_release/retarded/all_contacts/NOTE.md) permits a silent source at equal work and recoil. The [two optical directions](../../row_27/phase_source/stationary/clock/common/NOTE.md) separate a selective phase from a common rate change. The [Level 202 two-line test](../../experiments/two_line_delay/README.md) recovers discrete sampling intervals on a different aperture. None yet identifies a nonzero change of complete spherical mass with qualified proper hands and a radial flight on these same stations. These are the physical premises needed by this route.

## Replay

Release `20261203-electric-seams-v1`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at radius 7,904. The replay uses the pinned [two-cut receipt](../lapse_line/readings.json). Run from RER with the research Python environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/source_clocks
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.source_clocks.read | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/SourceClocks.lean")
~~~
