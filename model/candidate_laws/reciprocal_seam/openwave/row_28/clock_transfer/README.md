# A clock comparison from one flux threshold

The [two-pulse comparison](../local_equilibrium/README.md) tests the conversion from the restricted modular generator to work. Two local shifts differ by over 1.51% on the quiet pair. Extending them outside changes the result.

**One adjacent pair can read a temperature in field comparisons, given
a calibrated response and thermal equilibrium.** On every finite c2
completion of the Level 202 port survey, the passive c5 ground gives
a click probability below 0.3180. The proposed stationary assignment
one unit face inside the de Sitter horizon, with one Planck time per
proper comparison and the equilibrium assumptions below, requires
more than 0.3305. This excludes that joint assignment for this meter.

[Replay](read.py) · [Receipt](record.json) · [Tests](test_transfer.py) ·
[Two-face vacuum calculation](../passive_field/README.md) ·
[Thermal shell prediction](../thermal_scale/README.md)

## What would measure a lapse?

Take the regular de Sitter thermal branch with a geodesic centre and
a stationary shell of independently measured proper areal radius r.
Use light-distance units and set ℏ and the Boltzmann constant to one.
Let b be the local inverse temperature in comparisons and τ their
duration on the shell's proper clock. By the [thermal relation](../thermal_scale/README.md#two-shells-on-the-de-sitter-branch),
β = bτ and β² = π(A_H − 4πr²). The shell lapse relative to the centre
and the vacuum strength follow from one radial scale,

    q = β / √(β² + 4π²r²),     Λ = 12π² / (β² + 4π²r²).

This requires the detector's equilibrium to be with respect to that
physical clock. A cap's [modular gap](../cap_modular_clock/README.md)
alone does not identify this temperature.

## The binary detector

At adjacent unit faces 0 and 1 the ten rim owners including observer 0
(1597151118) pool raw magnetic flux readings at the same c3 appointment.
The shared seam joins 1597150785 and 1597151106. Take the
[registered c2–c5 declarations](../../../SPEC.md#declared-construction)
before births, in a fixed central sector. The two fluxes commute.
With κ the calibrated action unit, the supplied meter clicks for

    |D| > 0.7,     D = (Φ₀ − Φ₁) / √(6κ).

For a zero-mean Gaussian the click rate is erfc(0.7/√(2V)) with
V = Var D. The detector counts no individual frequencies.

Let k be the eigenvalues of M = A⁻¹ᐟ² CᵀC A⁻¹ᐟ² with weights the
squared projections of (e₀−e₁)/√2. This distribution has no constant
mode. The [step](../../../SPEC.md#electric-seams) gives 0 < k ≤ 9,
cos θ = 1 − k/18. Use the positive phase branch 0 < θ ≤ π/3 in
radians per free comparison, with no frequency alias. The c5
quadratures of one mode, in action units, have variances 1/(2ω)
and ω/2 with ω² = k − k²/36 and zero symmetric cross term. Raw
flux adds k/6 times the position to the centred flux. Its variance
is k/(2ω). Thus for the normalized difference

    f(k) = √(k/(36−k)),     V_ground = E f(k),
    V(b) = E [f(k) coth(bθ/2)].

The second line assumes a stationary linear field satisfying detailed
balance on the **step phases**. For each positive frequency the
difference of the two spectral weights is the canonical commutator,
equal to its ground contribution. Their ratio is exp(−bθ), giving
the displayed sum. This only needs local spectral balance at those
frequencies. Gaussian statistics are additionally needed for the
threshold formula. On a known chart V(b) decreases strictly from
infinity to V_ground. This gives an invertible one-number thermometer.
The c5 pre-birth ground has only the positive-frequency contribution
on this time axis. Finite b on it would already contradict exact
detailed balance. The following bound addresses finite resolution.

## No whole chart needed for this comparison

The [measured seven-face neighbourhood](../passive_field/measure.py)
fixes μ = E k = 7 and E k² = 617/12 on both cuts. The function f
is concave up to k=9. Also f(k)/k = 1/√(k(36−k)) is convex there.
Apply Jensen first to the original weights and then to the weights
multiplied by k/μ, whose mean is t = E k²/μ. This gives

    L = μ/√(t(36−t)) ≤ V_ground ≤ √(μ/(36−μ)) = U,
    V(b) ≥ L coth(bπ/6).

The receipt checks 0.48249 < L < U < 0.49131 with interval arithmetic.
Even the largest allowed ground variance requires b > 4.4938
under a thermal reading. Give the shared endpoint on rim 0 the
[earlier proposed shell](../thermal_scale/README.md) of proper area
(W−1)F with W = 10 × 4²⁰² and F = 2 × 1.6309682414 Planck areas.
If the horizon area is WF, then β = √(πF) = 3.2011991 Planck times.
With τ = 1 this requires V > 0.51750. Compatibility of the variance
alone would require τ < 0.7124 Planck times at that placement.
The claim that the pooled detector is local to this shell is also a
hypothesis. No Level 202 vacuum samples were archived. These are
bounds on model predictions from the recorded ports.

## Complete Level 1 control

The simulation generates the raw-flux covariance before thresholding.
The reader inverts the response from the calibrated chart. Use 2²⁰
independent binary samples per bank, seed 2026120113. Hoeffding's
bound gives ±0.001786 and at least 99% joint coverage for all four
click rates. The receipt uses the unrounded bound for inversion.

| Readers | c5 clicks | Compatible b | Heated clicks | Compatible b |
|---|---:|---:|---:|---:|
| 6 and 7 | 332141 | ≥ 6.7082 | 361537 | 3.10746–3.25400 |
| 9 and 11 | 331994 | ≥ 6.81507 | 360860 | 3.13401–3.28426 |

Heating supplies b = 3.2011991 in the phase convention above. Each
pair recovers it. Both cold intervals extend to infinity. As a
check against false identification, populate just one Gaussian
mode until the **first** warm probability agrees exactly. At the
second pair, heating only the lowest mode gives 0.33030, excluded.
Heating only the first pair's strongest mode gives 0.34268, still
compatible. Both controls are reported. The threshold alone cannot
establish thermal equilibrium or select the proper time generator.
No lapse or absolute Λ is measured here.

From the repository root with the research environment run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.clock_transfer
d=model/candidate_laws/reciprocal_seam/openwave/row_28/clock_transfer
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
~~~
