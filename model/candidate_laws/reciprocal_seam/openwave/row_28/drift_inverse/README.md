# Five spectral drifts determine a candidate vacuum term. A sixth checks the history.

These are **synthetic controls**. One receiver follows six comoving sources at redshifts 0.1, 0.5, 1.6, 3.2, 5 and 2.5. Each record is the first derivative of the wavelength ratio on the receiver's proper clock, expressed as cm/s per ten Julian years. The last line is withheld. We ask if the receiver can tell a wrong amplitude from a failure of the assumed expansion history without adopting a fitted matter fraction, acoustic ruler, flatness, present expansion rate or additive zero point.

[Records](controls.json) · [Rational inversion](inverse.py) · [Algebra in Lean](Drifts.lean) · [Error tests](test_drifts.py) · [Previous two-line experiment and inputs](../acoustic_scale/README.md)

## What the clock reads

Assume standard spectral redshift x = 1+z, comoving emitters, proper reception time and direct propagation in homogeneous expansion. Two neighboring crests give dt_emit/dt_receive = 1/x. Consequently the logarithmic drift is H₀ − H(x)/x. Write v for the measured velocity drift divided by c times the ten-year duration in compatible units. A constant bias may shift every v equally. A finite observing baseline needs an additional derivative error allowance.

The tested family has H(x)² = R x⁴ + M x³ + K x² + L, with independent radiation, dust, curvature and constant coefficients. Thus

    v = B − √(R x² + M x + K + L/x²)
    v² = 2v B + M x + R x² + L/x² + C,    C = K − B².

Here B is H₀ plus any additive drift offset. Invert five rows (2v, x, x², x⁻², 1) on the printed v². A nonzero determinant gives a unique candidate. Require the expanding root B > v, the physical signs and a consistent present rate. The sixth line predicts a zero residual in the second equation without any more fitting. A common additive shift d changes B to B+d and C to C−2Bd−d². It leaves M, R, L, K and the residual invariant. A multiplicative clock error does change L. Equal drifts give a singular comparison.

## Can a wrong history masquerade as a different constant?

We chose synthetic M = 1400, R = 0.4, K = −40 in squared km/s/Mpc. Only the two candidate rates come from the [comparison file](../acoustic_scale/projection.json). Its screen value follows from the supplied Level 202 horizon area. The other value is a numerical foil taken from a fitted model. Neither is used by the inverse. The data generator uses 65 decimal digits and prints 14 places. Bounds below use the printed values. We explored source positions and exponents before choosing these controls.

| Generator | First five infer √L in km/s/Mpc | Sixth check |
| --- | ---: | --- |
| Level 202 amplitude 55.26745 | 55.0932–55.4412 | compatible |
| Same plus 3.25 cm/s per decade on every line | 55.0932–55.4412 | identical |
| Alternative amplitude 55.77121 | 55.5680–55.9737 | compatible |
| Replace L by L x⁻⁰·⁰¹ at the screen amplitude | 53.0434–53.3521 | rejected |

The error allowance is **0.00005 cm/s per decade on each derivative**, with arbitrary correlations and exact redshift labels. These are deterministic enclosures around each simulated data set, without a claim about telescope sensitivity. For the two constant examples, some error corners permit negative radiation. Requiring physical signs can only narrow these enclosures. In the evolving example the first five imply dust above 1270, radiation above 4.47 and a squared present rate above 3742 throughout the error box. The sixth residual is −0.53613 in squared rate units with change at most 0.06584. Reading the fitted 53.2 as a detection of a smaller constant would be a mistake. At 0.01 cm/s per decade a singular design is actually possible. Give each of the first five drifts an error opposite to the sign of the corresponding first-row inverse entry, of magnitude 1/(2 Σ |F₁ᵢ|) in rate units. This sets the determinant to zero. The code verifies the cancellation exactly. It does not assert that every such singular system has a physical solution.

## Error proof

Let F be the exact five-row inverse, u the coefficient vector, e a common absolute error limit in rate units, and δᵢ the actual error. With b the change in B, define

    ηᵢ = 2(vᵢ−B)δᵢ + δᵢ² − 2δᵢ b.

Direct subtraction gives Δu = Fη on the first five and change in held residual η₆ − row₆ Fη. Thus, for nᵢ = e(2|vᵢ−B|+e), the first coordinate satisfies

    |b| ≤ (Σ |F₁ᵢ| nᵢ) / (1 − 2e Σ |F₁ᵢ|)

when the denominator is positive. This also guarantees invertibility by a rank-one perturbation. Substitute the bound into |ηᵢ| ≤ nᵢ + 2e|b| before taking absolute row sums. The program uses fractions through each decision and rounds square roots outward. The tests also check all 64 error corners of each control. Lean verifies the linearization, common-offset cancellation, perturbation identity and scalar denominator step.

A free constant in ΛCDM can equal the OPH forecast. Agreement with all six lines would not identify the horizon mechanism. Disagreement on the sixth tests the expansion and clock assumptions jointly. A different history can even agree at every sampled x by adding a small smooth term vanishing there and at x=1. The reading that would challenge the fixed Level 202 amplitude is a resolved incompatible L with the other premises independently established. The [optical test](../late_inverse/README.md) and [capacity test](../terminal_capacity/README.md) address the identification itself.

Run from this directory with Python 3 and pytest.

```sh
python3 inverse.py --check
python3 -m pytest -q -p no:cacheprovider test_drifts.py
```
