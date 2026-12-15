# What each station can record before testing gravity

**Two questions about an earlier signal recover the independently calculated source energy at five radii.** The incoming field signal falls as the inverse square in power. The later gravitational test asks how a released probe moves after that signal has passed. The first observation alone cannot answer the second.

[Clock filters](incoming.py) · [Predictions](incoming.json) · [Checks](test_incoming.py) · [Finite aperture](finite_aperture.md) · [Central observer's comparison](cft_source.md) · [Release test](release_count.md)

## The preparation and clock

Use the same [compact pulses](compact_current.md), sign unreported, in the [two-sided scalar comparison](pulse_curve.md). C compares regional entropy. D obtains the energy E from the integrated velocity covariance at release. A station at fixed areal radius x uses only its own earlier signal and its blank calibration. Use the supplied de Sitter clock and scalar field with increasing m, unit horizon length, c=ℏ=1. The two time orientations do not have the same coverage. All signal predictions here use the reference geometry. A change of the apparatus or of the vacuum response under the drive needs its own subtraction.

Set q=√(1−x²), χ=atanh x. The local proper time is s=qτ, with τ=log(2mq), up to a calibrated origin. On the incoming arm write

    z=τ+χ,      v=exp(z)/2=m(1+x),      r=xm.

Let h be the flat central displacement and H its compact primitive. The coherent displacement profile on the station is

    2x Φₓ(z)=H(v−.5)−H(v exp(−2χ)−.5)=H(v−.5).

The second term vanishes on .4875≤v≤.5125 throughout 1/5≤x≤1/2. The gate ends at τ≤−.1780. It precedes the empty interval [−.15,.13] used in the [two-band comparison](release_count.md). A small [spatial aperture](finite_aperture.md) fits. With decreasing m the corresponding early gate at 1/2 would need m+r≈1.5, outside this preparation.

## Two fixed settings

In L²(dz) take orthonormal real filters f₁,f₂ spanning the two functions g(z)=v h(v−.5) of the wide and narrow pulses. Fix the filters before any readings. On fresh copies select one filter and record the yes frequency of a bounded measurement

    Xⱼ=−∫ fⱼ′(z) Φₓ(z) dz,             effect=(1+cos(λⱼXⱼ))/2.

The [scalar construction](../row_28/current_field.md) gives the blank covariance on the line as −vv′/[4π²q²(v−v′−i0)²]. In flat v the test is −v dfⱼ/dv with a variance factor 1/q². Choose λⱼ from the blank deviation so that Bⱼ=2pⱼ(0)−1=exp(−1/2). Other stable gains work. The displacement of Xⱼ per signed amplitude is ⟨fⱼ,g⟩/(2x) by integration by parts. For a random sign with squared amplitude t, the cosine mean is Bⱼ cos(λⱼ√t ⟨fⱼ,g⟩/(2x)). The common two-sided path has the same derivative for these bounded tests.

The station's power estimate contains no explicit area multiplier,

    Jₓ = Σⱼ −4pⱼ′(0)/(Bⱼ λⱼ²) = ‖projection of g‖²/(4x²).

Within the span, ‖g‖²=∫v h(v−.5)²dv=E/π by oddness of h and D's energy integral. Equivalently this J is q times the integral in proper time of the excess mean square time derivative of the local scalar, at first order. The filters avoid a pointwise measurement of that square. In particular **4πx²Jₓ=E**. The aperture, blank, alignment and the conversion to q must be supplied or independently measured. The comparison uses no fitted pull.

| Input | E from D | 4πx²Jₓ at each station |
|---|---:|---:|
| Wide | 14.20217 | 14.20217 |
| Narrow | 28.40433 | 28.40433 |
| Wide minus narrow before squaring | 20.74888 | 20.74888 |
| Third width 1/240 | 42.60650 | 25.81205 |

The coherent difference checks interference. The third width illustrates why a finite bank can miss energy while retaining the exact radial scaling. [Sixty-five Fourier settings](finite_aperture.md) recover 42.60608 on this third shape. Both results are computed expectations. Resolution matters. The wide pulse gives a yes slope near −.00000770 on the first filter at 1/4. An absolute error εⱼ on each slope costs at most Σ 4εⱼ/(Bⱼ λⱼ²) in J with exact calibrations. A single copy does not determine the slope.

**Control.** The pulse is absent locally in the later empty interval. Retaining the earlier record makes the source available there. Even on a fixed geometry the inverse-square power comparison succeeds. The [geometric comparison](release_count.md) would then give zero. The scalar result supplies an independently testable source for a theorem about attraction. It supplies neither a change of the metric nor a catalogue rest energy.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.incoming` and the linked tests from the repository root.
