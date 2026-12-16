# Can a wider receiver at K account for the wave?

**The three faces at K give a signed response.** At a common smoothing scale every individual reading used in the first test below is positive. Yet the whole set cannot come from smoothing a nonnegative impulse response. The second test excludes an extended positive spatial aperture in the proposed flat surface scalar, even with a longer memory.

[Inputs](k_lags.json) · [Calculation](k_pilot.py) · [Integer bounds](k_pilot.json) · [Independent checks](test_k_pilot.py) · [Finite algebra in Lean](KPilot.lean) · [Home identities](eleven_faces.json)

## 2a · What K can compare

On release `20261203-electric-seams-v1` use seed 2026120202, shot zero.
The [registration](eleven_faces.py) pins both Level 202 manifests. The two
simulated transfers agree byte for byte. At K = 1597177787 use faces 7,12,3 in
slot order. On separate held-matter copies launch the signed primitive face
pilot from each and take the three cumulative readings. Use the same area
normalization as in the [electric comparison](rail_match.md). The six reciprocal
sequences are stored to 11 decimal places. Write n = 1 is U₀. Count free
field writes from the launch. No material release time or SI unit is used.

Use the odd extension q(−n) = −q(n), q(0) = 0 for the sine comparison. In the
registered recurrence the spatial generator is X = DLD/9 with face Laplacian
L and D = inverse square root of face area. Thus each spectral contribution
to q(n) is sin(nθ)/sin θ with 2 cos θ = 2 − X. The degree is at most six
times area, so 0 ≤ X ≤ 4/3. Consequently the operator norm is at most n
for n positive, including at θ = 0. For a real linear combination of
these records and their delayed copies use **the same coefficients at
both ends**. A pair of coefficients at relative delay d uses

    q_d(n) = [q(n+d) + q(n−d)]/2.

This multiplies the corresponding spectral entry by cos(dθ), preserving
the norm bound. The odd extension is a calculation on measurements.
It does not posit reception before emission. Use n = 1,…,200 and the
remaining ten records for shifts. Allow 10⁻⁸ per input in addition to
rounding. This is a sensitivity condition on the simulated records.

## 2b · A test for direct positive propagation

Let Φ(s) be the convolution of the odd signal with the Gaussian
g(s) = exp(−s²/144)/√(144π). K uses the weighted sum

    Φ(s) = Σₙ q_d(n) [g(s−n) − g(s+n)].

Test whether the resulting comparisons are those of a continuous
nonnegative impulse measure on positive delays, with the same odd
smoothing. This is a calibration hypothesis at the sampled widths.
It includes positive mixtures of delayed rays with arbitrary delays.
A flat massless scalar in three spatial dimensions has this property
for matched positive spatial weights, as does the planar scalar with
its positive tail. For example their radial sine integrals follow from
the spherical average of exp(i k·r) and integrating along one extra axis.
Fields with a derivative in the detector, reflections with a sign,
or interference between distinct contributions need separate tests.

For one delay r > 0, the difference g(s−r) − g(s+r), divided by s,
is a positive factor times

    exp(−s²/144) ∫₋₁¹ exp(sru/72) du.

The factor is r exp(−r²/144)/(72√(144π)). Hence the matrix

    G(x,y) = 100 exp(−(x−y)²/144) Φ(x+y)/(x+y)

is positive semidefinite. For each r,u the integrand separates as the
same function of x and y, times a nonnegative weight. Every quadratic
score integrates a square. This implication needs no assumed diameter,
speed or common distance unit.

Use x = 27,31,…,59 and the fixed vector

    v = (10, −140, 403, −368, −207, 631, −148, −390, 258).

The score vᵀGv/(vᵀv) has a 3 by 3 matrix Z_d on the face inputs.
For d=0 every entry is negative. For two consecutive weights a,b
(each a signed triple), the score is the sum of the forms Z₀+Z₁
on (a+b)/√2 and Z₀−Z₁ on (a−b)/√2. **Both are strictly negative
in every nonzero direction.** To check this, round −10⁹ times each
matrix to the nearest integer. After subtracting 490 I all three
leading principal minors are positive for each matrix. Contracting
the 81 weights before applying the input error costs <0.2 billionths
per Z entry, including the tail. The 3 by 3 rounding and perturbation
cost is <3 in the scaled norm. The upper bound is thus
−487 × 10⁻⁹ times the sum of squared coefficients.

The same test gives the required positive result for isolated direct
rays. Placing (0,1,1)/√8 at each of two appointments **two** intervals
apart gives +2,639 billionths, outside the two-consecutive-write proof.
The vector was chosen on these data as a certificate of incompatibility.
The identical second cut tests registration, not statistical independence.

## How much averaging can the surface comparison tolerate?

In the flat massless 2+1 scalar proposal, use the isotropic primitive
spectral reading F(ω) = g₀ J₀(rω) at travel length r and gain g₀ ≥ 0.
Define H(t) = 2t ∫₀^∞ ω exp(−tω²) F(ω) dω. The Cartesian Fourier
transform of the two-dimensional Gaussian gives g₀ exp(−r²/(4t)).
Arbitrary fixed, positive spatial profiles average this result with
nonnegative weights. If Hⱼ denotes H(196/j), the score

    H₂ − 3 H₃ + 3 H₄ − H₅

averages x²(1−x)³ for x = exp(−r²/784) and must be nonnegative.

The weight for q_d(n) is n exp(−n²/(4t))/√(πt), from the odd Gaussian
sine series. As a separate calibration take the **native** spatial
generator in place of θ². Its corresponding 2t exp(−tX) weights are
2n exp(−2t) Iₙ(2t), by the [cosine expansion](https://dlmf.nist.gov/10.35.E2)
and [recurrence](https://dlmf.nist.gov/10.29.E1a). These are two
hypotheses for comparing finite weighted sums to the continuum. Neither
asserts a continuum response at unmeasured frequencies. The code bounds
both discarded tails by a geometric series using the norm bound above.
The tests include continuous point spectra truncated at π/2, native
spectral lines and a signed oscillator.

For either weighting divide each score entry by the product of the
corresponding face areas (1,2,1). For d = 0,…,9 its upper bound in
millionths is 33d² − 1460, including input error. Absorb these positive
area factors into the nonnegative filter weights and normalize their sum
to one. The pair average of d² is twice the variance of the appointment.
On [0,9] this is at most 81/2. Thus the entire score is at most
**−123.5 millionths** for any such matched filter. At ten intervals,
equal weights 1/2 on slot 0 give +91 and +66 millionths for the two
weightings. Passing one inequality leaves the other comparisons open.

These are exclusions of the proposed identifications on this finite
band. A different detector must specify how it acts on the very same
records. In particular the primitive can be signed while a measured
energy flux is positive. Neither sign alone establishes an emergent
metric or a source-dependent change of light.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.k_pilot"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_k_pilot"
~~~

Pass the acquisition directory as the sole argument to `k_pilot` to
verify the extract against both full records. From `Lean/` check
`lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_27/KPilot.lean`.
