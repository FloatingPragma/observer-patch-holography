# What the two Q readings require of a geometric survey

**2a · The measured incoming energy fixes the first entropy change up to an
exact relative entropy.** The second reading resolves the whole remainder.
**2b · The sharpest finite test requires a loss of at least .0588915 nats in
the area term**, if the reference saturates a physical entropy ceiling at
the same proper volume and the test lies under that ceiling.

[Q release and controls](q_release.md) · [Frequencies and currents](q_release.json) · [Checked algebra](QImplication.lean)

## Two readings on one trial

Use the simulated r3000 release at Q, 1597177412 → 1597177456. Keep both
field writes in order after the sharp closure. AD, AC, BD, BC give the
respective pairs

    (0,2/81),  (2/9,38/81),  (−2/9,−4/9),  (0,0).

Write p for the frequency of a nonzero first answer. The four probabilities
are ((1−p)/2, p/2, p/2, (1−p)/2). For the real coherent launch they follow
from two balanced exchanges, with p = (1+sin 2θ)/2. The quarter-turn
control removes the interference and gives p = 1/2. On each closure the
independently summed inward flow U in units of χ is zero or 4/81. At the
reference p₀ = 1/2 each pair has probability τ = 1/4. Let d count the
possible second answers given the first, two after zero and one otherwise.
Then, pointwise,

    −ln τ = 2π B + Z,     2π B = ln 2 + (81/4)(ln 2) U,     Z = ln d.

This is the split in [einstein_register_first_law_discharge](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RegisterSurface.lean#L316-L322)
on the four classical answers. With that substitution the
[finite first law](../../../../../Lean/Thermodynamics/EinsteinPremiseLink.lean#L96-L153)
holds on the mass-preserving tangents. The Shannon term belongs to
[bulk entropy](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L32-L64).
Here the measured conditional distribution is uniform even away from
the reference, so H(Q₂|Q₁) = ⟨Z⟩ exactly along this family.

With D the binary relative entropy, the finite identities are

    ΔH(Q₁) = (81/4)(ln 2) Δ⟨U⟩ − D(p ∥ 1/2),
    ΔH(Q₁,Q₂) = −D(p ∥ 1/2).

Thus the complete history has zero slope at the reference. Counting the
whole history as bulk would remove the proposed source there. Also the
shifted DE → DL control translates Q₁ by −1/18. The same conditional
counts survive but the two signed energies become 1/36 and 25/324.
Their average still changes by 4/81 relative to the quiet class 1/324.
The slope alone misses that failure of the pointwise energy split.

## One held comparison

At θ = asin(1/3)/2 the three first answers are equiprobable. This maximizes
H(Q₁) and gives Δ⟨U⟩ = 2/243. Suppose an independently surveyed region
has the same proper volume at reference and test, and H(Q₁)+ηA at test
cannot exceed its reference value by more than s. With η positive and
|p−2/3| ≤ ε the required loss is

    η(A₀−A) ≥ (ln(9/8))/2 − (9/2) ε² − s.

The tolerance uses D(p ∥ 2/3) ≤ (9/2)(p−2/3)². It presumes the verified
sign symmetry and exact reference. A fixed area fails at zero slack and
ε = 0. The record ceiling H(Q₁,Q₂) ≤ ln 4 by itself supplies no bound on A.

There is a second test for a fixed readout with a conditional mean on each
closure independent of the launch setting. Its mean area is affine in p.
If a two-sided constant-volume path through p₀ is admitted and the physical
ceiling holds even just locally with equality there, [local stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L36-L51)
forces **η(A₀−A₂/₃) = (ln 2)/6 = .1155245…**. This extrapolation requires
the same affine readout through the held setting. A nonlinear reconstruction
of area from pooled frequencies need not have this property.

## What the calibrated pilots would resolve

Apply the [Q clock and optical test](q_release.md) **separately on each
closure**. Assume one material frequency, one ratio of field-write to
material-visit proper durations, the same displacement assignment and
the stated surface scalar interpretation. At absolute errors .0005 per
clock probability and 10⁻⁶ per signed electric reading, any two positive
conditional areas have ratio at most r = 1.000886. This follows from
the squared clock ratio bound 1.00084919 times (1+18×10⁻⁶)/(1−18×10⁻⁶).
Thus the mean area A of AD, BC and the mean B of AC, BD obey A ≤ r B.
For this affine readout at the exact launch probabilities,

    (A₀−A₂/₃)/A₀ = (A−B)/(3(A+B)) ≤ (r−1)/(3(r+1)) < .000147602.

Hence local stationarity requires ηA₀ ≥ (r+1) ln 2 / (2(r−1)) > 782.67
nats. With exact identical areas it fails for every finite η. With finite
tolerances this is a target for an independent absolute calibration.
The three-answer entropy imposes no such calibration. Changing the clock
transfer or pooling the pilots before inferring area can evade the test.

## One regional falsifier independent of coordinate pitch

The optical formula L²/√det V gives **area density**, with L the proper
distance travelled by the test scalar in one field write. Multiply by the
coordinate area of a fixed patch to obtain its area. For a bound, assume
the same [affine surface model](surface_metric.md) applies throughout
that patch on each closure, and the physical patch fits inside the convex
hull of Q's origin and the five neighbouring face centres. This containment
requires a survey. No number of cells or outcome labels establishes it.

In proper Cartesian lengths the five displacements dᵢ then obey
½ Σ vᵢ dᵢ dᵢᵀ = L² I. The smallest pilot coefficient is bounded below by
v₀ = (1−18×10⁻⁶)/9. Taking the trace gives Σ |dᵢ|² ≤ 4L²/v₀.
The hull's area is half the cyclic sum of oriented wedges. Each wedge
is at most half the sum of the two squared lengths. Thus on every closure

    A_patch ≤ ½ Σ |dᵢ|² ≤ 2L²/v₀.

The bound is sharp with only containment and the optical form. For four
weights v take (±a,0),(0,±b), and for the doubled weight take (δ,0).
With b² = L²/v and a² = b²−δ² the hull area 2ab approaches 2L²/v.
A specified tessellation can impose further restrictions.

Taking the largest L over the four closures, the required mean capacity
forces **√η L ≥ √(782.679734… v₀/2) > 6.5940**. Use the
[ordinary calibration](codata_area.md#L15-L17) η = 1/(4ℓ_P²) and suppose
the test scalar propagates at the same proper light speed c. At least one
field write then needs more than **13.188 Planck times**. The
[declared c3 and c6](../../../reciprocal_seam/SPEC.md#declared-construction)
assign one field update per round and one tick per committed record.
[Assigning one Planck time to that tick](../../../reciprocal_seam/CLOCKS.md#L9)
and carrying it over to Q as proper duration gives ηA₀ ≤ 1/(2v₀) < 4.501.
This also bounds the affine loss at the held setting by
4.501 × .000147602 < .000665 nats. A ceiling through that setting
would need over .05822 nats of slack even without differentiability. The
[v4 schedule](../../SPEC.md#which-clock-and-which-order) supplies no
independent duration. A different scalar speed or a failure of containment
also breaks the implication. The [whole horizon calibration](../row_28/census.md)
alone sets no fraction for this patch.

The [radius test](q_radius.md) separately bounds the response when all signed field changes enter the proposed bulk source. The physical choice of bulk and boundary, calibrated proper volume and η
remain open. The [static mass budget](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean#L8-L25)
also needs clock flux, virial and field equations. An incoming energy on a
single face supplies none of those relations.

From `Lean/` run
`lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/QImplication.lean`.
