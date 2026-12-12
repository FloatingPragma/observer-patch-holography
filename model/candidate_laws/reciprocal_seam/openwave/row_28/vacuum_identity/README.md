# A shell test for constant vacuum curvature

**Conditional theorem.** One signed acceleration and one radial slope
at the same measured radius suffice on a regular static round patch
with nonnegative radial and tangential null convergence. A second
version uses three radii, one clock ratio and an affine light interval.
Neither set of premises has been measured on the Reciprocal Seam.
An attempted identification of the complete Level 1 optical chart
with the horizon fails even allowing a common area offset and free
gains. The exclusion concerns that identification alone.

## What the observers compare

Observer 0 keeps its own clock at a regular centre. Stationary shell
observers count area to obtain the areal radius r, compare local radial
separations dℓ, and measure signed acceleration relative to a released
probe. Let U = dr/dℓ. Let a be the support acceleration divided by
the squared speed of light, positive outwards. In de Sitter the
support points **inwards**. Let q be the shell clock rate relative
to 0 from stationary frequency comparisons.

Assume a common static, round, twice continuously differentiable
effective reconstruction on the whole ball out to the outermost
observer, with q,U positive and q(0) = U(0) = 1. In units with c = 1,

    ds² = −q(r)² dt² + dr²/U(r)² + r² dΩ²,     a = U q′/q.

An opening angle, a coordinate on the screen or a count of enrolled
faces does not supply a proper separation. The clock, radius and
free reference require calibration on the same observers.
The two independent focusing readings in orthonormal components are

    N = Ric₀₀ + Ricᵣᵣ,      T = Ric₀₀ + Ricθθ.

Assume N,T ≥ 0 throughout the interior. These are assumptions on the
effective ray geometry. They need an independent argument or
measurement, including for any proposed quantum source. No stress
law or value of the vacuum density enters the calculation.

## Boundary identity

With primes denoting r derivatives, [direct metric calculation](identity.py)
gives

    y = U/q,                 D = 1 − U² + r U a,       J = rD/y,
    N = −2 U q y′/r,         J′ = (r²/y) (T + N/(2 U²)).

Regularity gives J(0) = 0. Thus y is nonincreasing and J is
nonnegative and nondecreasing. **D(R) = 0** on any measured shell
forces J to vanish all the way to the centre. Both terms in J′
vanish separately, so y = 1 and f = q² = U². Now

    0 = D = (r³/2) [(f − 1)/r²]′.

It follows that f = 1 − K r² on the entire measured ball, with
K = (1 − U(R)²)/R². Substitution gives Ric = 3K g. In particular,
U(R) < 1 selects positive curvature, Λ_eff = 3K. A static ball
alone establishes no event horizon beyond the data.

For 0 ≤ D(R) ≤ δ the weighted integral of T + N/(2 U²), with weight
r²/y, is at most Rδ/y(R). This gives an aggregate bound only.
On the exact branch, if U(R) lies in [u,v] ⊆ [0,1] and R lies
in [p,s] with p > 0, Λ_eff lies in [3(1−v²)/s², 3(1−u²)/p²].

## Finite annulus version

Choose 0 < b < R < B in the patch. Normalize the outgoing radial
light ray to unit frequency at R. Let Δλ be its affine length
from R to B in that normalization. The conserved Killing frequency
is q(R), so dλ = q dℓ/q(R). A radar interval uses dℓ/q and cannot
be substituted here. Put

    Y = (B − R)/(q(R) Δλ) = ∫[R,B] y q dℓ / ∫[R,B] q dℓ.

This positive average is at most y(R). On [b,R],

    G = (q² − 1/Y²)/r²,
    G′ = 2 J/(r⁴ y) + (2/r³) (1/Y² − 1/y²) ≥ 0.

Hence the measured quantities obey

    (q(b)/q(R))²/b² − 1/R² ≤ (1/b² − 1/R²) (Δλ/(B − R))².

Equality makes G constant from b to R. The two nonnegative terms
in its derivative vanish there and continuity gives J(R) = 0.
The preceding result applies to the whole ball through R, including
the unmeasured core. Also y = Y = 1 on the annulus, giving

    Λ_eff = 3 [1 − ((B − R)/Δλ)²]/R².

The centre clock normalization cancels. This route still requires a
calibrated affine interval. [Lean](Vacuum.lean) checks the order
steps using mean-value secants and local positivity from continuity.
For the annulus it proves the inequality and a zero witness inside
each saturating interval. Applying monotonicity to subintervals
and continuity at R gives the endpoint above. The differential
identities are checked separately in SymPy.

## Controls and scope

For f = q² = U² = 1 − K r² the boundary gap vanishes. Adding
C r⁴ to f gives D = C r⁴ and T = 5 C r² with N = 0. Setting U = 1,
q = exp(C r²) instead gives N = 4C and D = 2 C r². For C > 0 both
controls are detected wherever the static chart is valid.
A deformation C r⁴(1−r²)² of the first f on the unit ball preserves
both shell values and first derivatives at 1 while T changes sign.
It defeats the inference if the tangential sign premise is dropped.

The [prior branch](../static_cap/README.md) and
[observed sphere implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L15-L54)
would identify the Level 202 prediction if the same calibrated
measurements returned K = 4π/A for the proposed area A. The
[spacetime construction](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3347-L3366)
still needs its geometric hypotheses. The test fixes effective
curvature. A [shift of the stress reference](../volume_readout/VACUUM.md)
can preserve the geometry and both null readings.

## Does the complete optical chart select a horizon?

[Primary data](../optical_area/readings.json) and [apparatus](../optical_area/README.md)
are from the complete Level 1 sphere on release
`20261203-electric-seams-v1`. The recorded release manifest SHA-256 is
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
[Replay](check.py) checks the data digest and both signed echo legs,
deliberate delay and silence for responders 18, 6, 33. Observer 0
records 2, 4 and 6 corrected propagation ticks. This comparison
takes the integer event counts literally. It allows an arbitrary
common time offset and gain. Station-specific delays or fractional
latent propagation times are outside the test.

Let a,b,c,d denote the four measured aperture shares in order,
including the emitting aperture a. Test same-side static radial rays,
r² = L²(s − z) for share s, L > 0, z ≤ a, and positive curvature
with horizon label H = z + 1/(K L²) > d. The complete chart would
place H at 1. A null transit uses

    x(s) = atanh √((s−z)/(H−z)),
    exp x(s) = W(s)/√(H−s),     W(s) = √(H−z) + √(s−z).

The equally spaced replies require 2x(c) = x(b)+x(d), hence

    (H−c)²/((H−b)(H−d)) = W(c)⁴/(W(b)² W(d)²) ≤ (W(c)/W(b))²,
    W(c)/W(b) = 1 + (c−b)/[(√(c−z)+√(b−z))(√(H−z)+√(b−z))].

The [rational bounds](comparison.json) use the upper endpoint of a
and lower endpoint of d in the denominator, rounding every square
root down. The last squared ratio is below 1.390532 and thus 7/5.
Yet (H−c_high)² − (7/5)(H−b_low)(H−d_low) is concave and positive
at both d_low and 263/250. Therefore **H ≤ 1.052 is excluded** for
every allowed offset and gain, including the whole-chart value 1.

A constructed interior-chart alternative gives H ≈ 1.095085.
In units u = r/L and k = K L², setting u_next = (u+t)/(1+k u t)
makes successive x increments equal by the addition law for tanh.
The rational parameters in the receipt give shares z+u² strictly
inside all four intervals. This control was chosen after seeing
the readings. It supplies no independent physical scale or forecast.
The Level 1 test neither measures Λ on Level 202 nor rules out other
ways to calibrate the apertures.

## Replay from the RER root

Use a Python with SymPy for the metric calculation. The remaining
Python checks use the standard library.

```sh
D=model/candidate_laws/reciprocal_seam/openwave/row_28/vacuum_identity
python3 -B "$D/identity.py"
python3 -B "$D/check.py" | diff - "$D/comparison.json"
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_identity.test_identity
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$D/Vacuum.lean")
```
