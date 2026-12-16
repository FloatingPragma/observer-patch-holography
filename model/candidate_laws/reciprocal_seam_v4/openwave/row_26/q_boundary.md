# How much of the scale test fits on the Q patch?

**2a → 2b · A zero added potential on all 77 complete rows still allows
different scales at Q and BK.** The [closed-graph proof](QScale.lean)
in the [scale comparison](q_scale.md) sums over both ends of every link.
The [registered patch](surface_metric.md#registration-and-replay) contains
123 faces joined by 424 internal links. Its 46 boundary faces in the
fifth ring from BK have 148 darts whose opposite faces are outside the
extract.

The [exact test](test_q_boundary.py) uses the Level 202 r3000 wiring,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
It keeps the [four sharp closures](q_release.md) and the field appointments
unchanged. The following scale choice tests the inference from the local
action. It is independent of the recorded outcome.

Set a = 2 on boundary face 105, identified by 1597174424→1597174448,
and a = 1 on the other 45 boundary faces. For each complete row i let
mᵢⱼ count shared links and dᵢ = Σⱼ mᵢⱼ. For x = a−1 on the interior I,

    dᵢ xᵢ − Σ_{j∈I} mᵢⱼ xⱼ = mᵢ,₁₀₅.

The rational solution has 1 < a < 2 throughout the interior. At Q, M
and BK respectively the values rounded down to nine places are
1.098557328, 1.072748818 and 1.050101231. Direct substitution gives
Uᵢ = aᵢ Σⱼ mᵢⱼ(aᵢ−aⱼ) = 0 on every complete row, omitting a common
positive spring factor.

As a control, dropping all outgoing links gives positive U at 105 and
negative U at each of the other 45 boundary faces. Those are properties
of the truncation. The full boundary terms are unknown. To exclude this
freedom one can establish the zero-potential condition on the full
connected closed component, or independently show equal scales on the
boundary and use the maximum principle. This example tests the potential
condition alone. It makes no claim of an alternative full observer model
with the same calibrated probes.
