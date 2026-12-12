# A sign can identify both the horizon and its strength

**An upper bound suffices.** On the static vacuum branch below, observers
compare two orthogonal ruler lengths as their marked sphere moves through
nearby parallel surfaces. If the sum of squared stretches cannot increase
at the original sphere, the sphere must be the horizon and ΛA = 12π.
The observers need no clock interval or calibrated size of the displacement
to establish a maximum. They still need a proper calibration for A.

[Scalar sign and gap checks](Ceiling.lean) · [Static equations](../README.md)
· [Parallel survey](../../moving_surface/TRACE.md) · [Colour comparison](../../record_ball/README.md)

## The domain and the measurement

Use a smooth compact connected **simply connected** static spatial
three-manifold with one connected regular boundary, positive lapse N in
the interior and N zero on the boundary. Require Ric₄ = Λg on the
reconstructed static spacetime, with the [same source convention](../../volume_readout/VACUUM.md)
and Λ positive. The static equations for the spatial metric h give

    ΔN = −ΛN,   Hess N = N(Ric − Λh),   Scal = 2Λ.

Assume the interior metric and lapse analytic in suitable coordinates for
the equality argument only. The candidate is a smooth embedded closed
two-sided sphere Σ either wholly interior or the whole boundary. It has
area A. With this regularity a minimal surface tangent from one side to
a totally geodesic boundary agrees locally by the strong maximum principle.
No partly covered boundary is counted as a complete sphere.

Track the same infinitesimal apertures along unit proper spatial normals
to Σ, before any focal point. For two initially orthonormal baselines let
U(s) be the sum of squared lengths of their transported separation fields.
Equivalently U is the trace of the new surface metric relative to the old.
Test **U(s) ≤ U(0) = 2** locally on each aperture for sufficiently small
offsets. In the interior test both signs. At the boundary use just the
inward side. For an interior alternative it suffices that the first
derivative vanish pointwise and the integrated second derivative be
nonpositive. A common positive change of distance unit is harmless.
One count of the total area alone would miss a shear with stretch
factors exp(s) and exp(−s).

## Why this rules out an interior sphere

Let n be the normal and S the shape operator. The Jacobi equation for
the two baselines gives U′ = 2 tr S and U″/2 = |S|²−Ric(n,n) at zero.
Thus an interior candidate is minimal. Restrict the static equation
to Σ and use ΔΣ N = ΔN−Hess N(n,n) there. It gives

    ΔΣ N = −N Ric(n,n),
    (1/2) ∫Σ U″ dA = ∫Σ (|S|² + |∇Σ log N|²) dA ≥ 0.

The second identity uses integration by parts. Any strict negative
integral excludes the interior without analyticity. Equality forces
S = 0 and N constant on Σ. In that case Ric(n,n)=0, the induced
Gaussian curvature is Λ by the Gauss equation, and the mixed static
equation and Codazzi give constant normal derivative of N.

These data force a local product. In Gaussian normal coordinates
ds²+h(s), the tangential Ricci equations determine the second normal
derivatives of h(s), with coefficient −1/2 on h″. Their right hand
sides involve the tangential derivatives of N and its first normal
derivative. The scalar lapse equation determines N″. The system is
analytic and noncharacteristic since N>0. A totally geodesic Σ is
locally the exponential image of its tangent plane and hence analytic
in the analytic interior. Apply [analytic Cauchy uniqueness, Theorem
4.1 and the normal-coordinate calculation](https://link.springer.com/article/10.1007/s00205-023-01860-1#Sec4).
The explicit solution with the same initial data has h(s) = h(0) and
N″ = −ΛN, with N constant on each parallel. Thus ∇Ric vanishes and
Ric has eigenvalues 0,Λ,Λ. These identities extend throughout the
connected interior by analyticity.

The simple null line of Ric is then parallel. Simple connectivity
gives a global unit field along it, parallel and divergence free. It
is normal on Σ. The sphere separates, since otherwise a closed curve
could intersect it transversely just once in the simply connected
manifold. The side away from the connected boundary is compact with
only Σ as boundary. The field would have flux ±A through Σ, contrary
to the divergence theorem. This excludes equality in the interior.

## Why the sign fixes the value

At the regular horizon the static equation gives S = 0. The first
variation vanishes even on a one-sided survey. Gauss–Bonnet gives

    Q = A″(0) = (1/2) ∫Σ U″ dA = 4π−ΛA.

The sign test gives ΛA ≥ 4π. Rescale h to (Λ/3)h so that the scalar
curvature becomes 6. Its boundary area is at least 4π/3. [Ambrozio,
Theorem D](https://arxiv.org/pdf/1503.03803#page=6) then forces the
round hemisphere. Scaling back gives **ΛA = 12π and Q = −8π**.
This last step is an external rigidity theorem. [Lean](Ceiling.lean)
checks the scalar implications with the geometric hypotheses explicitly
supplied. For an independently totally geodesic candidate Q ≤ 0 alone
suffices. In that case Q < 0 selects the large-area branch, and Q = 0
is impossible. The [product quotient](../README.md#a-control-with-the-same-reflection-area-and-surface-gravity)
illustrates why topology matters.

One strict drop can suffice with a verified regularity estimate. If
C(0)−C(2s) ≤ 4[C(0)−C(s)] down to arbitrarily small scales, halve
one observed positive drop repeatedly. A positive multiple of the
limiting second derivative must be strictly negative. Lean checks this
argument and the doubling inequality for a nonnegative cosine spectrum.

## Applying the test to an observer reading

In the [sign experiment](../../record_ball/README.md), both transverse
Fisher lengths at angle s are cos s times their values at zero. Hence
U = 2 cos²s. This realizes the ceiling and strict drop for that
statistical metric. More generally any setting-independent stochastic
processing contracts classical Fisher information by conditional
expectation of the score and Cauchy–Schwarz. Such a contraction need
not measure a proper spatial length. The [electric weight comparison](../../moving_surface/TRACE.md)
stays fixed under the field settings and gives no normal offset.

To use the theorem for OW-28 one must establish the common static
vacuum domain and that these or other apertures are proper baselines
on its parallel surfaces. Then only the sign and the area are needed.
A qualified horizon whose measured area excludes the proposed
[Level 202 value](../../static_cap/README.md) would falsify that
identification. The topology, physical comparison and scale have
not been obtained from the four colour stations.
