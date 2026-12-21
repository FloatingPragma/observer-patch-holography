# Which duration survives a change of unresolved channels?

The field at the seam in the opposed triplets experiment has two
columns. The aggregate readings admit several resolutions. They
bound exactly what the choice of a resolution can do to the
separate clock. The final law remains open.

## 1 · Substrate

Use a common orientation. First move both entrance columns to
the same link frame and through the half turn of the [single transfer](INTERVAL.md).
Call the resulting two by two matrix M. The middle comparison
conserves N = tr(M M†) and the magnitude d = |det M| is the
one recorded at the entrances. Discard N = 0 which contributes
no length. For column j let N_j be its squared norm and let
(x_j,y_j,z_j) be its real unit sphere coordinates. Specifically
x and y are the real and imaginary parts of twice the first
entry times the conjugate of the second, divided by N_j. The
last coordinate is the difference of the two squared magnitudes
divided by N_j. A silent column has zero weight.

The three components (x,y,z) averaged with weights N_j/N are
fixed by M M†. Replacing M by M U for any unitary U on the two
columns leaves every such aggregate unchanged. The two columns
may be mixed for the comparison and unmixed on exit. This is a
choice of reader. The actual field need not be invariant under
inserting a change of basis and omitting the inverse.

### Both endpoints of the clock range

Write n for transmission, b for mixing, so b²+n²=1 and b≥0.
For each pure column its signed displacement is n z_j. Its
length weighted by N_j is

    L_j = N_j sqrt(1−n² z_j²)
        = N_j ‖(b,n x_j,n y_j)‖.

The triangle inequality on the second expression and concavity
of the first give

    N sqrt(b²+n²(x²+y²)) ≤ Σ L_j ≤ N sqrt(1−n² z²).

Each endpoint is attained. At the lower one take two unit sphere
points with the given x and y and both possible signs of the third
coordinate. Choose their weights to give z. At the upper one fix
z and y, then use both signs of the first coordinate and choose
weights giving x. If the two choices coincide a single point
suffices. Each point gives a normalized two-entry vector by taking
the square roots of (1±z_j)/2 and the relative phase from x_j,y_j.
Multiplying by the square root of the weight gives the columns of
a second matrix T with T T† = M M†. If M is invertible, M⁻¹ T
is unitary. If it has rank one, the surviving row of each matrix
in the common left singular basis has the same length and a unitary matching them
extends to their orthogonal complements. Continuity and connectedness
of the unitary group give every intermediate length.

The lower endpoint is the norm of the **sum** of the two original
fringe vectors R. The upper endpoint is the center interval times N.
Their squares differ by 4 n² d². A single contact therefore fixes
a basis-independent separate length exactly at rank one, or at
zero transmission. The earlier uncorrected contact instrument
answers a different, precise question. It measures the minimum
over these resolutions.

## 2a · Observer measurements and effective quantum fields

### Two physical comparisons realize the bounds

Use the raw two by two entrance and exit arrays f,g with rows
(u,x) and (y,v) respectively, as in the [probe construction](PROBES.md). If the controller
may align the vectorized arrays, the maximal interference is
‖f‖_F ‖g‖_F, the upper endpoint. Now impose the same two by two
comparison V on each column. The response is

    Re tr(f† V g).

Its maximum over contractions is the sum of the singular values
of f g†. To see this, take a singular value decomposition and
bound each real diagonal contribution by one. The unitary given
by the left singular basis times the adjoint of the right basis
attains the bound. The square of that maximum equals

    tr(f† f g† g) + 2 |det f det g|.

The columns obey f† f = M†(I+n Z)M and g† g = M†(I−n Z)M with
Z = diag(1,−1). Thus |det f det g| = b² d². For two by two
matrices, tr(A) tr(B) − tr(AB) is the linear coefficient in
det(A+t B). With A=f† f, B=g† g the coefficient is 2(1+n²)d².
Subtract twice b²d². The squared unrestricted maximum exceeds
the squared common maximum by 4n²d², proving the common probe
reads the lower endpoint. This probe uses only the incident
and outgoing quadratures. The pressure prediction uses the
entrance determinant and intensities. It uses no singular vectors.

For a real detector the inequalities are broadened as in the [probe construction](PROBES.md).
The singular directions at ties have no unique values. Both
calibrations and the common maximum at first order are unchanged
in exact arithmetic. Individual finite perturbations may depend
on the selected maximizer and are compared within the finite
difference error, not by comparing singular vectors across builds.

## 2b · Emergent consensus universe

For a fixed history these bounds also apply to the sum over time.
If each contact can choose its own resolution and undo it before
the next one, all lower and all upper optima can occur together.
The difference between terminal phase responses can then rule out
the hypothesis that every such choice gives a common reading.
This result does not compare histories in which the choice itself
changes the propagated field. A transported channel label or a
constraint relating apparatus at different contacts would restrict
the admissible class. The proof gives no reason by itself to call
one of the endpoints the proper time of a physical particle.
