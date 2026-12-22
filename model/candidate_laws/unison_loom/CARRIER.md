# The carrier reappears in Loom's surface dipole

**Yes, for a specific set of comparisons.** The first nonconstant
spatial band of the central field, restricted to the twelve original
corners, gives exactly the rank-three slow projector of the icosahedral
carrier, up to scale. This holds on both delivered layouts without
fitting a round embedding. Home 0 and the other receiver can use it
to construct a common three-dimensional chart of response differences.
A spatial range measured by echoes, a continuous depth momentum and
a source of gravity are further questions.

[Plan](CARRIER_PLAN.md) · [Exact arithmetic](slow_band.py) · [Certificates](slow_band.json)
· [Measurements](carrier.py) · [Results](carrier.json) · [Rank test](plane.py)
· [All rank controls](plane.json) · [Checks](test_carrier.py)

## 1 · Which slow band?

In the [screen paper](../../../paper/screen_microphysics_and_observer_synchronization.tex),
**prop:cell**, **prop:bands** and **thm:completion** concern one
twelve-port cell. Its adjacency A has eigenvalues \(5,\sqrt5,-1,-\sqrt5\).
For a uniformly chosen internal seam the mean load update is
\(I-(5I-A)/60\). On zero-sum inputs the slow projector is
\(G_+/4\). The entries of \(G_+\) at graph distances 0, 1, 2 and 3
are \(1,1/\sqrt5,-1/\sqrt5,-1\). The other rank-three projector
\(G_-/4\) reverses the middle two signs. Equal dimension would not
decide between these spaces.

Loom's global sphere has twelve original corners. They have the
same graph as the twelve ports after identifying the subdivided
edges. They are separate from the internal port labels of each home.
Recover the graph from the received triangles and vertex degrees.
The comparison uses the graph isomorphism, with no preferred global
orientation imposed on individual observers.

The [measured electric balance](BALANCE.md) couples the central
circulation to the loop reports through \(C M^{-1}\), with C the
oriented seam by corner incidence and \(M=\operatorname{diag}(d)/6\)
for the degrees d. Thus \(K=C^TC\) enters the force after taking a
curl. Use the first positive generalized eigenspace \(K V=M V k^2\),
\(V^TMV=I\). The observation below concerns this spatial operator.
The term slow refers to the carrier's mean repair eigenvalue. A
temporal decay rate for the driven nonlinear recordings does not
follow from k.

**Exact result.** Write R for insertion of the twelve original
coordinates in the full corner space. On the 42- and 162-corner
meshes, V has three columns and
\[
 (R^T V)(R^T V)^T=cG_+,\qquad c>0 .
\]
In particular the three slow coordinates on the twelve corners
recover the entire dipole, up to a common basis. The proof needs
no spherical harmonics.

1. Let n be the shortest nonzero distance between original corners,
   2 or 4. Rational symmetric elimination on
   \(6n^2K-7\operatorname{diag}(d)\) has four negative pivots and
   no zeros. There are four modes below \(7/n^2\), including the
   unique constant on the connected graph.
2. Set \(T=60I-5M^{-1}K\). Its diagonal is 30 and each neighbour
   entry is \(30/d_i\), so its powers use integers only. For
   \(0\le j<\dim K\) the entries of \(R^TT^jR\) depend only on
   original graph distance. The certificate checks every entry.
   Spectral projectors are polynomials of this degree range because
   T is self-adjoint in the M inner product. Their corner restrictions
   consequently lie in the same four distance matrices. They are
   scalar on each carrier band by the cell identities. All roots
   have the same mass \(5/6\), so a restricted orthogonal projector
   gives a positive semidefinite matrix up to that common factor.
3. For \(Y=T^jR\) compress \(7\operatorname{diag}(d)-6n^2K\)
   by \(Y^T(\cdot)Y\). If the four distance entries are a, b, c, e,
   its slow eigenvalue is \(a-e+\sqrt5(b-c)\). This is strictly
   positive at j = 2 on L1 and j = 7 on L2, checked by integer
   signs and squaring. Slow inputs have zero total and stay
   M-orthogonal to the constant. Their Rayleigh quotient therefore
   requires a positive, subthreshold eigenspace with nonzero
   overlap at the roots. Its restricted projector acts by a
   nonzero scalar on all three slow directions. It consumes all
   three available nonconstant dimensions. This proves both the
   degeneracy and the claimed restriction.

The normalized root Gram errors are below \(9\times10^{-15}\) in
floating point. The integer argument establishes equality. Refinement
beyond these levels needs a new certificate or a uniform proof.

**Control on actual scheduling.** One full Loom pass averages each
partner pair in expectation, in the recorded appointment order.
This follows for both odd and even sums, conditional on the
incoming pair. Multiply these averaging maps. Start with an
orthonormal basis of the centred home patterns obtained by averaging
V at each triangle. The Frobenius norm of the part outside this span
divided by the norm of the output is 18.3–18.8% on L1 and 8.76–8.93%
on L2. Thus a full ordered load pass does not preserve the span.
The single random internal-seam theorem does not describe this sweep.

## 2a · Do the reports contain three signal directions?

The same [eight settlements](manifest.json) supply the paired
electric reports. Fix the frame by positive triangular factorization
at original corners 0, 1 and 5. Project each closing and next opening
average onto \(CV/k\). For each matched pair add them and scale by
\(\sqrt{s/2}\) to give a row of Z. Subtraction gives the control.
The control cancels the entire signal. Conditional on all comparison
contrasts and transfers the measurement errors are independent
standard normals, including after projection. The stopping rule
uses none of these errors.

If the noiseless rows lie in any one plane through zero, some unit
normal u has \(Zu\) pure noise. Thus \(\lambda_{\min}(Z^TZ)\)
is at most \(\|Zu\|^2\), with the latter chi-squared on the number
of rows. A large minimum rejects the whole class without fixing
a normal from the answers.

| Panel | Paired rows | Minimum | Upper bound on null tail | Difference control tail bound |
|---|---:|---:|---:|---:|
| L1 | 54 | 47.93 | 0.706 | 0.927 |
| L2 | 358 | 605.89 | \(5.03\times10^{-15}\) | 0.962 |
| L2 without L2-6093 | 194 | 253.83 | 0.00252 | 0.815 |

Allowing a **different** plane in each settlement weakens the
uncompressed test. The sum of separate minima is 372.18 on L2,
with conservative tail bound 0.292. We checked two time averages
after seeing that result. Each uses an orthonormal temporal basis
independent of detector noise. One spans predicted means through
write 24, the other uses consecutive eight-write blocks as in the
[map](SURFACE.md), including each final partial block. For affine
planes remove the constant before orthonormalizing.

A sharper bound applies after either projection. In coordinates
with the true normal last, regress the last column on the first
two. The last column is pure noise independent of the others.
The residual sum of squares has \(n-2\) degrees of freedom for n
retained rows above two. It upper bounds the minimum eigenvalue
because the regression contrast has norm at least one. Sum over
settlements, assigning zero to a test with at most two rows.

| L2 reader, separate planes | Sum of minima | Degrees of freedom | Tail bound |
|---|---:|---:|---:|
| Short nonlinear forecast | 4.38 | 4 | 0.357 |
| Eight-write blocks | 62.85 | 39 | 0.00911 |
| Blocks with separate offsets | 57.28 | 35 | 0.01014 |
| Blocks without longest run | 36.07 | 20 | 0.01511 |
| Blocks of pure noise differences | 18.84 | 39 | 0.997 |

These are exploratory, overlapping comparisons without a correction
for trying several readers. No individual L2 block test rejects a
separate plane at 5%. The smallest individual bound is 0.05059.
The common-frame result is stronger. All these tests concern
signal dimension in this measurement basis.

## 2b · A finite shared chart

Use the panel, Gram and anchor construction in
[SurfaceHistoryReconstruction.lean](../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean)
and **thm:surface-history-reconstruction** in the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).

* Receivers 0 and 79 or 319 match origin versions after delivery.
  At every third appointment of a home, its own report gives its
  outgoing load and the partner's report gives the same load.
  Order the first table by home and the second by reporting partner
  and slot. The sharp label calibrations are the identity and this
  permutation, each with transpose as inverse. The two tables give
  the same nonnegative placement weights after division by total
  load. These are two readings of the same transactions.
* Let H be V averaged over each home's corners and y the sequence of
  three projected closing readings. A home's response vector is
  its row of \(H y^T/\sqrt{T}\) over T active writes. Define its
  distance to another home by the root mean squared difference.
  From the squared distances about home 0 form the centred Gram
  matrix. Three positive pivots give the anchor factorization.
  The remaining entries are reconstructed to within \(10^{-14}\)
  in all eight runs. This checks the same table used for the
  factorization. The least dimension of these responses is three.
* Multiply the resulting coordinates by each placement table.
  The means agree to within \(2\times10^{-16}\). Take differences
  per active origin index with unit spacing in both panels. These
  are changes in a mean response per recorded event. No physical
  velocity or synchrony of distant proper clocks is assumed.

The filter is essential. Without it the centred home response ranks
range from 6 to 161. With it even the pure-noise differences have
rank three on all eight runs. This is why a chart alone could give
a misleading answer and why we tested signal rank separately.
Neither the distance between response vectors nor the velocity
of their mean has been identified with an echo or a free trajectory.

## Which triple enters the loop ruler?

In [the local code](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) the triplet uses the slow
axes N, while the two-level block uses the conjugate axes M.
On a common labelled graph, \(AN=\sqrt5 N\) and \(AM=-\sqrt5 M\).
The [Fisher ruler](RULER.md) uses that second block. No common
orthogonal rotation changes the sign of pairwise products.
Replacing M by N in the opening hexagon prediction while keeping
angles, gain, phase and order fixed loses 52.45 nats on 600 L2
reports. Reflecting N loses 69.66. Keeping only the signs of the
phase-corrected reports gives losses 25.39 and 34.59. Dropping
L2-6093 still leaves 37.76 nats against N with the full readings.

Thus the carrier gives a preferred dipole representation for the
surface calculation. The two-block detector supplies a different
three-dimensional parameterization. The [depth construction](DEPTH.md)
needs a normal response and its spectral pairing. A dipole on a
two-dimensional surface already has three components. Nothing here
identifies the third component with that missing normal translation.

~~~sh
python -B -m model.candidate_laws.unison_loom.slow_band
python -B -m model.candidate_laws.unison_loom.carrier
python -B -m model.candidate_laws.unison_loom.plane
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/unison_loom/test_carrier.py
~~~
