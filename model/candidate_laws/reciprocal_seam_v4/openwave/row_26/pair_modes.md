# Can a second mass calibrate the same six clocks?

**Two different mass coefficients are impossible in the closed six-amplitude model below.** This excludes a proposed way to infer a mirror-symmetric lapse profile from the colour guide. A second preparation with more amplitudes, a different response law or additional interactions is outside the argument.

[Exact checks](test_pair_modes.py) · [Measured impulses and action](pair_ruler.md) · [Tube coefficients](pair_area.md)

## 2a · Which second observation would count?

Use the [same comparisons](pair_ruler.md) of 288–291–290–481–483–480, including a continuing record on each wait. Each sender supplies a launch column. All receivers report both quadratures relative to the common reference. In the first field these calculated v4 follow-ups give a recurrence zₜ₊₁+zₜ₋₁=M₁ zₜ with g=1/√2 on every adjacent off-diagonal, diagonal (g,0,0,0,0,g) and zero elsewhere.

Suppose a second field also closes on **six complex amplitudes**. In the kinetic normalization let the two steps before a common phase rotation be any unitaries Uₐ,Uᵦ with Uₐ⁴=Uᵦ⁴=I as for the registered equal-charge colour layers with common electric phase removed. Permit a new constant rotation β. Set X=exp(−iβ)Uₐ and Y=exp(−iβ)Uᵦ. A single recurrence at both origins for all launch columns requires

    M₂ = X + Y† = X† + Y.

All six launch directions must be available. Equality just on a single prepared mode would not imply these matrix identities.

## 2b · Why a mass change would change the diagonal

Assume two minimally coupled scalar fields in the [same tube discretization](pair_area.md), with identical kinetic weights Kᵢ, stiffnesses, boundary terms and time units up to an independent positive overall action multiplier for each field. The mass term at site i is μ² Kᵢ Nᵢ². Rescaling each amplitude by the square root of its kinetic coefficient cancels the multiplier everywhere. Thus the difference of the two normalized recurrence matrices must be

    M₂ − M₁ = −(μ₂²−μ₁²) diag(Nᵢ²).

For different masses this would supply six lapse ratios. Require Nᵢ=N₅₋ᵢ>0. These are geometric hypotheses. A change in a guide's measured frequency gap alone does not supply them.

## 1 · Spectral obstruction

Write M=M₂. It is real symmetric tridiagonal with off-diagonal g. Its six eigenvalues are simple because the first component determines an eigenvector by recurrence.

**Fourth powers.** The Hermitian imaginary parts (X−X†)/(2i) and (Y−Y†)/(2i) coincide. This common operator commutes with both unitaries. Their possible eigenvalues are the same four rotated fourth roots. The imaginary parts −sin β, cos β, sin β, −cos β are distinct unless β is a multiple of π/4. With four distinct parts, each eigenspace of the common operator selects the same scalar for X and Y. Then M could have at most four eigenvalues.

For odd multiples of π/4, the Hermitian real parts of X and Y are g times Hermitian involutions R and S. For even multiples, the imaginary parts ±1 give M=0 on their subspaces. On the remaining subspace X,Y are themselves Hermitian involutions. In either case the nonzero spectrum is that of a scaled sum of two involutions. Since

    (R−S)(R+S) = −(R+S)(R−S),      (R−S)² = 4I−(R+S)²,

the eigenvalues occur in opposite pairs except possibly at ±L, with L=2g for odd multiples and L=2 for even multiples. Indeed R−S is invertible between the two eigenspaces away from the endpoints. No eigenvalue exceeds L in magnitude. Simplicity allows at most one zero. Hence either all eigenvalues pair, or there are two pairs, one zero and one endpoint.

**Sign of the shift.** M₁ has eigenvalues g times (2,√3,1,0,−1,−√3). A strictly positive diagonal addition makes the first four eigenvalues positive by the variational principle. Neither spectral pattern allows this. A strictly negative diagonal addition gives largest eigenvalue below 2g, so the only possible unpaired endpoint is −L.

**Reflection.** Write the diagonal as (x,y,z,z,y,x). The negative shift requires x<g, y<0, z<0. The even and odd blocks of site reversal J are

    M± = [[x,g,0],[g,y,g],[0,g,z±g]].

Their difference is positive of rank one. Eigenvalue interlacing is strict by simplicity of M. In decreasing order the parities therefore alternate +,−,+,−,+,−.

* With three opposite pairs, equal squares have opposite parities. This gives 0=tr(JM²)=4gz, impossible.
* Otherwise the order is (a,b,0,−b,−a,−L). Now tr(JM)=L=2g, ruling out the endpoint −2. The even block has eigenvalues a,0,−a. Thus x+y+z+g=0 and 0=det M₊=y[x(z+g)+g²]. Yet under that trace condition the bracket equals (g−x)(−z)−gy>0.

This proves the exclusion without assuming any particular eigenvectors for the proposed new field.

**Control and limits.** Change only the two waiting amplitudes of the first layer from 1 to −i. Both fourth powers remain identity. With β=π/4 the diagonal changes by −2g at the ends and zero everywhere inside. This altered rule realizes a nonzero semidefinite shift. It cannot supply the required strictly positive lapse at all sites. The result concerns exact matrices. Finite precision, non-mirrored profiles, a different clock, coupling to additional amplitudes, or layers without the fourth-power property require separate tests. No mass or gravitational response is measured by this exclusion.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_modes"
~~~
