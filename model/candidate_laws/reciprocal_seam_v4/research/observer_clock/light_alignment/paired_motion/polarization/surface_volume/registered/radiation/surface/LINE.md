# When does the delivered charge retain a spectral line?

**For the three registered drives a thermal field removes
the line on the flat extension. The layered extension
retains a line at every finite temperature.** Both
answers concern the same delivery and parking gates,
with the exterior specified in [the experiment](README.md).
The charge contributes its sharp free factor. Motion
with radiation along the trajectory lies outside this
calculation.

## A test on electric records

Let C be face by seam incidence, A the area matrix,
L = CCᵀ and r = Cj. On both networks the degree is
at most six times area. The inequality (a−b)² ≤ 2a²+2b²
bounds the spectrum of CᵀA⁻¹C by 12. Use its measure
μ on j. By the [return identity](../EXTERIOR.md)

    R(v) = rᵀ(L+vA)⁻¹r = ∫ λ/(λ+v) dμ
    S(v) = ∫ λ/[(λ+v)(λ+2v)] dμ
    S(0) = ∫_{λ>0} dμ/λ.

The last line follows by monotone convergence. On a
finite connected network solve Lp = r and subtract
the area mean. Then S(0) = pᵀAp. More generally the
two positive rates give the area inner product of
the corresponding potentials. This proves the
[direct check](returns.py) on the filtered records.

On oscillating modes keep ω = 2 asin(√λ/6) and
dν = dμ/(12 sin ω) from the [electric step](../HELD.md).
Use a Gaussian field with mean occupation
n = 1/(exp(ω/T)−1) at T > 0 and zero at T = 0.
T is specified in the principal energy units of a field
write. Hold the static sector fixed. After factoring
out its price and the charge phase, the interference is

    F(t) = exp ∫ [(cos(tω)−1)(1+2n) − i sin(tω)] dν.

This follows from the Gaussian displacement average.
Equivalently, on each oscillator average the vacuum
over a circular complex Gaussian of coherent amplitudes
with mean squared modulus n. For displacement ξ the
extra characteristic factor is exp(−n|ξ|²). Here
|ξ|² = 2(1−cos(tω)) times the one-mode occupation
added by the kick. At each fixed t the integrand
against positive-mode μ is bounded up to zero.

At T > 0 the total jump intensity ∫(1+2n) dν is
finite precisely when S(0) is finite, since ω and
sin ω are comparable to √λ and n is asymptotic to
T/ω. At T = 0 use ∫ dμ/√λ over positive modes.
The test distinguishes the presence of a point mass
in the spectral distribution.

* With finite intensity take independent Poisson jumps
  of +ω and −ω with intensities (1+n)dν and n dν.
  No jump has strictly positive probability. The line
  at the compensated frequency has at least this weight.
* With infinite thermal intensity, split off the
  symmetric jumps with intensity 2n dν. Their squared
  sizes have finite integral, so successive independent
  bands accumulating at zero have a mean-square limit.
  The remaining positive jumps have finite integrated
  size. Almost surely there are infinitely many nonzero
  symmetric jumps, since the Poisson counts above
  decreasing cutoffs grow without bound in probability
  and are monotone. Condition on sizes and all signs
  except m of them. The m independent fair signs
  giving any one sum form an antichain of subsets.
  A uniformly ordered chain of initial segments visits
  at most one of them. Each subset of size k is visited
  with probability 1/binomial(m,k), so the probability
  of the sum is at most binomial(m,⌊m/2⌋)/2ᵐ, tending
  to zero. Wrapping angles modulo 2π preserves absence
  of atoms by countable additivity.

A holder can test the line without fitting a peak.
Measure both quadratures at each stop and average
|F(t)|² for t = 0 to N−1. This is the integral of
the arithmetic mean of exp(−it(x−y)) on two
independent draws from the spectral law. The means
are bounded by one and converge to the indicator
of equal frequencies modulo 2π. Thus the limit is
the sum of squared atom weights. Finite contrast or
a finite fitted frequency gives no such limit.

## Why the measured flat patch loses the thermal line

On the ordinary triangular lattice the Laplacian has
symbol g from the [surface derivation](MEMORY.md).
It vanishes only at the origin on the Fourier torus,
quadratically there. Lift the local drive to
individual vertices, writing s for any such lift.
The permitted s have the prescribed sum r on each
merged face and vanish on all other singletons.
Only finitely many entries can vary. Every s has zero
total and Fourier transform O(|k|) at the origin.

For v ≥ 0 minimize the normalized Fourier integral

    Eᵥ(s) = ∫ |ŝ(k)|²/(g(k)+v) dk/(2π)².

The result is R(v). Indeed, writing P for the copy
of a merged potential on each vertex, the constraints
are Pᵀs = r. Stationarity in each zero-sum variation
forces the potential with transform ŝ/(g+v) to agree
on each merged face. Summing its equations gives
exactly the merged solve since A = PᵀP. At zero the
potential transform is locally integrable and the
energy finite. The quadratic forms converge on the
finite space of drives by dominated convergence and
are bounded below by the squared norm divided by 9+v.
Here g ≤ 9 follows from |1+exp(ix)+exp(iy)|² = 9−g.
The minimizing lifts sᵥ therefore converge to s₀.

The difference R(0)−R(v) lies between
E₀(s)−Eᵥ(s) evaluated at s₀ and at sᵥ, respectively.
The latter is O(v log(1/v)) by integrating v/(|k|²+v)
near zero in two dimensions. This gives a finite vacuum
exponent by the [return integral](../EXTERIOR.md).
If d = Σ x s₀(x) is nonzero, the transform has a
nonzero linear term −i k·d. On an angular sector the
former bound is at least a positive constant times
v log(1/v). Consequently [R(0)−R(v)]/v tends to infinity.
By its spectral integral its limit is also S(0).

### A finite certificate for d

The [integer check](certificate.py) uses the square
−32 through 31 on each axis. A potential equal to zero
outside gives the lower bound B₋ on R(0) by evaluating
twice its pairing with r less its energy, including
every link leaving the square. A flow f on internal
edges with exact merged divergence r gives the upper
bound B₊ = Σ f² by completing the square. Sparse solves
suggest potentials. Round them in units of 2⁻³⁵ and
repair the flow residual on a tree. The check verifies
the full divergence, energies and inequalities with
integer or rational arithmetic.

Let s be the unmerged divergence of f. Then E₀(s) ≤ B₊
by projection onto gradients, or by applying Cauchy
to the Fourier divergence. Orthogonality at s₀ gives

    ‖s−s₀‖² ≤ 9 E₀(s−s₀) ≤ 9(B₊−B₋).

Subtract the mean of the first coordinate separately
on every merged face. Its squared sum H is finite,
since singletons contribute zero. The computed first
moment of s thus has squared error at most
9H(B₊−B₋) against d₁.

| Gate | Trial first moment | Error at most | Certified d₁ |
| --- | ---: | ---: | ---: |
| Addition | −1.076987 | .403763 | < −.67 |
| Withdrawal | −.744444 | .316845 | < −.42 |
| Joint | −1.821431 | .717711 | < −1.10 |

The interval includes rounding of the displayed centre.
This excludes cancellation at the actual two drives
in the specified flat extension. An altered set of
merges calls for a separate certificate.

## Why the shared third direction retains a line

On the homogeneous layered lattice the symbol is
g(x,y)+2−2 cos z. The measured mergers and removed
perpendicular links change only finitely many entries.
Take the finite-energy potential p representing the
drive in the closure of compact gradients. It exists
because the drive is a finite sum of differences
along edges, bounded by the energy norm. Explicitly,
project the unit driving flow onto this closed space.
The resulting gradient integrates to a potential since
each finite cycle has zero circulation. Testing against
point potentials gives the merged divergence equation.

Lift p to the unmerged lattice, restoring the missing
links for this argument. Its energy stays finite. Its
ordinary Laplacian is a finitely supported source s,
since away from the changes the equation is homogeneous.
The source sums to zero. Summing the equations over
each merged component recovers r, with only opposite
contributions from the finitely many restored links.
Thus ŝ is O(|k|), and dividing by the homogeneous
symbol gives at most O(1/|k|). Its square is integrable
in three dimensions. The resulting square-summable
potential agrees with p up to a constant. Each first
difference of the discrepancy is square summable and
harmonic on the homogeneous lattice. Its transform
vanishes off a single point and hence almost everywhere.

Choose that square-summable representative. The areas
are bounded, and using p as a trial potential at v > 0
gives R(0)−R(v) ≤ v pᵀAp. This bounds S(0), including
for the joint drive. The single connected exterior
enters the zero-total argument. Separate reservoirs
carrying uncompensated monopoles need a different test.

## Which limit describes the finite experiments?

At any fixed range the large periodic networks agree
with the infinite network. All moments of the bounded
seam operator therefore converge. To separate true
static weight from modes approaching zero, the static
responses must also converge. A compact trial potential
fits every sufficiently large period and gives the
lower limit. For the upper limit normalize finite
maximizers at one vertex. Their energies equal R(0)
on each box and are bounded by ‖j‖². Along a subsequence
approaching the upper limit they converge on every
finite set by fixed-path bounds. The limiting potential
has energy at most the lower limit of those energies.

Every finite-energy gradient on either infinite network
is approximable by compact gradients. On the homogeneous
lattice project onto the closure of those gradients.
The remainder integrates along paths and has zero
divergence. Its harmonic first differences vanish by
the Fourier argument above. Finitely many missing edges
can be restored at finite cost. For finitely many merges,
adjust the approximating potentials to equality within
each merged face. The required changes tend to zero
along fixed paths. This proves the density assertion.
The limiting potential is thus admissible in the
static variational bound, proving the upper limit.

The positive spectral masses converge as well, since
they equal the static responses. Their integrands at
fixed t extend continuously to zero. This justifies
taking the size limit in the Gaussian interference
before testing the long record. Every finite box alone
has discrete frequencies.
