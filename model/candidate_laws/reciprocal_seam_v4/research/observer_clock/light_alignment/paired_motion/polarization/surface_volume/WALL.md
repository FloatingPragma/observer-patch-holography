# Can an excitation at a wall imitate a rest reading?

**Yes.** With the same complete interior moves, ordering the two
surface marks and reflecting missing moves produces a line at M
for every fixed tangential pitch in the continuum limit. At nonzero
pitch its profile concentrates toward a wall. The propagating bulk
modes persist. A signed path measurement alone misses the difference.

[Scope](README.md) · [Bulk limit](LIMIT.md) · [Slab](slab.py) ·
[Wall detector](wall.py) · [Survey detector](survey_wall.py) ·
[Checks](test_wall.py)

## How to distinguish the readings

Use the [two homes](README.md) and the charged B seat. Let x be
depth from the lower wall. Give both copies the same tangential
wave exp(i p X) and amplitude proportional to exp(−p x), p = 1/4
in inverse chart lengths. Compare the two eigenvectors of σᵧ,
first minus, then plus, with every other setting fixed. Read the
complex return against the parked reference after 46 comparison
intervals. Each trial retains failures with the B weight of the
[occupied reader](LIMIT.md). In the control, use a flat tangential
launch with the [signed counter](../path_recoil/README.md) set to
the same p. A missing move contributes no phase.

The table gives the real part of the minus return less the plus
return. The irregular charts use the measured depth above their
smallest Z. Their boundaries have holes and several orientations.
The regular slab has depth 20 with unlimited tangential translations.

| Construction | Observer 0 | Home 1597151106 | Signed control, both homes |
| --- | ---: | ---: | ---: |
| 299 reports around 5854 | .006252 | .006249 | within .000003 of zero |
| All 11,778 reports | .022584 | .022580 | within .000003 of zero |
| Regular slab, 40 layers | .742886 | .742884 | within .000003 of zero |
| Regular slab, 320 layers | .796473 | .796476 | within .000003 of zero |
| Slab limit from the spectrum | .797628 | .797628 | zero |

The allowance on each sampled difference is .000018. The separate
imaginary difference on the full survey is −.026400 and −.026402.
The finite charts distinguish the tags. The regular slab is **not**
a quantitative explanation of those readings. Equal rest prices
would have missed the discrepancy.

On a finite chart the ordinary phase on an endpoint difference
is removable by a diagonal unitary. Its effect here is a change
of the loaded and read packet. The exact resting subspace after
this change has weight .728614 on the 299 reports and .050395
on the full survey for **either** tag. This follows by projecting
onto the two correspondingly rephased constant columns. Thus the
tag contrast comes from the rest of the spectrum there.

There is an exact control for any of these reflecting charts.
Complex conjugation followed by i σᵧ and interchange of the two
copies reverses the tag and interchanges directions d and −d.
In the signed counter the conjugation and copy change also
cancel the sign change of the phase on a given displacement.
This antiunitary preserves Q and Q Q† and exchanges the two
real-envelope launches up to a constant phase. Their spectral
probabilities and hence both response quadratures agree. In the
ordinary measurement conjugation instead sends p to −p.

## Which boundary condition follows from the moves?

Keep 1 ≤ r−l ≤ L, L = 2D/a with D = 20, a = 1/n. Allow all
tangential translates in the paired lattice. The two copies use
opposite real displacements. An attempt out of range interchanges
copies at the same report. Unfold them in order of increasing
separation on the first and decreasing separation on the second.
The resulting circle has length 2D, step a/2 and midpoint samples.
The first wall lies halfway between retained and excluded layers.
Write ε = +1 on (0,D) and −1 on (D,2D).

For fixed tangential Fourier variable k = (k₁,k₂) the per-interval
operator Q/a has the limit

    C = −c [ σ_z ∂ₓ + i ε(x) (σ_x k₁ + σ_y k₂) ].

The sign occurs because the same tangential coordinates are used
on both copies. Normal displacements follow the unfolding on both.
In the signed counter the additional sign cancels ε. Its limit
has ε replaced by 1. The derivative acts on periodic H¹ functions.
The charge Hamiltonian has diagonal blocks −M, M and off-diagonal
blocks C†, C. The following steps justify use of this continuum
operator for the bounded-pitch reader.

1. On smooth periodic functions, Taylor expansion in the interior
   gives C from the second moment 2c I. Only four rows per tag can
   cross a wall. There the reflected and continued samples differ
   by O(a) by continuity, and the missing tangential phase differs
   from unity by O(a). After division by a the error on those rows
   is bounded, hence O(√a) in the weighted norm. The adjoint has
   the same property by reversing the shifts. The limiting
   Hamiltonian is self-adjoint on periodic H¹, since the free
   derivative is self-adjoint with its Hermitian coefficient and
   the mass and tangential terms are bounded Hermitian additions.
   Smooth periodic functions form a core.
2. Identify arrays with piecewise constants by the norm-preserving
   cell embedding. At either imaginary resolvent point ±i,
   approximate an input by (H ± i)f on the core. The finite
   resolvents have norm at most one. Applying them to sampled
   (H ± i)f recovers f in norm by the preceding estimate. Density
   proves strong convergence with projection onto the cells.
   By sums and products of these resolvents this gives convergence
   for continuous functions vanishing at infinity. Cut off the
   spectral tails of a fixed packet first. Their probabilities
   converge to zero as the cutoff grows by approximation of the
   identity and conservation of total norm. This extends the
   comparison to the bounded positive-band return, using the
   common gap M about zero to smooth its step. The result also
   integrates over fixed bounded tangential wave packets.
3. A direct estimate excludes extra bounded-energy modes hiding
   between samples at fixed k. At k = 0, sum all moves by change
   of separation. For σ_z = +1 write T for an unfolded step,
   U for the actual attempted double step and u = g/16.
   The sum is

       Q/u = 6(I−T) + 2(I−T†) + (I−U).

   The other tag gives its adjoint. A double step takes two
   successive edges away from a wall. At its last two starts
   it takes three and one respectively. Cauchy on each path
   bounds the squared difference by the path length times
   its edge sum. Each edge receives total weight at most five
   for L ≥ 3. Thus ‖(I−U)f‖ ≤ √5 ‖(I−T)f‖. The reverse bound
   for Q is u(4−√5) ‖(I−T)f‖ ≤ ‖Q f‖. It also holds for Q†.
   Restoring k costs at most a W |k| in operator norm.
   Since H² separates Q†Q and Q Q†, normalized vectors with
   bounded energy norm have ‖(I−T)f‖ = O(a). Their linear
   interpolants are bounded in H¹ on the circle. Compactness
   in L² and testing against the core identify every bounded
   eigenvalue subsequence with a continuum eigenpair. Orthogonal
   vectors retain orthogonality. This rules out weight confined
   to a vanishing number of physical lengths at fixed k. A
   finite thickness proportional to 1/|k| is still possible.

These estimates concern each fixed physical tangential pitch.
They give no uniform exclusion for tangential pitches diverging
under refinement. The two copies and their reflection are
design choices.

## The wall line and the bulk spectrum

Rotate the tag around the normal so k = (p,0), p > 0. Put
b(x) = min(x,2D−x). Since C† = −C, both zero-mode equations reduce
to f′ = p ε σᵧ f. Each sign τ of σᵧ gives one periodic solution

    f_τ(x) ∝ exp(τ p b(x)) |τ⟩.

At p = 0 these become the two constants. For p > 0 the solutions
are biased toward opposite walls and each gives the positive B
reader frequency M and unit residue. Its derivative in p is zero.
Thus a tangential **phase gradient** here need not yield tangential
group motion. For the minus tag the probability within depth d
of the lower wall tends to (1−exp(−2pd))/(1−exp(−2pD)).
At d = 2 it is .632149. On a half-space only the decaying
solution is normalizable at the near wall.

For completeness, on either half C†C/c² acts as −∂²+p².
Across a wall a derivative jumps by τ p times the jump in ε
times the continuous value. This follows by requiring C f
continuous. Odd functions under x ↦ 2D−x vanish at the walls
and restrict to Dirichlet sines. Even functions obey
f′ = τ p f at both ends of [0,D]. Besides the exponential
they have the standing waves

    cos(qx) + (τ p/q) sin(qx),    q = jπ/D,   j = 1,2,…

Indeed the second end gives (q²+p²) sin(qD)/q = 0.
At q = 0 its limit is p²D, and at imaginary q only q² = −p²
survives. Equivalently, on the full circle multiply the two
free propagation matrices and the opposite jumps. The trace
is 2 − (4+(2p/q)²) sin²(qD), as checked in
[SurfaceVolume.lean](SurfaceVolume.lean). The finite interval
operator has compact resolvent, so this exhausts its modes.
The other positive frequencies are √(M²+c²(p²+q²)).
For the signed counter the normal circle has ordinary Fourier
modes with the same bulk frequencies including j = 0. Its
lowest frequency at p = 1/4 is .04611929.

## Checking the prediction without selecting an eigenvector

Keep the same normalized minus envelope for **both** tags.
For the plus tag the squared overlap with its own wall mode
is (pD/sinh(pD))² = .0045404. On the half interval let
A² = 2p/(1−exp(−2pD)). The coefficient on the jth even
standing wave is

    2 A p (1−(−1)ʲ exp(−pD)) / (p²+q²) × √(2/(D(1+p²/q²))).

This follows by integrating the cosine and sine separately.
Odd waves have zero overlap. For the counter use the normalized
cosines including the constant. Multiply each squared coefficient
by the B weight and the phase at 46. The unused squared norm
after 2,048 terms bounds the complex tail by 10⁻⁹ in the replay.
The continuum real returns for minus and plus are .288843
and −.508784. No finite mode selection enters the launches.

Independent diagonalization of all reflected shifts gives

| Layers | Lowest energy | Next after the doublet | Minus weight in doublet | Plus weight in doublet |
| ---: | ---: | ---: | ---: | ---: |
| 40 | .02890974 | .05160758 | .989929 | .005269 |
| 80 | .02810774 | .05160007 | .996906 | .004729 |
| 160 | .02786660 | .05159668 | .999134 | .004589 |
| 320 | .02780079 | .05159565 | .999770 | .004553 |

At 320 layers the normalized projection of the minus launch
puts .631702 within two lengths of the near wall. These weights
audit the proposed explanation. The two homes compare the
quadratures inclusive of all modes.

## A propagating control

At zero tangential pitch send one full normal cycle around the
unfolded circle, k = 2π/40. For the normalized sampled wave,
the true double shift differs from two single steps on four
rows by at most |k|a/2 per unit amplitude. Thus its residual
under either Q/a or Q†/a against the uniform symbol is at most
u |k|/√(2L). In the Hermitian dilation with off-diagonal Q and
Q† use the two trial eigenvectors of the uniform symbol at
±s/a. Each has that residual. The one-rail input is their
equal superposition. Since √(M²+x²) is 1-Lipschitz, its RMS
energy difference from the bulk target is bounded by √2 times
the residual bound plus δ from the [bulk estimate](LIMIT.md).
The return uses the same derivative bound as the bulk reader.

At 40 and 640 layers the RMS errors are .000813 and .000215
against bounds .001299 and .000306. The common limiting frequency
is .03614815. The largest combined probability of the two outside
layers in the first three normal modes of one decoded tag goes
from .100035 to .006250. This question probes the outermost layer
only. The wall detector instead keeps a fixed physical depth.

## Can a different reflection remove the wall line?

**Yes on the ordered slab.** Keep the same two copies and flip
copies at a rejected move. On the second copy advance the two
surface marks by (b,r,l) for an attempted (b,l,r). This exchanges
the two transverse increments. In the recovered frame it reverses
only the normal component of d. The separation changes just as
before. Every blocked move still has a blocked reverse because
the slab is unlimited in the tangent directions. Now both copies
move in the same tangential direction. The ordinary Fourier
matrix of this [mirror rule](mirror.py) is exactly the signed
control matrix of the original slab at every pitch and spacing.
Consequently its ordinary reading retains the normal spectrum
and loses the flat wall branch at nonzero tangential pitch.
The numerical comparison constructs both paired marks, checks
the reverse addresses and displacements, and tests the matrix
identity. The original and changed matrices differ by .03653
in the largest absolute entry at p = 1/4 and n = 1.

**A finite chart has a precise obstruction.** Assume distinct
positions in Euclidean space, a common reciprocal move graph on
both copies, a fixed relabelling T of directions preserving
opposites on the second copy and a copy flip at the same report
for every missing move. Demand that the opposite attempt undo
each step. Let A_d be the start positions allowing real move d.
Then A_−d = A_d + d by reciprocity. For the two copies to reverse
each other's missing attempts requires A_d = A_−Td and
A_−d = A_Td. Hence

    A_d = A_Td + Td = A_d + d + Td.

A nonempty finite set cannot be invariant under a nonzero
translation. Take the point maximizing projection onto that
translation. Thus T d = −d on every used direction. This
explains why the original rule reverses all three components
in this class. For an unlimited or periodic plane the last
step of the proof fails.

| Bank | Reports with a failed reverse test | Directed mismatches | Undirected moves | Pure normal moves |
| --- | ---: | ---: | ---: | ---: |
| Around 5854 | 216 | 964 | 776 | 134 |
| Full | 10,630 | 78,128 | 56,458 | 6,421 |

Both homes find 16 distinct sets of permitted starts.
Each mismatch counts one report and attempted direction where
availability on the first copy differs from reverse availability
on the second. Deleting edges to make the mirror reciprocal under
these rules would leave at most the pure normal moves and lose
the three-dimensional response. A position-dependent rule, extra
ports, different return address or additional copies would be
separate constructions. The argument does not exclude them.
