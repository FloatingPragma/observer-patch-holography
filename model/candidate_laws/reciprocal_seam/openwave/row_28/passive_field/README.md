# Entropy of the field on a quiet two-face cut

**The passive field has positive entropy on this cut, between
0.000351 and 0.098021 nats after conditioning on total centred flux.**
This holds for every finite connected completion of the measured
neighbourhood on the c2–c5 vacuum branch. Its density has a largest
eigenvalue above 0.98049. Even allowing a change of tensor coordinates,
its trace distance from any density containing a maximally mixed
factor of dimension at least two exceeds 0.48049.

[Bounds](record.json) · [Exact reader](measure.py) · [Checks](test_passive.py) ·
[Undriven material comparison](../reference_entropy/undriven/README.md)

## Why ordinary field entropy and an edge factor differ

The [finite entropy split](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L29-L65)
uses a factor I/d **inside** a specified central sector. At any finite
cutoff the c5 ground in a fixed field sector is Gaussian. Restriction
to finitely many linear quadratures and conditioning on commuting
linear centre readings leaves a Gaussian on the remaining canonical
pairs. This follows by marginalization and Gaussian conditioning of
the characteristic function. Remove deterministic relations before
conditioning. The conditional means can depend on the readings.
Displacements leave the spectrum unchanged.

By canonical Gaussian diagonalization, each retained mode with
symplectic eigenvalue ν has occupation n = ν−1/2 and eigenvalues
(1−r)rᵏ, r = n/(1+n), k = 0,1,… . Even for equal frequencies,
the product has a **unique largest eigenvalue**, from all k = 0.
A factor I/d would repeat the largest eigenvalue at least d times.
Thus this exact factor has d = 1 in each such sector. This applies
to any finite number of modes with finite covariance, including pure
modes. It does not say the total quantum entropy is zero.

A product with pure local held pairs does not alter the argument.
The [primary cut](../reference_entropy/undriven/README.md) resolves
one inside stock word per shared crossing label. If in each such
sector all remaining field changes are displacements and interior
operations preserve the regional spectrum, the same conclusion
holds for their product. The sharp electric change archive does not
measure a sharp absolute electric field jointly with the c5 vacuum.
Nor does it prove those conditions for an arbitrary mixed matter
and field instrument. The test below uses a region with no strict
birth at any of its ten owners and the declared field **before**
births. No driven transfer or population selection enters.

## The minimal canonical field comparison

Use faces 0 and 1 of the [Level 202 survey](../quantum_words/ports.json)
around observer 0 (1597151118). Both are unit hexagons. Their common
link is 1597150785–1597151106. Observer 0 and the link readers combine
the signed seam reports and face fluxes. On this branch the uniform
potential is removed, so one face alone supplies no potential
difference. Two faces supply one canonical pair. These are predictions
from the measured ports and the [declared vacuum](../../../SPEC.md#declared-construction).
There are no archived vacuum quadrature samples.

Let C be signed seam by face incidence, A the diagonal corner counts
divided by six, M = A⁻¹ᐟ² CᵀC A⁻¹ᐟ² and Y = √(M−M²/36).
The [weighted step](../../../SPEC.md#electric-seams) gives 0 ≤ M ≤ 9I.
In a fixed central sector remove the static field from E and write
its transverse part as Cq. The common seam measures q₀−q₁ up to sign.
Use the [Collider flux centring](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/vacuum.py#L58-L86),
with Φ̄ = Φ − CᵀE/6 for the fluctuating variables. Completing the
square in the conserved oscillator form gives covariances Y⁺/2
and Y/2 of A¹ᐟ²q and A⁻¹ᐟ²Φ̄ in action units, with zero symmetrized
cross block. The removed mode is proportional to A¹ᐟ²1.

Put u = (e₀−e₁)/√2 and w = (e₀+e₁)/√2. The measured pair is the
u component of each variable. The w component of centred flux commutes
with both and is the [cap centre](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/caps.py#L143-L158).
After conditioning,

    R = uᵀY⁺u,    a = wᵀYu / (wᵀYw),    D = uᵀYu − a² wᵀYw,
    4ν² = R D.

The action unit cancels. There is no physical area calibration in
this comparison.

## A bound independent of the unsurveyed exterior

The first two local blocks from seven complete faces are

    M   = [ 6, −1        ]     M² = [ 206/5, −54/5  ]
          [−1,  6        ]          [−54/5, 1201/30 ].

These are blocks of the powers of the complete operator. In particular
μ = uᵀMu = 7 and uᵀM²u − μ² = 29/12. The second block needs only
faces adjacent to the two readers.

**Upper bound.** A unit flow from face 0 to face 1 on those seven
faces has squared cost 1826/5285. The receipt gives its potentials,
one unit conductance per shared seam. The minimum cost on the full
chart is 2uᵀM⁺u, since both source face weights are one. Extending the
test flow by zero gives an upper bound. By Cauchy–Schwarz and
1/(x−x²/36) = 1/x + 1/(36−x) on positive modes,

    R² ≤ (1826/5285)/2 + 1/27,      D² ≤ uᵀY²u.

Combining gives 4ν² ≤ √(4503497/3852765), or 16ν⁴ ≤ 4503497/3852765.

**Lower bound.** Set e = Y(u−aw) − Du. Then
D(RD−1) = eᵀY⁺e ≥ ‖e‖²/3 since u is orthogonal to the removed
mode. The measured blocks give |wᵀY²u| < 1/60 and wᵀY²w > 4.
Taking the inner product of Yu = Du + aYw + e with Yw gives
|a| ≤ 1/240 + 3‖e‖/4. Applying Y again gives

    ‖(Y²−D²)u‖ ≤ 6‖e‖ + 18|a|.

The left side is at least the standard deviation of Y² on u.
Since x−x²/36 has slope at least 1/2 on [0,9], that deviation is
at least half the standard deviation of M. To see this, use half
the mean squared difference of two independent spectral draws for
each variance. Thus the left side exceeds 3/4. The two bounds force
‖e‖ > 1/30, so RD > 1 + 1/8100.

The reader rounds outwards using a conservative upper bound on 4ν².
The entropy is (1+n) log(1+n) − n log n. The ground probability
1/(1+n) gives the trace distance test by projecting on that eigenvector,
since an I/d factor bounds every probability of a rank-one effect by
1/d. The tests vary the exterior on two finite controls and check
the loss of the lower certificate for a pure normal mode.

## Scope and replay

For this **single** mode the positive lower bound matters. All its
eigenvalues are strictly decreasing. Every further orthogonal block
decomposition commuting with this density inherits a simple spectrum
in each occupied block. Hence even nonlinear sector refinements of
this kind have d = 1. Dephasing in an incompatible basis would change
the density being tested.

For multiple modes the result rules out a flat finite tensor factor from these field
modes **within the resolved linear sectors**. A further nonlinear
sector decomposition can group degenerate excitations. The unique
largest eigenvalue of the full density then constrains only the block
containing it. No proof here selects the physical boundary group,
its projectors, a horizon, or a number of such cuts per proper cell.
The ordinary entropy of overlapping caps cannot be added as an
area density.

From the RER root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/passive_field
m=model.candidate_laws.reciprocal_seam.openwave.row_28.passive_field
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
~~~

The optional bounded archive check verifies both recorded manifests,
the 378 port and primary electric reports and both production kernels.

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.measure" --archive "$archive" | diff - "$d/record.json"
~~~
