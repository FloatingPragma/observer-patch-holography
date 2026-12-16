# Can neighbouring homes measure three directions of a charged signal?

**Yes for the slow part of a delayed local response.**
A neutral calibration fixes three coordinates whose dot
product predicts a signed work reading on a charged cell.
On four small v5 preparations, 2,995 of 6,800 homes have
three directly independent outlets. With extra internal
offers the neighbours of 6,791 homes can recover the
complete twelve-port distribution. Nine have no outlet.

[An opposite reading](PAIR.md) on a vacancy and an added
lower approaches ±7/36 in simulator work units. The same
number follows from the static response of the twelve
ports. Opening the connecting gateway admits both a
return and a second transfer. With a spacing of 24 local
attempts only .000229 of the copies still have exactly
one uninterrupted transfer at offer 16.

[Protocol](PLAN.md) · [External readers](GATES.md) ·
[Electric work and the controller](WORK.md) ·
[Pair and lifetime](PAIR.md) · [Scalar identities](Dipole.lean) ·
[Regression tests](test_dipole.py)

## What is new in the experiment?

Use [the four guided releases and their manifest digests](../README.md#what-was-observed-in-the-simulations).
Repeat the original lower launch on the blank tree.
For each directed leaf pair the receiving end asks for
the lower at its eighth and thirteenth encounters on
separate copies. Across 432 simulated frequencies the
largest error from the registered release is below
.00000017. For the work experiment retain the eighth
stop from the second smallest to the smallest leaf.
The table gives the registered means per attempted
launch. The [arrival reader](guide.py) charges activation,
changes of matching and final recovery as in the
[formation test](../formation/README.md#what-work-do-the-homes-compare).
Positive counts the positive part of each net switch.
The net equals the final electric work on the tree.

| Level | Sender to receiver | Arrival | Positive | Net | Additional loading |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | 9 to 2 | .00764185 | 17.98771 | .55409 | .003821 |
| 2 | 33 to 12 | .05224132 | 19.95493 | .74655 | .026121 |
| 3 | 12 to 2 | .00190026 | 24.47096 | .69144 | .000950 |
| 4 | 513 to 12 | .01477523 | 22.45493 | .54238 | .007388 |

After a sharp arrival an extra full swap loads a chosen
empty port of the receiver's instrument over a blank
docking link. It costs half a work unit. A miss remains
outside. This selected port and the subsequent service
are supplied settings. The receiver has a twelve-port
cell, a lower or neutral single, and eleven vacancies.
It counts each internal attempt including comparisons
of two vacancies. Each attempt chooses one of the thirty
seams uniformly and uses [the v5 recorded write](../../../SPEC.md#primary)
with fresh tape. The link keeps its field. These are
the event choices of the [independent equal-rate
instrument](../../../SPEC.md#cell) applied to a different
loading. This is additional local service on replicas.
Its attempt count has no conversion to seconds. It adds
neither internal appointments nor repeated gateway
offers to the deposited primary.

## How do the directions arise?

Let L be the cell Laplacian. At either end of the selected
seam a single moves with probability 1/2, regardless of
its label or the field. Thus the port probabilities
advance by K = I−L/60. The tape distinguishes every
placement. Each holder can prepare the twelve sharp
launches of a neutral single and collect the terminal
frequencies after 24 attempts. The [reader](clock.py)
centers this table on both sides, symmetrizes and keeps
singular values above half the largest. It receives
no axes, three-dimensional coordinates or charged data.

Write J for the uniform matrix with entries 1/12.
The three nonconstant eigenvalues of K are

    a = 1−(5−√5)/60,    b = .9,    c = 1−(5+√5)/60,

with multiplicities 3, 5 and 3. This follows by the
[registered cell calculation](../../../checks.py).
The exact first projector P has diagonal 1/4 and
4P is the port Gram matrix. At attempt 24 the gains
are .322437, .079766 and .045757. The cutoff selects
only the first three directions. An ordered sweep
leaks .469602 in Frobenius norm out of that subspace.
On the unchanged alphabet, seams and charts, refusing
every exchange leaves eleven centered directions.

For any launch distribution p the coordinates are pV
where V has orthonormal columns spanning P. Changing
the orthonormal basis rotates or reflects all records
together. The twelve sharp launches give the vertices
of a regular icosahedron of radius 1/2. Their mixtures
fill its convex hull. At delay t the triplet shrinks by
a^t. On its orthogonal complement the error of this
rank-three approximation to K^t−J in operator norm
is b^t. The best possible rank-two error is at least
a^t since a map of rank two kills some direction of
the triplet.

| Attempts | Observed error | Bound | Third singular value |
| ---: | ---: | ---: | ---: |
| 24 | .079767 | .079808 | .322437 |
| 36 | .022529 | .022557 | .183091 |
| 48 | .006363 | .006384 | .103966 |

The charged tests include all sharp launches and all
924 uniform mixtures over six ports by linearity. The
table uses the sharp tables. The same predictions for
the mixtures follow by averaging the measured rows.
An equal mixture of two antipodal ports has exactly
the same three coordinates as the uniform preparation.
Their difference survives with factor b^t in the full
records. One terminal report still gives a single
port or a miss. The solid here describes the response
of preparations at a given resolution. It does not
locate an individual excitation in a three-dimensional
continuum. Nor does a rotation of these directions
establish a spinor or an exchange sign.

## Calibration errors and replay

Use N = 2^44 simulated repetitions per setting, seed
2026120113. Streams 63 through 72 in the programs give
the additional components. Use risk 10⁻⁹ and a numerical
allowance of 2·10⁻¹¹ per rate unless specified otherwise.
The Hoeffding radius h = √(log(2·10⁹)/(2N)) plus this
allowance is below .000000781. Correlations within a
multinomial draw require no independence across bins.
The simulations draw aggregated counts from the
calculated finite outcome laws. They are tests on a
model, with no imported laboratory scale.

The centered calibration error is at most ε = 12h
in Frobenius and operator norm. Check that the selected
cluster is positive and separated from the cutoff by
more than 1.5ε. Write g for its mean measured eigenvalue
and f for the largest omitted magnitude plus ε. The
true gain a^24 differs from g by at most ε. Projecting
each measured eigenvector equation onto the true
complement gives a subspace error at most
ε/(g−ε−f) by summing the squared column errors.
The two projectors have equal rank, so the same bound
holds for the operator norm of their difference.
At u = t/24 ≥ 1 the resulting operator error is at most

    f^u + u(g+ε)^(u−1) ε + (g+ε)^u ε/(g−ε−f).

Add ε for the held terminal table. The other instruments
give their own intervals. A union bound across fewer
than 14,000 ordinary estimates at risk 10⁻⁹ and
2,118,792 external rates at 10⁻¹³ gives total sampling
risk below .000015. Numerical checks against independent
formulas are separate from this sampling bound.

Run `python -m model.candidate_laws.reciprocal_seam_v5.research.surface.dipole.detector`.
The same prefix with `guide`, `clock`, `field`, `return_path`,
`pair`, `lifetime` or `gates` prints each comparison.
The [Lean file](Dipole.lean) checks scalar steps only.
The spectral, graph and statistical arguments are informal.
