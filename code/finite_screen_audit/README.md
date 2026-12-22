# Finite screen audit

This audit addresses the stationarity and global-form questions in #1078.
The [Lean certificate](../../Lean/Screen/FiniteScreenAudit.lean) checks
dimension sums, a partition count and the finite centre arithmetic.
The [Python calculation](verify_finite_screen_audit.py) also checks
entropy variations, angular moments and the geometry of the
[level 0–2 carriers](../../model/executable_model/carriers).
Both use exact arithmetic. These are tests of specified ensembles and
geometry. An application to a repair law needs the corresponding
probabilities, variations and responses in its observer records.

## A finite stationarity test (#1078)

On homes (0, 1, 4, 6) of the level-0 screen take independent opening
loads with probabilities `(1,5,1)/7`. Count each outside load string
once. For regional probabilities p and outside completion counts d,
the first variation of entropy S plus the mean log count K obeys

```
d(S + K)[e_i - e_j] = ln(p_j d_i / (p_i d_j)).
```

**Independent openings.** K is constant. The derivative is
`(C_i - C_j) ln 5`, where `C_i` counts the nonsingles in record `i`.
Moving probability from `1111` to `0111` gives `ln 5`.

**Total load 20.** [Stig Norland's audit](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/docs/OPH-AUDIT.md#one-load-constraint-can-hide-another)
conditions all 20 homes on their sum. The records `i = 0211` and
`j = 1111` each leave 16 units outside. They have the same 5,196,627
completions and the same outside probability factor. The two extra
singles give `p_j / p_i = 25`, so the derivative is **2 ln 5**.
Part 1E counts by the number of doubles and checks both orders of
the pair and all nine settings of the last two homes.

**Counts of each load.** Condition on `(3, 14, 3)`. Each of the
`20!/(3! 14! 3!) = 775,200` configurations has the same weight.
On any four or five homes the marginal probability is proportional to the
outside completion count. Every first variation on this support
at fixed completion counts vanishes. Exchangeability gives the
same S and K for a ring and a path with different seam cuts.

### What the first comparison can distinguish

[Spindle](../../model/candidate_laws/unison_spindle/law.py) uses the
[Loom opening](../../model/candidate_laws/unison_loom/law.py). At total
20 the [stopping rule](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/sphere.py) skips
repair on the all-single opening. To keep its probability fixed, move
mass between two active strings. Exchange `11` inside for `02` outside,
keeping the remaining loads identical and both sets of counts at
`(3, 14, 3)`. Each string has probability `5^14 / 13367193276457881`
under the condition on the sum. Part 1E moves half this mass in
each direction. This preserves the distribution of all three counts
in the total-20 ensemble. Conditioning the whole reference and its
completions on those counts is a different test.

Give homes 0 and 1 their first comparison with each other. Both inputs
have even total, so the reversal probability is unchanged. The full
transaction distinguishes `02 → 11` from `11 → 11`. Choose 0 and 4
or 0 and 6 for a separate first comparison at both ends. Parity
flips between the two inputs. Moving mass t changes each of these
reversal probabilities by `|t| / (2 Pr(repair starts))` in magnitude.

These are exact opening probabilities. The parameter t is probability
mass. The [fixed-volume theorem](../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
needs an allowed two-sided path on the same observer records, independent
proper volume and a saturated entropy-area bound. Counting four homes
supplies none of these measurements.

The [complete Spindle test](../../model/candidate_laws/unison_spindle/conditional_entropy/OPENING.md)
uses two active strings with counts `(1, 18, 1)`. Here even the parity
and reversal record of **every** gate through settlement misses the
exchange. The full transactions still locate it.

## Can a receiver read distance from a first arrival?

In [Stig Norland’s E049](https://github.com/StigNorland/OPH-investigations/tree/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/experiments/OPH/E049)
a marker starts at one port of the icosahedron. Draw one of the 30 edges
uniformly at each step. If the marker is on that edge, put it at either
end with equal probability. The receiver counts draws incident to its
own port, including the one delivering the marker.

The marker transition is `I − L/60` for the graph Laplacian L. The mean
increment of the receiver’s clock before arrival is `5/30` per draw.
First-step conditioning therefore gives `Lu = 10` away from the receiver
and `u = 0` there. The [exact test](test_receiver_ticks.py) verifies the
unique solution for all 132 ordered pairs. The means are 22, 28 and 30
ticks at graph distances one, two and three.

The chance of reaching the receiver on its first tick also separates
the shells. Remove its incident edges and call the remaining graph
Laplacian M. A direct hit on the next draw has probability `1/60`
from each neighbour. Draws that let the wait continue contribute
`25 I/30 − M/60` to the transition. Thus the first-tick probabilities
solve `(10 I + M)p = a`, where a marks the neighbours. They are
`19/222`, `3/222` and `1/222`, respectively.

Could a common speed convert those means directly into straight-line
distances in three dimensions? Write U for the matrix of means and C for
the orthogonal projection off the constant vector. Double centering the
**entrywise squares** gives the proposed Gram matrix
`B = −C(U²)C/2`. On the sum-zero subspace the test verifies
`(B − 184 I)((B − 450 I)² − 112500 I) = 0`. The polynomial is nonzero
at zero, so B has rank eleven. Rescaling cannot give rank three.
The readings distinguish the three shells. A different range calibration
remains possible. The edge schedule and fair transfer are inputs of this
walk. No primary repair or coherent propagation rule follows from it.

## Carrier geometry

At levels 0, 1 and 2 the fractions of homes touching a pentagon
are 1, 3/4 and 3/16. The six tested level-2 discs satisfy
`A² = (6 - n₅) V` for boundary cut A, enclosed pentagon count n₅
and number of homes V. For the two common radii 1 and 2, the
difference in cuts at equal radius is the radius itself.
The test supplies no equation of state or cosmological constant.

## Exact 600-cell / H4 weights

The icosahedral port, seam and face orbits carry exact `Q(sqrt(5))` weights.
The following weights **per direction** cancel the degree-6
anisotropy `B6` for equal hop lengths. A repair law would still
have to produce those weights. Isotropic angular moments alone
leave the speed dependence on wavelength open.

| Orbits        | Weights       | Result                          |
|---------------|---------------|---------------------------------|
| port : seam   | `25 : 32`     | `B6 = 0`, weighted 9-design     |
| port : face   | `25 : 27`     | `B6 = 0` (McLaren 32-point rule)|
| all three     | `625 : 512 : 243` | `B6 = B8 = B10 = 0`, weighted 11-design |

The 120 vertices of the 600-cell form a spherical 11-design.
The Sidelnikov equalities hold through `k = 5` and fail at `k = 6`.
Its projected 3D stencil inherits `B6 = B8 = B10 = 0` exactly.

## Algebraic complements to the Lean corpus

**Dimension exclusion** (complement to `Screen/A5OPH.lean` Part I, which takes
`SimpleDims = {3, 8, 10}` as given from Killing-Cartan): the unique ordered pair
of simple dimensions summing to 11 is `(3, 8)` up to order; no pair and no
triple sums to 12; the unique quadruple summing to 12 is `(3, 3, 3, 3)`. All
proved by `decide` over the same finite arithmetic.

**Brauer commutator** (complement to `Screen/Z6Descent.lean:79`
`four_admissible_global_forms`): in the centre model `Z3 x Z2 x Z12` of
`(SU(3) x SU(2) x U(1)) / Gamma`, the Brauer commutator
`kappa = (1, -1_2, 1)` — the image of the central `-1` of `2.A5` — lies in no
subgroup `Gamma` of the cyclic kernel generated by
`h = (e^{-2 pi i/3}, -1, e^{i pi/3})`. The central `-1` stays nontrivial in all
four candidate quotients. The specified embedding through the weak
factor survives in each because that factor intersects the kernel
trivially. Detecting this commutator alone leaves all four possible.
`kappa` equals the hypercharge
rotation `z = -1` exactly in the forms `Gamma = Z2` and `Gamma = Z6`.

## Verification

```
# Lean (from Lean/)
lake build Screen.FiniteScreenAudit
lake env leanchecker --fresh Screen.FiniteScreenAudit   # RC=0, standard axioms only

# Python (from code/finite_screen_audit/)
python3 -I -B verify_finite_screen_audit.py             # 111/111 PASS, RC=0

# Receiver test (from repository root)
python3 -m pytest -q code/finite_screen_audit/test_receiver_ticks.py
```

Three separate invocations with `-I -B`, `-I -O -B` and
`-I -B -W error` produce identical output with SHA-256
`984c1598fae8ae3af4fcf0737c7e5cdfbafc02cd6064bb3367baa33cf4af3a97`.
