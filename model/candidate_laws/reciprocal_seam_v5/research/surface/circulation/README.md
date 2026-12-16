# Can an observer follow a charge into a volume?

Two cells can compare a signed direction on each of thirty
links. A three-component displacement formed from these
directions has a diffusive limit. **The exact return counts
resolve six independent integers.** A separate counter
with one bounded triplet gives cubic growth. A reversible
implementation has a positive lowest frequency. Changing
the electric route changes this frequency even at fixed
charge and fixed pointer rule.

[Protocol](PLAN.md) · [Ordered pulses](ORDER_PLAN.md) ·
[Return and growth proofs](VOLUME.md) ·
[Phase and work](ENERGY.md) · [Uncorrected field bound](FIELD.md) ·
[Tests](test_circulation.py) ·
[Scalar lemmas](Circulation.lean)

## Which volume?

The [seven primary histories](../../holography/README.md)
supply three relative coordinates after a choice of common
offset. The observed counts permit different distances.
The experiment here asks a separate question. Can two
observers assign a moving report to a lower by comparing
their signed surface responses? The report is built from
local circulation. No correspondence to the seven
origins' coordinate differences is assumed. The construction
has no physical ruler linking the two descriptions.
The [seven-anchor test](RULER.md) shows that even
the best linear Euclidean calibration of the quotient
radius on the base placement misses at least one
observer pair by 13.53%.

Use home 0, slot 0, port 3 and home 16, slot 2, port 0 on
the [Level 1 replica](../dipole/PAIR.md) of
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
[Check the wiring](../leaves.py) against the v5 campaign
[inputs](../../../cloud/receipts/inputs.json). The added
preparations, attempts and detector counts are simulations
on matched copies. The primary archive supplies no such
trajectory. Each home counts its own interventions since
launch. A matched comparison specifies the two counts.

## What direction can a transfer carry?

Use the slow triplet of the [neutral calibration](../dipole/README.md).
Write $u_i$ for its unit rows in a local orthogonal frame.
The exact adjacent dot product is $g=1/\sqrt5$. For
one directed edge use

$$
A_{ij}=\frac{u_i\times u_j}{\sqrt{1-g^2}} .
$$

There is little freedom in this choice. Require an
antisymmetric additive vector under the 60 proper cell
rotations, with no other data at an edge. A directed
edge has trivial stabilizer. The half turn interchanging
its endpoints must negate the vector. The allowed plane
is perpendicular to $u_i+u_j$ and has basis
$u_j-u_i,A_{ij}$. Transitivity fixes both coefficients
over the graph. The first term telescopes, so only the
second can accumulate around a circuit. One transfer
sets its unit. Under a mirror it is axial. A requirement
of polar covariance under the full cell group eliminates
this unbounded part. In particular inversion leaves
$A_{ij}$ unchanged.

The [integer construction](axes.py) uses the known
cell and a choice of handedness. With the neutral
sample at 24 attempts, the maximum discrepancy in any
edge direction after a common orthogonal fit is
$1.09\,10^{-6}$ in this replay. The exact irrational
coordinates below use the registered graph. A finite
sample alone cannot determine them at arbitrary precision.

## Independent direction from the order of two pulses

Use the [signed detector](../../holography/band/README.md)
on the [compensated single](../../holography/band/bridge/README.md)
in each direction. The two port triples give words 30 and
31. The issued detector table has SHA-256
`c6465f29f865df4822f97f098555eebeced3046cfc3e05d7051e42f752a005d8`.
Keep the common arrival amplitude and measure the
joint event of arrival and a positive result on blades
$(13,7,5)$, with the second difference negated.
These are additional preparations. A vacancy or a
lower alone supplies no colour calibration.

For adjacent ports $i,j$ reverse the order of two
positive pulses in the corrected arm. Write $a,b$ for
their oriented unit rows in the source frame,
$z=\exp(i\pi/6)-1$ and

$$
t=5+2(z+\bar z)+z^2(1+g)^2/4+\bar z^2(1-g)/2 .
$$

In the [ordered trace](../../holography/band/orientation.py)
the order dependent term is
$i z^2(1+g)(a\times b)/4$. Reversal negates it, the
trace $t$ stays fixed, and the arrival factor is $1/2$.
The signed difference of joint readings is therefore

$$
\frac{\operatorname{Re}(\bar t z^2)(1+g)\sqrt{1-g^2}}{100}
\,\frac{a\times b}{\sqrt{1-g^2}} .
$$

The prefactor is $-0.0127938988$. An equal mixture
of orders cancels the reading. The detector supplies
a direct measurement of the axis used in the circuit
sum. No phase of a lower was observed in this test.

[The inverse](order.py) uses links $(0,1)$ and $(0,5)$.
Two nonparallel images fix a proper orthogonal map.
For the 60 calibrated possibilities their minimum
maximum-coordinate separation in joint probability
differences is .01035048. Independent simulated
ensembles of $2^{32}$ trials per setting retain failed
deliveries. A two-sided Hoeffding radius for a difference
is .00010510, including $10^{-11}$ per probability for
numerical allowance, at union risk at most $2\,10^{-10}$
per difference. Both directions recover inverse turns.
The largest errors among the other 28 oriented edges
were .00003222 and .00001907. Withheld single pulses
agree within .00002322. Those singles distinguish the
inverted rows, which the order difference alone cannot
separate. Across both directions the union risk for
the 2,826 simulated probability estimates is at most
$2.826\,10^{-7}$, conditional on the probabilities used.

There is a distinct ambiguity with lower transfers
alone. A proper rotation fixing the far mouth permutes
all internal routes while preserving the launch, the
transition weights and the crossing reports. Five
choices give the same unregistered comparisons.
The signed instrument fixes a colour correspondence
under its calibration. Using it to compare the two
cells' circulation uses the same labelled port vectors
in both measurements. Identifying that registration
with spatial parallel transport requires a further test.

## Independent electric reader

Let $n_e$ count signed ordinary transfers of a lower on an
internal seam. The blank link then carries field $3n_e$
and the price of all links is $\|n\|^2/2$. For each of
the twenty oriented triangle boundaries $b$, move a
lower to the triangle by a fixed path, circle once,
retrace the path and read the energy change. Undo
the whole test before using the opposite orientation.
The two changes give

$$
\frac{\|n+b\|^2-\|n-b\|^2}{4}=b^T n .
$$

Where the occupied port is remote, supply a separate
test lower on that empty cell at its mouth and withdraw
it afterwards. No other transfer touches the cell during
a test. These are full dressed exchanges on matched
copies. The code checks every field write and charges
the positive steps of both the probe and its reversal.

The face rows span the 19-dimensional cycle space.
Their only relation is the oriented sum, since each
edge is shared by two faces and the dual is connected.
The columns of $A$ have zero divergence by rotation
about each vertex. Linear combinations of the twenty
differences recover $X=n^TA$. The [tests](test_circulation.py)
compare the two readers on both occupied sides of the
gateway. The directed work can contain more information
than $X$. Two opposite faces give zero $X$ and a
nonzero field with price $3m^2$ after $m$ repetitions.

## Reproduction

Run at repository root with the v5 scientific environment.
The detector comparison uses the [bridge module](../../holography/band/bridge/turn.py)
and its Python FLINT dependency.

    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.order
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.walk
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.window
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.motion
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.boundary
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.reflection
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.delivery
    python -m model.candidate_laws.reciprocal_seam_v5.research.surface.circulation.uncorrected
    python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/surface/circulation
    lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v5/research/surface/circulation/Circulation.lean
