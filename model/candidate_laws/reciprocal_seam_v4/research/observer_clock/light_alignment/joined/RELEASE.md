# Can an accepted charge move and give both signs?

[Comparison](README.md) · [Flight bound](motion.py) ·
[Label readout](probe.py) · [Controls](test_joined.py)

## One interval with all links enabled

Use the [positive flag switch](../interchange/WORK.md).
The first accepted state has support at prices up to
B+h, with h = .034. Write H′ for the mobile generator
less B. It dominates the oscillator price N, so the
probability of zero occupation is at least 1−h/.05.
Switch to held prices and record the address and whether
the field is in that placement's minimum. The zero line
is affordable at every address since its excess above B
is at most w < 3 × 10⁻¹². Keep all other results, including
any refusal. The hit requires a collective energy check.

On a hit bring the available total energy to at least 512
using a separate positive register after settling the
purchase flag. Reopen every link for one matched
interval. Stop and record the final address and minimum
flag. Count success only at a direct neighbour with the
field again at its minimum. The next estimates work for
every initial address and every carried spin, including
entanglement with the work and memory records.

First take the [vacuum block](FIELD.md) A without the
static residual. Start at i with normalized input u.
Let a = g times its degree d and X = A−aI. Then Xu is
supported on neighbours. With v the smallest vacuum
amplitude on any link and mⱼ = ⟨u,Xʲu⟩,

    m₂ ≥ d g² v²,
    m₄ ≤ g⁴ Σₖ (walks₂(i,k) + adjacent(i,k) |degree(k)−d|)².

The second inequality expands X²u and bounds each
two-hop matrix product by one after extracting g².
The replay checks that the sum divided by d is at most
seven everywhere. Thus m₄/m₂ ≤ t = 7g²/v². The spectrum
of A lies in [0,6g] by the link norms. For |x| ≤ 6g,

    x sin x ≥ x² − x⁴/6 + c x⁶,    c = 1/120 − (6g)²/5040.

Integrating the bound cos x ≤ 1 repeatedly gives the
alternating lower polynomial through degree eight for
x sin x. Use m₆ m₂ ≥ m₄² and the decrease of 1−s/6+cs²
on [0,t]. The imaginary part of the overlap of exp(−iX)u
with Xu/√m₂ therefore bounds the neighbour amplitude from
below by g v (1−t/6+ct²). The scalar shift of the
generator has no effect on that amplitude's magnitude.

Restore all excited field sectors. The norm of the
off-diagonal block between vacuum and excitations is
at most 3g √(1−v²), by the three-port bound on its
block rows and columns. For the evolution to leave
the vacuum and return, the integrated evolution equation
applied twice bounds the compression error by half this
norm squared at one count. The intermediate full and
block evolutions are contractions. Another application
allows w for the static residual.

At total energy E the reopening admits only energies
at most E. The excluded projection commutes with the
one-count evolution. On either vacuum endpoint the norm
of the excluded component is bounded by (B+6g+w)/E,
using the norm of the generator applied to that subspace.
The sandwiched error is at most the square of this bound.
The final held vacuum is affordable. Combining the losses
leaves probability above .0109 conditional on the first
vacuum flag. This is a lower bound for a marked release.
A charge with transfers disabled cannot reach a neighbour.

## Which label arrived?

One can route a successful terminal charge to either
hub. One can also apply the same comparison immediately
after payment on fresh copies without either position
mark. In that case store the starting address coherently.
Use a shortest path to the chosen hub avoiding both parked
leaves, wait to the common length of 88 hops and reverse
the route after the test. Suspend ordinary evolution.
The stored address keeps paths orthogonal until the
charge returns. The test restores positions and field.
Read out in the held setting. There is no assumption
that measurement leaves a mobile energy eigenstate intact.

Use the [nested rotation word](../lift/README.md) on the
mobile label. Write U for five repetitions and
t = Re tr(U)/2. Use the same rule with the local number
of repetitions for a near sign reversal. For exchange
E use the [junction operation](../interchange/PROOF.md)
with a mixed second input, retaining both outgoing
labels. The auxiliary pair can be closed and reopened
with its label stored. The full command executes the
crossed branch and the inverse of the retraced branch.
They give E = −S with S the label swap. Replacing the
port axes by parallel axes during this analyzer gives +S.
Leave the purchase and delivery unchanged.

For a relative unitary W the difference probability is
half of one minus the real mean of W. Average over the
second input only. The real parts of the resulting
operators on the first input are scalar.

| W | Real mean |
| --- | ---: |
| U on the first input | t |
| −S | −1/2 |
| +S | 1/2 |
| E† (U† ⊗ I) E (U ⊗ I) | t² |

Indeed U+U† = 2tI and the normalized partial trace of
S is I/2. The last product is U ⊗ U†. Thus even a
delivery rotation depending on the starting address
drops out of every rate. A separate label that commutes
with E gives identity in the last test. A relay that
perfectly reproduces all the operations stays tied.

## Finite reserve for either input

The [energy-fibre switch](../interchange/WORK.md) acts
on the entire incoming vector in each total-energy
sector. Subsequent comparisons first add the separate
reserve. Retain the first failed flag. The following
bound avoids assuming a positive scalar ground state
for the rotating label.

For a normalized accepted input ψ write H′ = N+T where
0 ≤ T ≤ 6g+w. Set r₁ = h+√((6g+w)h). Then ‖Nψ‖ ≤ r₁
by T² ≤ (6g+w)T. Because H′ψ belongs to the same spectral
subspace, ‖N H′ψ‖ ≤ h r₁. For any one write D the
operator D†ND−N consists of a scalar at most 1/8
and a linear creation plus annihilation term. Its latter
norm on ψ is at most 2√((h+1.25)/8) by Cauchy, using
the [frequency bounds](../mobile/FIELD.md) and
Σθ|α|² ≤ 1/8. For the sum over edges, apply the
same inequality to each input component, sum the
squares with multiplicity at most three, and use
Cauchy on the at most three arrivals. Hence

    ‖N²ψ‖ ≤ (h+6g+w)r₁ + 3g (2√((h+1.25)/8) + 1/8) = r₂.

Displacements preserve the domain of N by the displayed
conjugation, so applying N to Tψ is legitimate. A held
terminal vacuum satisfies these bounds too. For the
estimate only, discard N > 96 once at input, costing
at most r₂/96² in norm. Each route consists of simple
delivery, balanced local words and reversed delivery.
The squared signed edge count never exceeds
k = (√88+√29)². A single completed local word resets
its contribution. The second source and its reversal
are included in the shorter exchange bound.

In the held setting, remove the static controller.
Translate the cost of each intermediate state back
through its net write. It has the form of a sum of
squared field amplitudes plus a displacement costing
at most k/8. On N ≤ s its quadratic form is bounded by
(√(s+1.04)+√(k/8))² by the triangle inequality. One
application increases the upper spectral support in N
by at most 1.25 since only the linear terms can create
quanta. Thus on the initial truncated vector the norm
of the 32nd power is at most M³², with
M = (√(96+32 × 1.25+1.04)+√(k/8))². For each application
use the compression to the enlarged support, which
contains both its input and its output. The same bound
holds on the orthogonal address and control registers.

The omitted amplitude per command is at most (M/512)³².
Inserting the projections in the product of contractions
and restoring the original tail on both paths gives a
terminal probability error at most

    2 [2r₂/96² + commands × (M/512)³²].

There are at most 1124 commands, including waits and
the two auxiliary exchanges in the longest comparison
budget. The bound is below .0019. This reserve covers
the switched settings at their appointments. It does
not price a realization between commands, a clock
factory or erasure of the settled records.
