# What can a freely moving sign keep in mean?

**Two groups of receivers can tell which of two preparations left
home 0. That distinction exhausts the conserved means in the class
below.** The class allows arbitrary functions of all current prices,
loads and edge readings, and any joint linear quantum observable on
the twenty hands. It requires conservation only after averaging over
the entire next Duet lottery.

Take one sign on L0, initially at 0 with blank edges and reserve 19
everywhere. Fix the sign, either double or vacancy. Let $w$ be the
weight of the travelling hand in the upper doublet D. The lower
triplet is T. Every such conserved reading has the form

$$
c_T(1-w)+c_Dw .
$$

In particular, at fixed D or fixed T the reading is constant. The
result also holds for conservation in mean from one ready mark of
a named home to the next. It allows nonlinear dependence on the
whole classical ledger. It does not price the two labels.

[Calculation](free_invariants.py) · [Receipt](free_invariants.json) ·
[Candidate law](../SPEC.md). Duet is under investigation. The final
repair law remains open. From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.free_invariants
~~~

## 2a · Can receivers distinguish the surviving label?

Use the [mobile records](row_04/MOBILE.md) of a travelling double.
Every receiving home starts counting the traveller's answers at
its next question **after** arrival. The transfer itself measures
its previous hand. Exclude home 0 and split the remaining homes
by even and odd address. Each group uses the recorded price and
both ready and wait answers to distinguish D from T. The calculation
checks the archive hash and reconstructs the decisions from the
local readings, without using hand amplitudes or new releases.

| Opening | Even homes, deciding home and ready count | Odd homes, deciding home and ready count |
|---|---|---|
| D | D at 16, tick 476 | D at 7, tick 438 |
| T | T at 2, after 1151 ticks | T at 3, after 320 ticks |
| D with the traveller reset to T at handoffs | T at 18, after 452 ticks | T at 1, after 399 ticks |

A T decision occurs on a wait. The last row is an altered
instrument. It retains the moving load.
The two groups use disjoint answers and can compare the transfers
after [delivery](HISTORIES.md). They need no shared time coordinate
and their errors need not be independent.

**Prediction on a separate preparation.** Give 0 the hand
$(e_0+e_3)/\sqrt2$ and use the ordinary opening rays elsewhere.
Read 0's first answer and then take the same two decisions with
free continuation. At price 19 let $p=e^{-19/16}$ and
$d=e^{(\gamma-19)/16}$. The predicted chance of a D verdict in
each group is within .001 of

| First answer at 0 | Its probability | Subsequent D weight |
|---|---:|---:|
| Ready | .332092 | $d/(d+p)=.540816$ |
| Wait | .667908 | $(1-d)/(2-d-p)=.479706$ |

Their probability-weighted mean is one half. The answers update the
weight on individual records. No hand at home 0 enters either
decision panel. The calculation checks the two updates on a
reserve comparison. The readiness effects are identical for every
first setting. On this lone sign, the [block argument](CARRIED_CURRENT.md)
makes all record probabilities mixtures of the two pure-block
probabilities with these updated weights. The [panel bound](row_04/MOBILE.md)
applies after either answer, even if that question moved the sign.
Each group eventually decides almost surely. This prediction
concerns the model probabilities. The archive contains the pure
preparations and the altered control only.

## 1 · A finite connected set of ledgers

Let $x$ list the current loads, reserves in half units and signed
edges. Use all ledgers reachable from the opening, called the root.
The single signed deviation moves to singles and never encounters
a strict cancellation. The [bill](ADDITIVE_WORK.md) bounds the
squared edge sum by 320 and each reserve by 323 whole units. The
set of ledgers is finite. The hands need no discretization.

**Every reachable ledger has a path back to the root.**

1. As long as a face can release, take its all-ready comparison.
   Each lowers a nonnegative integer. At stability every absolute
   face contrast is at most two. For vertex incidence $D_0$ and
   consistently oriented face matrix $C$, the [funding proof](CUT.md)
   gives
   $3\|e\|^2/4\le\|D_0e\|^2+\|C^\mathsf T e\|^2\le 2+48$.
   Only the origin and current holder can differ from the opening.
   The checker repeats the positive rational pivot tests on both
   graph Laplacians. Thus the cost is at most 66. There are at
   least 254 spare work units and a step costs at most 17.
2. Route reserve halves through the connected contacts to fund
   both alternatives. A half can be forwarded as soon as it is
   received, so arbitrary redistributions above the floor are
   possible. Take a step toward home 0. Stabilize and fund again
   as needed. At 0 stabilize once more.
3. The field now has zero divergence. The [closed-trail proof](COPY_WORK.md)
   gives blank or one of twelve oriented ten-edge circuits. The
   checker repeats its enumeration of all 4,094 proper nonempty
   face subsets. It also generates twelve distinct stable circuits
   from the closed neighbourhoods of the twelve faces. At cost ten
   redistribute to reserve 18.5 everywhere if necessary. When 0
   lies on the circuit, walk it in the cancelling orientation.
   Otherwise enter from 0 along one spoke, cancel the circuit and
   retrace that spoke. Reverse the orientation for a vacancy. The
   temporary cost is at most eleven. Prices of 18.5 suffice even
   if every one of twelve steps cost one, since each party pays
   only half. The code also builds every circuit from the root
   by the reverse walk and checks both directions under the actual
   ledger rule. Twelve of the 24 sign and circuit cases take ten
   steps and twelve take twelve.
4. Redistribute halves to restore 19 everywhere. The hands and
   journals can differ from their initial values.

Every required proposal has positive weight. On this finite budget
even the smallest ready probability is at least $e^{-323/16}$.
Summing over all final tags leaves a positive probability of every
required classical step on every incoming hand. In particular these
are possible paths of the free law. The proof uses no forced reset,
deadline or identification of a proposal count with physical time.

## 1 · Classifying the conserved readings

Write $F_x$ for any Hermitian matrix on the joint hand space at $x$.
The reading on a conditional preparation $\rho$ is
$\operatorname{tr}(\rho F_x)$. The matrices can depend on the
whole ledger with no locality or additivity constraint. They have
no additional dependence on the past journal. First impose the
operator identity for conservation in mean,

$$
F_x=(\mathcal C^*F)_x=\sum_{A:x\to y}A^\dagger F_y A .
$$

Here $\mathcal C$ sums the [instrument](../quantum/INSTRUMENT.md)
over every proposal, wait, refusal, choice and detector result.
Each branch matrix $A$ includes the square root of its proposal
weight. Their squared effects sum to identity. The argument uses
the linear extension of these maps to joint matrices. A reduction
to physically reached preparations follows below.

### A maximum propagates

Let $\lambda$ be the largest eigenvalue across all $F_x$ and
$S_x$ its eigenspace at $x$, possibly zero. For $u\in S_x$,

$$
0=\sum_{A:x\to y}
\langle Au,(\lambda I-F_y)Au\rangle .
$$

Every term is nonnegative. Thus $A S_x\subseteq S_y$ for **every**
branch. For a nonzero vector, every allowed all-ready ledger step
has some nonzero branch. Readiness is invertible and the detector
is complete. The return paths therefore give a nonzero $S$ at the
root. This step requires only the averaged identity.

### At well-funded ledgers a maximum contains entire blocks

Use the root and the ledgers on simple routes from 0 to each other
home and straight back. The checker takes a shortest path of at
most five steps to each destination for both signs. Each edge is
fresh outward and refunded on the return. Every sign edge admits
both choices throughout. The other edges admit quiet turns.

On such a ledger the two reserve answers wait/wait and ready/wait
give invertible diagonal maps back to that ledger. Their restrictions
to $S_x$ are onto by finite dimension. The quotient acts at just
one home as the ready filter divided by the wait filter. The three
scores have three distinct eigenvalue magnitudes since their ready
probabilities differ and lie strictly between zero and one. Polynomial
interpolation gives invariance under each local score projection
and hence under the inverse ready filters.

Cancel the filters on a ready quiet turn or a ready hold. Thus
$S_x$ is invariant under the edge unitary $U_p\otimes U_p^\dagger$
and its inverse, where $U_p$ is the positive port turn. Inverses
here are used on a subspace. They need no physical reverse setting.
The group commutator of two such unitaries on incident edges acts
only at their common home. Choose orientations by inversion there.
Every home has the ports $0,1,5$.

The two local unitaries $U_0 U_q U_0^\dagger U_q^\dagger$ for
$q=1,5$ have exactly two independent commuting Hermitian matrices,
spanned by the T and D projectors. Both commute by construction.
To check the upper bound subtract these two directions by setting
diagonal entries 00 and 33 to zero. The checker writes the real
and imaginary parts of both commutation equations using the
[interval turns](current.py). All 23 remaining real columns admit
pivots whose enclosures exclude zero.

The orthogonal projection onto $S_x$ commutes with these local
unitaries at every site. Applying the local calculation to its
matrix coefficients at each home shows it is diagonal and scalar
on each tensor product of twenty T or D blocks. Being a projection,
it retains or discards each whole product.

### Only the sign's block stays protected

Take any one product retained at the root. At a move the sign
keeps its own block. The destination's old single becomes the new
single at departure. Within its incoming block choose a vector
whose invertible ready filter and turn give $e_0$ or $e_3$ according
to its block. The transported link is scalar there. All work effects
are strictly positive. The sharp phase tag 0 has positive probability
on either ray and has nonzero components in **both** blocks. Since
the next $S_y$ retains entire products, it contains the products
with either label at that new single, all uninvolved labels fixed.
This use of vectors in a subspace is a proof of inclusion. It does
not prescribe fresh preparations during a flight.

Take the checked outward and return path to any desired single.
On return that home can now have either label. At each other
visited single choose its original label when last vacated. The
root ledger is restored. Repeating shows that the root maximum
contains the entire space with one fixed sign label and arbitrary
other hands.

Propagate this full space along any path from the root. Filters
and turns are invertible between the corresponding spaces. On a
move the complete set of sharp outcomes on the other hand spans
its whole space, even with just one fixed positive work filter.
Thus the same sign sector is maximal everywhere, including at
ledgers where some holds are blocked. Hermiticity leaves no matrix
elements coupling it to the orthogonal sector. Every branch respects
the two sectors, so the argument repeats on the remaining one.
This proves the two-coefficient form. Conversely the identity and
the upper projector at the current holder obey the mean identity
because every branch carries the sign's block with it.

**A control.** Count the upper weights of the nineteen singles
instead. Start all hands in $e_4$ with a double at 0. The mean
count falls by .0000936332 on the first proposal. Only the three
moving settings can lower it. The code sums the tag 0 and 3
probabilities on each. Either tag lowers the count by half.
Omitting the sharp single analyser would protect this mean as
well. The analyser is essential to the classification.

## 2b · Conditioning and the observer's clock

Suppose the one-step conditional mean is conserved only after
each physically reached history, conditioning on the complete
history through that boundary. A balance conditional only on a
home's incomplete reports is a different hypothesis.
Average the first $n$ iterates
of $\mathcal C^*$ applied to $F$. The maps have bounded powers
on a finite space, so the averages converge to a fixed observable.
On each reached preparation its expectation equals the original
one, by iterated conditional expectation. Thus the classification
holds for the actual readings without assuming access to arbitrary
joint quantum preparations at every ledger.

For a named home split $\mathcal C=R+S$ into branches giving its
ready mark and all others. The probability of a mark has a uniform
positive lower bound at this budget. The channel to the next mark
is $K=R(I-S)^{-1}$, as in the [clock comparison](CIRCULATION.md).
Then $K^*F=F$ is equivalent to $\mathcal C^*F=F$ by multiplying
by $I-S^*$. The same averaging argument applies at reached mark
boundaries for a rule conserving conditional means there. The
boundaries describe the summed histories. The observer need not
have received all distant records at a mark.

**Scope for OW-02, OW-03 and OW-30.** This result extends the
[additive test](ADDITIVE_WORK.md) on a single fixed opening budget.
It leaves arbitrary offsets between different budgets, origins or
signs. A nonlinear function of the conditional quantum preparation,
extra history registers, and a balance required only in one
unconditional ensemble are outside the proof. A conserved sum can
still redistribute its parts. These readings alone give no
independent rest energy, kinetic work, physical clock conversion or
massive dispersion. [P4](../../../candidate_laws/REQUIREMENTS.md) needs those
comparisons on the same moving body.
