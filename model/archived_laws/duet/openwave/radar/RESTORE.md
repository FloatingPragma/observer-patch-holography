# Compensating the filter on the whole hand

**Any block unitary on the triplet and doublet can be approximated
up to a common scalar by selected finite histories.** This uses the
original [five-home opening](../CENTRAL.md) at price 3.5. The
required sequence works on the full five-level input, including
coherences. No nonempty finite history achieves exact restoration.
For a fixed total budget [the probability of success tends to
zero](CYCLE.md#corollary-for-every-target-at-fixed-budget) as fidelity
tends to one for histories touching the hand.

[Checker](restore.py) · [Finite lists](restore_words.json) ·
[Port readout](../CURRENT.md) · [Late contrast bound](../PHASE_LIMIT.md)

## 2a · Which operations can be observed?

At 0 follow the vacancy with its opposite at 2. On the blank L0
opening give 0, 1, 2, 4 and 6 seven halves each and all others six.
Use the ordinary opening hand at 0, upper ray 4 at 1 and upper ray 3
elsewhere. Read the following letters left to right. Each denotes
the next shared load offer on the required participants' lists,
at setting 0.

* R and W use 0–1. For R only 0 answers ready. For W only 1 answers
  ready. The blocked actions apply the ready or wait filter to 0.
* 0, 1 and 5 use 0–6, 0–1 and 0–4 respectively. Both answer ready.
  The vacancy holds and its map is $U_j R$ with the negative turn
  at port $j$.

These events leave the prices, signs and edges fixed. Other hands
stay upper and supply only scalar probability factors on this word.
Each finite word has positive probability, since both filters have
full rank, each setting has positive weight and each hold is funded.
One ready letter counts one tick at 0. W counts one question there
and no tick.

To check the detector directly, use the first listed word of each
length. Then bring the double 2→1 at setting 1 and cancel 0–1 at
setting 0. On both comparisons require both ready. Keep work 1 at
1 on cancellation and read its phase tag. Tag 0 has probability
.07141706 after the 29-question word and .16295838 after the
30-question word. The native replay checks all five probabilities.
The unused work and phase readings are on factorized hands.
These are conditional calculations. The proof below concerns
products **before** the destructive readout.

## 1 · Two balances on the same branch

Divide each hand operator by the positive cube root of the absolute
determinant of its triplet block. This normalization respects products.
Write the result as $T\oplus e^s V$ with $|\det T|=1$ and $V$ unitary.
Here $s$ adds over letters. For filter amplitudes $a,b,d$ on the
ground, two excited and two upper alternatives, its increment is

$$
 \log |d|-(\log |a|+2\log |b|)/3 .
$$

It is positive for a ready reply and negative for a wait. Turns
preserve it. Use two sets of words, each with exactly three waits.

| Ready letters | Distinct words | Change in $s$ | Least certified axis radius, rounded |
| ---: | ---: | ---: | ---: |
| 26 | 123 | −.05594222 | 10.081 |
| 27 | 120 | +.00503801 | 14.048 |

Pick the first set if $s>0$ and the second otherwise. This brings
$s$ into $[-.056,.056]$ in finitely many steps and keeps it there.
We still have to control the distortion **inside** the triplet,
using either set on demand.

### What the finite checker proves

For the normalized triplet map $B$ of each listed word put

$$
 E=B^\dagger B,\quad \tau=\operatorname{tr}(E)/3-1,\quad
 F=(E-(1+\tau)I)/\tau .
$$

In each set $.0025<\tau<.035$ for every word. The convex hull of
the $F$ reaches beyond radius 9 along both signs of every coordinate
axis of traceless Hermitian matrices. Use orthonormal coordinates
$(E_{00}-E_{11})/\sqrt2,(E_{00}+E_{11}-2E_{22})/\sqrt6$ and
$\sqrt2$ times the real and imaginary parts of entries 01, 12, 20,
in this order, dividing all eight by $\tau$.

Each list of eight words supplies the columns of a real matrix
$A$ in those coordinates. For each axis $i$ the two successive
lists give invertible systems $A x=\pm e_i$ with $x_j>0$ and
$1/\sum x_j>9$. Dividing by the sum gives the required convex
combination. This only proves existence of a good **single word**.
No physical mixing is used. The lists were found by a numerical
search. Verification uses 192-bit ball arithmetic on all 32
systems, with the [geometric turns](../flight/certificate.py)
and exact filter formulas. It needs no optimizer.

### Keeping the triplet bounded

Let $t=\operatorname{tr}(TT^\dagger)$, $H=TT^\dagger/t$.
If $t\ge30$, the smallest eigenvalue of $H$ is at most $1/30$,
since $|\det T|=1$. Thus

$$
 \|H-I/3\|_F^2\ge\tfrac32(1/3-1/30)^2>1/8 .
$$

At least one coordinate has magnitude greater than $1/8$.
Choose its opposite signed axis. By the convex combination above
some word in the required set satisfies $\operatorname{tr}(HF)<-9/8$.
Append that word. The new trace relative to the old is

$$
 t'/t=\operatorname{tr}(HE)=1+\tau[1+\operatorname{tr}(HF)]
 <1-1/3200 .
$$

When $t<30$, any listed word gives $t'<30\operatorname{tr}(E)<94$.
Therefore from any finite product the two bounds $t<94$ and
$|s|\le .056$ can be reached together and maintained. The
choice depends only on the operator product of the planned
letters. It requires no knowledge of the input hand.

### Why this supplies actual approximating words

Fix any one letter $L$. Start inside these bounds, append $L$,
recover both bounds, and repeat. Immediately before each designated
$L$, the normalized full products lie in a compact subset of the
invertible matrices. The norm bounds give bounded entries and
the determinants stay bounded away from zero. Take a convergent
subsequence $P_n$. Between successive cuts the product is
$P_{n+1}P_n^{-1}=A_n L\to I$. Removing the first letter gives a
sequence of **native** words $A_n\to L^{-1}$. Only the proof
uses the inverse of $P_n$. Any such finite word can start from
the original opening because all letters preserve prices, signs
and edge values and need only upper partners. The local records
of those comparisons remain.

In particular R can be undone in the closure, so the isolated
$U_j$ and their inverses belong to it. The [three-port
calculation](../CURRENT.md#from-three-settings-to-twelve-inferred-generators)
and the [finite pulse argument](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L755)
then give $SU(3)\times SU(2)$. For the remaining relative phase,
first apply $n$ [moving blocks](../CENTRAL.md) on the fresh
spectator at 1. Each restores that spectator, and its map is
$e^{i(5/18)D}R^4$ up to a scalar, where $D$ projects onto the
doublet. Indeed the ready filter at price 3 differs from R only
by a scalar. For each fixed $n$, follow with an approximation to
$R^{-4n}$ as accurate as needed. Positive multiples of $5/18$
are dense modulo $2\pi$. This proves the claimed block-unitary
approximation up to common phase and scale.

## What this fixes about the current

In this single-hand experiment every branch before sharp termination
is block diagonal in the travelling frame. Limits cannot add a
unitary mixing the two blocks. Conversely the construction above
includes every block unitary up to overall phase. Thus the unitary
part of the normalized closure, as read on the [25-coordinate
detector](../CURRENT.md), is **exactly**
$$(U(3)\times U(2))/U(1)_{\rm common}.$$
Its dimension is $9+4-1=12$. In a traceless convention its Lie
algebra is $\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak u(1)$.
This statement counts reversible limits. The instrument also
has nonunitary filters. It proves no absolute phase convention.

One can choose the [twelve-port dictionary](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py)
extending the three measured generators. The [current realization
proof](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L532)
then gives an invariant Gram matrix with eigenvalues 10, 2 and 2/5
of multiplicities 1, 6 and 5, closed brackets and all sixty inner
rotations. These actions are now in the conditional closure.
Which nine additional settings an observer can label independently,
and which calibrated exposure realizes each strength, remain
premises of [FT-CURRENT](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L259).
The [finite classification](../../../../../Lean/Screen/SMStructureAdequacySurface.lean#L195)
does not supply those settings.

### A sign independent of the choice of lift

Suppose the twelve settings transform covariantly under proper
turns, span that algebra and agree with the three active answers.
Two unitary implementers of the same turn then differ by a scalar
on each block. Indeed their quotient commutes with the full algebra.
Thus on each block the turns act projectively. Of the sixty turns,
fifteen have order two. They are conjugate and together generate
all sixty. The checker verifies both facts by permutation, and
counts thirty **ordered pairs** of distinct commuting half-turns.

For such a pair the commutator of the lifts is scalar on each
block. Its square is one because the square of either lift is
scalar on each block. Its determinant is one on each block, so
the triplet has sign +. On the doublet no half-turn can act
trivially on all rays. Otherwise every conjugate and then every
turn would act trivially, contradicting the cycle of the three
different doublet axes. The product of the two distinct commuting
involutions is also an involution, so their projective actions
are distinct. If the two lifts commuted on D, they would share
an eigenbasis. In dimension two there is only one nontrivial
projective involution diagonal in that basis. Hence the doublet
sign is −. This forces the same relative sign for all thirty pairs,
independent of any scalar phase assigned to an individual turn.
The checker also multiplies the lifts in the chosen dictionary.

An observer with a mixed-block preparation should therefore see
opposite interference in the two orders and a return after two
passes. [Holds](INTERFERENCE.md) and [paid retraces](RETRACES.md)
test nearby internal half-turns with a common projected reference.
They do not implement those exact cell turns. No identification
with a physical rotation or a charged constituent follows from
the conditional algebra.

## Controls and limits

With only R, W and the axial port 1, let $x$ be the log ratio
of the ground to excited amplitudes in magnitude. It adds because
the axial turn preserves those levels. Per ready reply $x$ changes
by $-1/32$. Per wait it changes by
$\tfrac12\log[(1-e^{-7/32})/(1-e^{-5/32})]$. At this price
$-3x-s$ increases by more than .032 on **every** letter. This
restricted family cannot even approach full restoration.

For the full family the [finite obstruction](../CENTRAL.md#can-a-finite-history-undo-the-filtering)
still holds. Here the conditioning is on specified histories
under the native lottery. Compactness gives no useful word length
or success rate. In particular, the difference in joint event
probabilities per opening for opposite phases of a balanced input
after at least $n$ ready ticks is at most $.998724^n$ by the
[overlap bound](../PHASE_LIMIT.md).
A limiting block unitary predicts conditional detector readings
by continuity wherever the final conditioning probability on the
normalized output is positive. Deterministic reversible settings,
independent physical turns at twelve ports and an identification
of the electric generator remain open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.restore
~~~
