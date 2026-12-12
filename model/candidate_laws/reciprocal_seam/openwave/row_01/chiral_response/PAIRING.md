# Would one mass pairing settle the weak split?

**Yes, conditionally.** One nonzero pairing of the kind below forces one weak
response to vanish. No mass value or specific partner is required. The
[five-receiver experiment](DESIGN.md) measures sums of transfers. It has
no record of the required pairing. The distinction matters for
[OW-01](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690).

## The comparison

On the [Level 1 replay](readings.json) observers 13 and 8 receive the two
weak products from 10 and 11. Observers 3, 18 and 5 receive three colour
references from 0, 1 and 2. Each receiver compares its own signed change
with the sender's opposite copy and checks restoration at the return.
For a subset of the five bookings, the observers can add just the selected
receivers' changes. Repeating this on the other subsets compares readings
on separate preparations. The records order the exchanges on each copy.
No elapsed time is inferred.

For the pairing argument let a **letter** be a choice of two or four
distinct labels from the five. There are ten pairs and five quartets.
Their proposed common description is one all-left Weyl multiplet
$M=\Lambda^2 V\oplus\Lambda^4 V$, where $V$ is the five-dimensional
single-stock space. The [exterior basis](../../../../../../Lean/Screen/ExteriorComponentBridge.lean)
explains the subset notation. Counting every subset once is an apparatus
choice. No fermion identification or mass follows from that count.

Take real responses $(c,c,c,u,v)$ relative to vacancy. Assume $c\ne0$ and
$3c+u+v=0$. The response $q_x$ of letter $x$ is the sum of its entries.
The parent response is $d=u+v$ by the separate formation comparison.
These are hypotheses of this argument. The [fifth-moment identity](Fifth.lean)
allows three distinct colour readings and does not require trace balance.

## Why one entry is enough

Consider a complex bilinear coefficient $K_{xy}$ with **both** letters in
$M$. A Lorentz scalar formed from two left Weyl fields contracts the spin
indices with the antisymmetric two-spin tensor. The remaining internal
coefficient is symmetric. The proof below even allows arbitrary complex
entries. An unbroken electric phase on the two fields multiplies an entry by
$\exp(i\theta(q_x+q_y))$. Invariance for all small angles gives

$$
(q_x+q_y)K_{xy}=0.
$$

The colour centre acts by a cube root of unity for every colour label.
Hence a nonzero invariant entry has a combined number of colour labels
divisible by three. This is weaker than full colour invariance. The possible
charges, including multiplicities within each colour representation, are

| Type | Subsets | Responses |
|---|---|---|
| Triplets | one colour with either weak label | $c+u,\ c+v$, each three times |
| Antitriplets | two colours, with neither or both weak labels | $2c,\ 2c+d=-c$, each three times |
| Singlets | both weak labels, or all three colours with one weak label | $d=-3c,\ 3c+u=-v,\ 3c+v=-u$ |

The centre permits a triplet with an antitriplet, or two singlets.
The four triplet sums are $-v,u,-u,v$. The six singlet sums are
$-6c,u,v,-2v,3c,-2u$. A zero anywhere therefore forces $u=0$ or $v=0$.
In particular $d\ne0$ and the unordered pair is $\{0,d\}$. A concrete
check pairs the weak double with the quartet containing all three colours
and the first weak label. The total is $u$. Choosing the other quartet
gives $v$.

[PacketPairing.lean](PacketPairing.lean) checks every allowed count and the
complex entry implication in `whole_of_pairing`. The [enumeration](measure.py)
finds 20 unordered candidates including self-pairings at the released
weights. These are entries satisfying the two necessary tests. Colour
contractions relate entries, and a candidate may have zero amplitude.
At $c=1$, the alternative $(u,v)=(-1,-2)$ has the same trace, parent and
colour multiplicities and no candidate. Allow an independent conjugate
multiplet and every letter can instead pair with its complement for **any**
trace-balanced assignment.

The [odd-minus-even comparison](Fifth.lean) gives a separate check on
the implication. Complementation reverses charge at trace zero. It
interchanges even and odd degree. The empty subset contributes zero to the
fifth moment, so $\operatorname{tr}_M Q^5=-60c^3uv$. A single surviving
entry forces this trace to vanish. Conversely, observing this zero alone
does not produce a pairing.

## What would count as a pairing record?

Observers would need to identify one transition from $x$ to the dual of
$y$ in the same matter description, or creation of the pair $x,y$ from
the calibrated vacuum. They would compare incoming and outgoing charges,
including the apparatus, and verify the colour selection and a nonzero
amplitude. An uncompensated external source could supply the missing
charge. The invariance test must exclude that contribution. A coherent
comparison to an idle arm at multiple phase settings could test the phase
of the transition. A probability alone cannot distinguish multiplication
by a phase. Exact invariance needs a symmetry proof or a resolving
calibration with a stated domain. Finite uncertainty near zero cannot
certify the equality over arbitrary real weights.

An ordinary matrix element from $x$ to $y$ tests $q_x-q_y$. The strict
conversion at 10 and 11 preserves the double's $u+v$ for every split.
It exchanges two units of material load for two singles. It does not
supply a bilinear between two letters of $M$.

There is an exact obstruction for the **literal subset realization**.
The [registered repairs and exchanges](../../../SPEC.md#material-repair-and-booked-measurements)
conserve total load. A pair of letters has load 4, 6 or 8. Even allowing
arbitrary additional complete five-stock determinants on each side, the
incoming load from blank slots is a multiple of five and cannot equal
the outgoing load. Likewise an incoming load 2 or 4 cannot equal the
complementary load 3 or 1 modulo five. The Lean lemmas `no_blank_to_pair`
and `no_letter_to_dual` establish both statements. This leaves open an
effective excitation with a different load identification or a measured
reservoir carrying the missing load. Assuming an electrically silent weak
stock in that reservoir would already assume the desired result.

[Can the other station supply the pairing?](REFERENCE.md) On a fresh comparison between 1 and 25, the neighbouring stock carries away the whole complementary weak count. The two stations together give a visible return. No measurement preserving the outside load produces the corresponding local coherence.

## Earlier OPH evidence and choices

The [26 October 2026 chiral action](https://github.com/FloatingPragma/observer-patch-holography/blob/53df9a2b91bf8d0bfe16e32e8db7a7e9f5c27025/model/common_source/chiral_candidate/ACTION.md#L28-L104)
uses $Q^T K+KQ=0$ before the [12 November OpenWave candidate audits](https://github.com/FloatingPragma/observer-patch-holography/commit/a3cd7b9740bd8cf796a926c1ef0ab2d9d1bfff93).
It also supplies $Q=T_3+Y$, a neutral scalar background and trial
couplings. Its zero-background control removes the mass term. This
establishes an earlier use of the test, with known targets, on another
construction. The [operator archive](https://github.com/FloatingPragma/observer-patch-holography/blob/53df9a2b91bf8d0bfe16e32e8db7a7e9f5c27025/model/observer_particles/results/representation_identification_operators.json)
uses fundamental weights $(-1/3,-1/3,-1/3,1,0)$ in the recorded subset
order. The released convention $(1/3,1/3,1/3,0,-1)$ reverses the common
sign and exchanges the two weak labels. Both operations preserve the
criterion. Mixing a right-handed sign into just one all-left slot does
not. [Weyl conventions](../../../../../../Lean/Screen/WeylYukawaConventions.lean)

The [10 November particle–hole symmetry](https://github.com/FloatingPragma/observer-patch-holography/blob/b104622c8dd08eeaede1e04a784e9c4ff541c621/model/particle_primary_charge_conjugation/PROOF.md#L45-L96)
pairs full occupation sectors. [Exterior conjugation](../../../../../../Lean/Screen/ExteriorSelection.lean)
exchanges the two parity choices. Neither gives a pairing *within* one
choice. [Odd expectation under a permutation](../../../../../../Lean/Dynamics/ChargeConjugation.lean)
requires an invariant distribution and an odd observable on that same
ensemble. The signed electric sum is odd under complement on the full
ensemble for every balanced split. Restricting to even degree removes
that permutation. No independent physical symmetry selecting the split
on Reciprocal Seam follows from these earlier results.

From the research repository root, check the finite implication with

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/chiral_response
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/PacketPairing.lean")
~~~
