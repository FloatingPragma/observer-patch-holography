# Can opposite orders of two sky turns give a minus?

**Yes, when the two turns use separate references for the fast sign.** B receives the charged weak doublet on the lowest selected line. For all fifteen pairs of commuting half turns the order comparison gives a minus on every input when the fast signs are separated. It gives plus when both turns use the same reference. No outcome is discarded during the comparison.

[Order counters](weak_turn.py) · [Full operator checks](test_weak_turn.py) · [Weak and price selections](WEAK_ORBITAL.md) · [Two sign algebras](ORBITAL_BALANCE.md#which-observer-keeps-the-orientation)

## What turns

Use `20261203-electric-seams-v1/level202-r7904`, opening 79044661257994, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On replicas H 1553752688 keeps its upper and A 1553752664 sends L to B 1553752667. Use the attenuated lower line of the three-stock comparison at B port 10. From the strict attempt the probability is $11(1-1/\sqrt2)/384$ on the supplied singlet input. Choose the uniform mixture of all four directions. The loaded chamber has charge $-2e$, an increment of $-e$ over the held singlet. For the reference B uses a separate neutral chamber with two U in the [symmetric lower line](ORBITAL_BALANCE.md). The normalized amplitude at an unordered pair there is $\sqrt2$ times the symmetric ordered amplitude. Internal permutations intertwine this identification.

Stay on the ordinary chamber with faces and bridges parked. No one-cell field reader is installed. B supplies the path control and the coherent sign readers. A sky turn permutes all twelve ports of B, acting on the weak assignment and both charged positions together. Each permutation can use neighbour exchanges on the connected cell with the routing phases matched. No code charge changes. The completed permutations preserve each selected energy. Compare turns $A,B$ in both orders by interfering the paths. The bright effect for words $U,V$ is $(U+V)^\dagger(U+V)/4$. Here the letters $A,B$ in formulas denote turns.

## How to separate the two signs

Write $S_x,T_x$ for the slow and fast two-outcome observables on each chamber, defined by the signed fifth-turn bins. They act on independent two-dimensional factors. A proper rotation $g$ conjugates $S_x$ to $S_{gx}$ and $T_x$ to $T_{gx}$. This follows by conjugating the defining port turn. Thus on the two Pauli triples it acts by the corresponding rotations of the two bearing frames. Each is faithful by its action on the twelve distinct labelled vertices. On the full four-dimensional space the unitary is the product of those two lifts up to one scalar, since together the two matrix algebras span every matrix.

In either frame two distinct commuting half turns have perpendicular axes. Their lifts anticommute. Indeed a half turn has a lift proportional to its Pauli component along the axis, and perpendicular components have zero anticommutator. The two minus signs cancel when the same four-dimensional space carries both turns. The ordinary port permutations commute exactly.

Supply one coherent comparison between the charged and neutral chambers,
$$
 F=\tfrac12\left(I+\tfrac14\sum_{x=0}^{11}T_x\otimes T'_x\right).
$$
This operation exchanges only their fast factors. The twelve unit fast bearings have second moment $4I$ when summed. In orthonormal coordinates the sum divided by four is $\sum_j \sigma_j\otimes\sigma_j$. The two frames have the same handedness because they carry equivalent copies of the four-dimensional representation and the sign construction uses the same rotation words. Thus $F$ is the usual two-level exchange with the slow factors fixed. B can compare the three commuting Pauli products, reverse the phase on their common all-minus space and uncompute the comparison. The axis components are the corresponding linear combinations of the registered signs. The coherent joint instrument is supplied. The tests verify the exchange and its action on all 48 sign operators in the actual measured spaces.

Use $A\otimes I$ for the first turn and $F(B\otimes I)F$ for the second. The fast operations now commute because they act on separate factors. The slow operations act on the same charged factor and anticommute. Hence one order is the negative of the other, including with arbitrary retained references. Routing both through $F$ restores commuting words. The scalar chosen for either lift enters both orders equally.

## Can one intervening reading also change the result?

Yes. Insert just the fast sign $T_x$ as a reflection between the two permutations on B. In both paths this is a coherent phase reversal of the negative bin. Write $g=AB$. The relative product for the paths $A T_x B$ and $B T_x A$ is conjugate to $T_x T_{gx}$. The bright probability on every input is therefore $(1+b_x\cdot b_{gx})/2$, with $b$ the fast bearings. The twelve poles contain four that $g$ sends to their antipodes. These give zero. Each of the other two values $(1\pm1/\sqrt5)/2$ occurs four times. If B instead **records** the midpoint sign, the two flag amplitudes use $(I\pm T_x)/2$. Summing their probabilities averages the reflection and no-intervention results.

| Comparison | Bright probability |
|---|---:|
| Ordinary turns | 1 |
| Reflect one fast sign in both orders | 0, .276393 or .723607 |
| Record that sign without selection | .5, .638197 or .861803 |
| Separate fast references | 0 |
| Both turns on the second fast reference | 1 |

Seed 79044661258012 gives $2^{30}$ simulated strict attempts per pair, pole and instrument. The counters retain the accepted totals and every subsequent outcome. At least 8.99 million prepared copies enter each setting. Conditional on the preparation counts a simultaneous 99% radius for 900 bright frequencies is below .00085 by Hoeffding with $\log(4096/.01)$ in the numerator.

The slow component supports a spin-half order test at fixed charge and price. The ordinary whole word retains a compensating fast contribution. This experiment distinguishes the two operations with calibrated references. It does not show that an unassisted turn acts on just the slow sign. Neither operation exchanges two identical charged excitations, so the [statistics comparison](../../row_07/filled_junction/README.md) remains independent.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_turn
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_turn.py
~~~
