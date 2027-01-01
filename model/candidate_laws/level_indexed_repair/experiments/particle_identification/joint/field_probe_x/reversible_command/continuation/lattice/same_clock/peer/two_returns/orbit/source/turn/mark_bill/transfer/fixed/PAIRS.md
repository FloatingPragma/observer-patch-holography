# What H learns by keeping both answers

**2a · A retrospective test suggested by OpenRSI.** The [reversal](README.md) gives a sharper comparison than the fraction 7/12. H keeps its own two answers, at the 48th and 56th receipts from P on one release with Y registered throughout. Write zero for a new Y number and one for an unchanged number. Each of the 24 opening choices counts once. These are exact frequencies for this preparation.

| Action | H | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|---:|
| Idle | Either | 6 | 0 | 0 | 18 |
| Spend all four units together | Either | 6 | 0 | 0 | 18 |
| One unit at F | Either | 3 | 3 | 3 | 15 |
| Apply the reversal | 662999 | 0 | 6 | 2 | 16 |
| Apply the reversal | 1728345 | 0 | 6 | 10 | 8 |

At 1728345 the 01 and 11 counts are 6 and 8, giving 14 of 24 with **second answer one**. The [earlier direct sum](../../../calibration/modular/JOINT.md#what-if-the-two-fast-readings-overlap) with a flip on B gives the same 14. Its shared component flips C, contributing 2 to 01 and 6 to 10. In the independent component C stays fixed, contributing 4 to 00 and 12 to 11. H sees none of those four expected 00 cases.

## Equal rank is impossible under a reversible step and full support

Consider any finite description of these readings with the following premises.

* The two alternatives at each reading are complementary sharp projections of equal rank. This is necessary for a complete two-level transition that bijectively pairs the two subspaces. The basis may change between contacts.
* From immediately after the first reading to the second, one unitary U acts on the entire stated space, including any retained memory needed to implement the command.
* Conditioned on the first zero, the post-reading preparation has full support on the first zero subspace. This holds, for example, for an ideal projection of a faithful reference. The first one preparation is supported in its corresponding subspace.

A zero followed by zero has probability zero. Positivity and full support mean **every vector** in the first zero subspace is sent into the second one subspace. Their dimensions agree. The image therefore fills the latter. Unitarity sends the orthogonal complement into the second zero subspace. This predicts zero cases of 11, whereas H sees **8 at one placement and 16 at the other**.

This argument needs no tensor product, no assumed odds and no external time. It applies to larger finite systems under the same premises. Full support matters. An unused memory initialized in a single ready state may leave parts of a projection unoccupied. A command selected by an external record absent from the representation need not act as a single unitary on that representation.

**Finite errors.** Let $P_i,Q_i$ be the projections at the two readings. The two diagonal blocks $Q_i U P_i$ have equal squared Hilbert–Schmidt norm. Indeed their squared norms are obtained by subtracting the same off-diagonal squared norm $\|Q_0 U P_1\|^2$ from the ranks of $Q_0$ and $P_1$ respectively. If the subnormalized first-zero preparation is at least $aP_0$ with $a>0$ and the first-one preparation at most $bP_1$, this gives $p_{11}\le (b/a)p_{00}$. Without a lower bound one cannot turn a small measured frequency into a uniform exclusion. The exact census suffices here.

## The same test with feedback

OpenRSI's instrument argument also covers feedback. Include the first reading and subsequent command in positive maps $M_i$ whose sum preserves trace and the identity on the same finite memory. Put $L_i=M_i(I)$ and let $Q_i$ now be the second reading's effects. Assume equal traces for each pair of effects. The second pair may use a different basis or apparatus. The first effects are $M_i^*(I)$, with the same traces as $L_i$. Since $L_0+L_1=Q_0+Q_1=I$, expansion gives

$$\operatorname{tr}(Q_0L_0)=\operatorname{tr}(Q_1L_1).$$

For $aI\le\rho\le bI$ with $a>0$, positivity bounds $p_{ii}=\operatorname{tr}(Q_iM_i(\rho))$ between $a$ and $b$ times this common trace. The same contradiction follows without a sharp first reading or unitary dynamics. A nonunital channel is outside this argument.

## What remains possible

The twelve measured position and memory combinations have unequal C ranks. At 1728345, four combinations give zero and eight give one. At 662999 the ranks are two and ten. The measured permutation pairs all C zeros with ones and pairs the remaining ones among themselves. The complete B transition still works in this representation. The exclusion concerns identifying C as a second complete sharp two-level transition on the same fully occupied space. It leaves coherent extensions with extra preparation assumptions to be tested.

Run `python3 -IBS response.py` here. The [check](response.py) reads both answers in each trial and verifies the ranks, pairings and frequencies against the [books](books.json.gz).
