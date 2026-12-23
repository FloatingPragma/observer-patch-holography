# A3 · Which probabilities does maximum randomness select?

[Hinge](README.md) · [A2](MEANING.md) · [Exact counts](records/unseen.json) · [Reader](unseen.py) · [Balance lemma](lean/Unseen.lean) · [Projection theorem](selection/Projection.lean) · [Earlier order proof](selection/SELECTION.md)

**Result.** On the fixed signed experiment there is a finite sufficient condition for the complete information projection. When an answer is hidden, the mean of a compatible signed comparison must stay unchanged at each reached register. With that requirement the actual integer update and a uniform reference give a unique distribution of complete records. There are 62 rates counted by instrument type and 59 distinct numerical probabilities. Entropy selects 10,248 fair cases without any balance condition on those cases. The calculation uses no assumed Born probabilities. It does use the signed update and this additional balance requirement. Equality of shared pages alone is weaker.

## 1 · Inputs, alternatives and reference

Use the [issued contact program](signed_service.py) after a complete 20-cell release. Fix the tree, targets, commands, reset locations, ports, role conventions and timing order. Keep the 30 initial signs and one answer per primary question. A copy is determined by its original answer. The random variables are records on those slots, never cell coordinates or scheduler time.

The raw reference gives equal weight to the two labels of each such binary slot independently. Map it to every observer book by the prescribed delivery routes, including copies. The reference is positive on the raw assignments. It can include impossible sequences, because the routes are defined even for a formal string of labels. The candidate family gives those strings zero mass when an update has zero identity count. This choice of reference treats the two directions symmetrically and counts each physical reply once. It does not encode a conditional probability table.

A competitor is any joint distribution of openings and replies. It may use correlations between trials, openings and future answers, or different probabilities on histories reaching the same register. Apply the following constraints **on aggregate**, within each scheduled step and current register. For a register reached with positive mass, use the conditional distribution pooled over all histories reaching it. The following conditions are sufficient.

1. Exclude a zero branch. An empty register cannot give a normalized next reading.
2. Leave the next probability free at the equal-continuation cases identified below. These include every blank input.
3. On the remaining branches of an unreported check A, take a compatible counter Q and read its ratio to the identity before and after. Preserve the mean of this reading on that group. One separating Q suffices. The full rule satisfies it for every compatible Q.

The third condition is a test of two ways of reducing the record. One listener adds the two *unnormalized* signed updates before reading the ratio. A second averages the normalized ratios on the actual conditioned books. The first calculation is available from integer addition alone. Agreement of these two readings is the test. Ordinary agreement on the earlier sign does not imply it. It must be justified separately if the primitive apparatus changes.

## 2a · Recover the price of an answer without asking the lottery

Let $N=n(I)>0$, $x=n(Q)/N$, $t=n(A)/N$ and $c=n(AQ)/N$, including the oriented product sign. Put $d=k^2+1$ and $e=2k$. The two new identity counts in units of N are $a=d+et$ and $b=d-et$. With both positive the updated ratios are $y=(dx+ec)/a$ and $z=(dx-ec)/b$. The sign weights have not been used.

Adding the two integer columns gives $ay+bz=(a+b)x$. If $c\ne tx$, then $y\ne z$. The mean constraint on an unknown positive fraction p gives $py+(1-p)z=x$. Subtraction yields

$$
p=\frac{x-z}{y-z}=\frac{a}{a+b}.
$$

The first expression uses only the three calibrated readings of Q. The second is precisely the rule implemented in [memory.py](memory.py). [Unseen.lean](lean/Unseen.lean) checks cancellation, separation and uniqueness. As an example, the XZ contact leaves the Z reading at the second end at $20/21$ or $20/61$. The incoming reading $4/5$ gives $p=189/250$. The response is unique without prescribing that frequency.

**Exhaustive domain.** [The finite calculation](unseen.py) follows all nonzero branches of the 80 programs. Equal pairs of integer register and remaining program share a proof. There are 106,240 positive complete words over those programs, with 21,264 distinct nonterminal cases. The earlier support analysis also considers zero-weight alternatives. This count includes only paths with nonzero updated register.

| What determines the next weight | Sharp | Weak |
|---|---:|---:|
| Blank input | 80 | 0 |
| Only one branch exists | 152 | 0 |
| A counter on disjoint cells | 10,576 | 1,536 |
| A compatible counter sharing a cell | 4,720 | 4,200 |

This table counts available witnesses before removing unnecessary constraints. The reader chooses a disjoint counter first. It never queries A itself. In 6,552 overlapping cases the selected comparison differs from A by a product already certain in that register. These provide no independent physical detector of A. All witnesses involve at most two marked cells. Their exact conditional gaps are at least $1/13$. A residual mean imbalance of at most ε, with the conditional readings exact, permits an absolute probability error of at most $13ε$. The proof concerns ledger ratios reconstructible from the records. A physical claim about an independent measuring device would require its calibration.

## What entropy can decide without a balance test

Build the tree **backwards** from the actual two integer updates. A leaf carries the empty label. At each node give each supported edge the pair consisting of its selected fraction and its child's label. The node's label is the unordered multiset of these pairs. Equality here is exact, including all rational weights. An interned integer merely names the resulting tree.

If $n(A)=0$ and both children have the same label, leave the split unconstrained and propose $1/2$ for each reply. This criterion is evaluated before assigning this node any probability. Otherwise use support or a separating comparison. The zero-input test is a sufficient way to locate the symmetric cases. The proof of the optimum uses only equality of child costs. The computation compares to `memory.chance` afterwards. Its separate witness audit also checks that every omitted comparison would be satisfied.

* There are 10,248 free cases, including all 80 blank inputs, 5,024 with a disjoint witness and 5,144 with an overlapping witness.
* Support alone handles 152. Of the remaining 10,864 cases, 10,832 give unequal weights and 32 give equal weights with asymmetric continuations. The latter end with $X_1$ followed by $Y_0$ or $Z_0$.

For a node S let $V(S)$ be the expected remaining log density relative to uniform signs under the proposed distribution. Put $V=0$ at the end of each trial. For children $S_w$ and proposed fractions $p_w$,

$
B_w=\log(2p_w)+V(S_w),\qquad V(S)=\sum_{w:p_w>0} p_w B_w.
$

Equal labels imply equal V by induction. At a free case both $B_w$ are therefore equal, since $\log(2/2)=0$. At a constrained case the aggregate fractions are fixed. In **either** case, if a competitor sends masses u and v along the two edges, then

$
u(B_+-V(S))+v(B_--V(S))=0 .
$

At a one-edge node take just its supported term. [Continuation.lean](lean/Continuation.lean) checks this cancellation and the telescoping step. Summing over groups and then over positions cancels the intermediate V terms. Each trial starts at a specified blank root and ends at zero. The resulting expected log density equals the same sum of root costs for every feasible competitor. This proof allows the masses reaching later nodes to differ. The constraint groups use the current register and the position in the fixed program, so their successors have well-defined continuation costs.

**Control.** In T.ZX with $X_1$ first and prefix $+,+,+,-,+,+$, the two possible $X_1$ reports leave $Z_0+$ probabilities 1 and $9/25$. Keep the latter conditional probabilities fixed. If $X_1+$ is allowed probability u without any other restriction, the two remaining signs have entropy $H(u)+(1-u)H(9/25)$ in nats. The unique maximizer is $1/(1+\exp H(9/25))=0.342219669\ldots$ instead of the issued $1/2$. The [test](test_unseen.py) executes those two updates. A fair immediate split need not maximize entropy of the complete book.

## 2b · Uniqueness on whole observer books

Use the smallest common-radius contact balls about 0 and 1 that cover the issued sphere. At three contacts the union has 18 cells. At four each ball has 19 and the union has 20. Both contain the connected panel 0, 1, 2, 6 in archive labels. Equal weights respect the interchange of the ends. The proof works for any strictly positive weights on this cover.

Each restriction is injective. The [four-cell reconstruction](PANELS.md) recovers the entire opening from three triplets. The [bridge decoder](SERVICE.md) recovers every primary reply and trial cut from the central journals. These determine the deterministic repairs, packets and copies. Conversely the opening and primary replies determine each patch record. This is a comparison after collection. The same maps transport the reference to both patches so they agree on the overlap.

Write $P$ for the law obtained by fair opening signs and fresh draws with the selected fractions at every step. Write $R$ for the raw reference. Let $Q$ be any feasible competitor. Support gives $Q\ll P$. On this support $\log(P/R)$ is the sum of $\log(2p_w)$ over the scheduled transitions. The fair opening contributes zero. The preceding cancellation establishes equal expectations of this sum under P and Q, including across resets and for arbitrary dependence on earlier trials. Injectivity gives the same identity on either patch. Thus

$$
\sum_C w_C\left[D(Q_C\Vert R_C)-D(P_C\Vert R_C)\right]
=\left(\sum_Cw_C\right)D(Q\Vert P).
$$

This supplies the support, fixed-expectation and separation inputs to [Projection.spec](selection/Projection.lean) for [InfoProjectionSpec](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L163). The right side is nonnegative and vanishes only at P. Feasibility follows from the integer cancellation at every compatible counter. This proves uniqueness over **all** couplings in the specified class.

For example, correlate the first fair signs of two separately reset T trials while preserving the marginal distributions of both trials. This respects every aggregate comparison. Entropy excludes that correlation. Maximum randomness selects the conditional law at every full prefix of positive weight. A finite deterministic seed tests the implementation only.

## The exact limit of the proof

[Earlier selection](selection/SELECTION.md) works with common reduced question names and a balanced menu. The present proof compares book averages at the same reached register. It does not identify responses merely because two unrelated commands have the same rational name.

Drop the mean constraint and keep just the issued program, support and matching shared pages. On a final question with two possible signs of unequal weights, replace them by equal weights. Both endpoints still agree and the raw entropy strictly increases. Even when both terminal orders and the two single marginals must match, the [alternative T.YY table](selection/SELECTION.md) gives a strict improvement without the common-name restriction. Thus agreement of records by itself cannot select the odds.

**Exact counterexample for the same cover.** In the oriented T.YY convention of that table, take cells in the order $++,+-,-+,--$. The [direct check](test_pooling.py) obtains $(360,10,40,90)/500$ for every preparation word and both orders. Replace it by $(344,26,56,74)/500$. Both tables have full support and the same row sums and column sums. Either endpoint can answer first from its original marginal. The second can condition on the received page and give the new joint law. Every other trial can keep its original law. For a numerator vector n, the entropy is $\log 500-\log(\prod_i n_i^{n_i})/500$. The competing integer product is strictly smaller. Each separating patch therefore has strictly larger entropy and strictly smaller divergence from the uniform reference. This refutes the unrestricted optimum even if matching terminal orders and both marginals are added to agreement.

A second limit occurs beyond the issued menu. After two sharp preparations aligned with both ends of a contact, either report of that contact leaves exactly the same normalized register. Balance then says nothing about its probability. At unit input contrast the installed rule gives 9/10, whereas maximizing the two-label entropy alone gives 1/2. A compatible-order comparison with the sharp preparation, or another independent condition, is needed there.

These controls are why the general A3 row remains conditional. The result selects all issued odds from an independently stated balance test and the given signed counter dynamics. It does not force that dynamics or the balance test from bare page agreement. [Tests](test_unseen.py) include both controls. Run `python -m model.candidate_laws.hinge.unseen` for the exhaustive computation.

## An alternative test using mixed preparations

**Observable question.** Hub 1 asks $X_1$ and hub 0 asks $Z_0$ after the six T preparation reports. Take the order $X_1$ first. Each author can orient both reports using only those first six signs and the [frame convention](bell.py). With oriented $X_1=-1$ the remaining $Z_0$ is certain. With $X_1=+1$ the positive Z fraction is $9/25$. At prefix $+,+,+,-,+,+$ the orienting sign for X is negative, so this is the same control as above.

The [archive check](test_pooling.py) counts each shared trial once on the [issued records](issued/README.md). The two opening seeds give 196 and 189 certain-branch visits out of 384 each. All 385 such Z reports are positive. Of the other 383, 147 are positive. A fair first split predicts 384 visits on average, against 262.8 from the alternative $0.34222$ split. These are observations of a supplied sampler. They test the implemented distinction and give no independent derivation of either probability.

**An independent route to the constraint.** The following argument replaces the hidden-outcome mean assumption above. It uses only support, a comparison of randomized preparations and one exchange of two compatible questions. It assumes that mixing can be done on repeated preparations with a concealed label, and that one can align marked sharp probes and reverse sign conventions. For fixed orders take the conditional frequencies at each prefix within a trial, pooled over all other trials. No independence between trials is imposed.

1. Write $t=n(A)/n(I)$. Randomly change the sign conventions of the comparison record, retaining A's sign. On each site choose the X and Y signs independently and give Z their product. Restrict to choices with overall sign +1 on A. These are changes of convention in the signed algebra. A word Q has sign given by a binary character of the group of choices. The only characters trivial on the kernel of A are I and A, since the quotient has order two. All others cancel in opposite pairs. Thus the average normalized register retains only I and $tA$. Each trial's reported sign for A survives this relabeling.
2. **Extra equivalence to establish.** When the averaged normalized register is blank, the concealed mixture has the same mean response as a blank for that marked question. Blank preparations related by opposite sign conventions are equivalent, so that mean is zero. This is a condition on responses of different preparations after erasure. A convention change on one record cannot establish it.
3. For sharp A a positive pole occurs on the issued T.ZX order with the first seven signs $+,+,+,-,+,+,+$. The final Z cannot report minus by support. Transport its mark and use the opposite pole to t. Pool $n(I)$ copies of the test preparation and $|n(A)|$ copies of the opposite pole, with the conventions above. The average is blank. If the unknown sharp mean is m, zero mean gives $n(I)m-n(A)=0$. This fixes every sharp reply. A mixture with contrast $3/5$ needs five test preparations for three negative poles. A rival sharp mean of $-1$ would leave a detectable mean of $-1$ on that mixture.
4. For the weak comparison use the first seven positive replies of [D.XZ](selection/PROOF.md). Let $C=X_3$ and $W=X_0 Z_1$. Both begin at zero contrast. Ask C first and W has contrast $\pm16/25$. Ask W first and C has contrast $\pm64/125$. These numbers come from [integer updates alone](pooling.py). Require the same matched probability of the positive pair in these two orders. Since both first replies are fair and the second sharp mean is already determined, the weak mean at $16/25$ must be $64/125$. A balanced mixture of opposite preparations fixes its negative and transfers the calibration to every occurrence of that contrast. This is the only nonzero weak magnitude in the 80 programs. Hence $p_+=(1+4t/5)/2$ for every issued weak comparison.

[The exhaustive reader](unseen.py) checks both derivations at all 21,264 cases before comparing each result with the supplied sampler. The [calibration receipt](records/unseen.json) gives the two D contrasts. Since the second argument fixes all individual trial marginals, the expectation of the log density of their product is again fixed. The same two-patch KL gap above therefore selects the complete record law, including independence of the opening and successive trials at the optimum.

The two proofs have different hypotheses. A device that can consult the hidden preparation label can violate the second. A device that changes the mean of an undisclosed compatible comparison can violate the first. Neither equivalence is implied by having identical page copies. The decisive experiment would implement preparation erasure or the compatible comparison with an independently justified detector. Simply running the signed sampler again cannot do that.
