# Can an observer undo the loss using the full record?

**For a sign in the upper doublet, the recorded turns specify an exact inverse. But its clock adds no relative phase.** In the lower triplet the clock does distinguish energies. Even with the complete records there is a limit to how well a decoder could restore an unknown two-level input. The limit also applies to a joint encoding across the lower hands of a settled sphere.

[Recovery calculation](recovery.py) · [Unconditioned signal](LINE.md) · [Moving hand records](../row_04/MOBILE.md) · [Area estimate](../TRIPLET_MEMORY.md)

These are implications of [Duet](../../SPEC.md) on L0. The final law remains open. The inverse, a reference qubit and arbitrary decoding operations below are tests of what the law could preserve. They are supplied mathematical instruments. No observer in the archive performed such a decoding.

## 2a · Observer measurements and effective fields

### What survives a recorded journey?

Use the two [mobile releases](../row_04/MOBILE.md). A double begins at home 0 among singles, with 19 reserve units at every home. The double never meets an opposite sign. Match each transfer by its two reports. At the incoming holder include every ready reply and wait at the reported price. For an approved affordable load comparison also apply its signed port turn. Follow the double to its new holder on a move. The sharp detector acts on the displaced single. The link contributes only a common phase within each block. This gives a linear map on the input up to an overall scalar. Earlier answers need no time stamps.

The upper block has the common score $\gamma$. Every filter is scalar there. Every turn is a known unitary, including on an accepted hold. Thus for **every** such history the adjoint of the product of those turns restores the original ray. All earlier records have the [same likelihood](../radar/DIRECTIONS.md) for all polarizations within the block. The archive alone cannot read the unknown ray. It specifies how a receiver with access to the output could reverse the transport.

The lower result depends on the code. Restrict the calculated map to two indicated input axes. Consider half of a maximally entangled pair encoded on these axes, conditional on that same record. Report the largest possible overlap with the original Bell state after a deterministic decoder, and the largest conditional success probability of exact reversal with a declared failure outcome.

| Archive | Final holder | Moves | Personal approvals | Input axes | Best Bell fidelity | Exact reversal |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| D | 16 | 59 | 726 | 3, 4 | 1 | 1 |
| T | 2 | 89 | 1263 | 0, 1 | .691698 | .076416 |
| T | 2 | 89 | 1263 | 0, 2 | .931235 | .493892 |
| T | 2 | 89 | 1263 | 1, 2 | .780831 | .172633 |

These are counterfactual conditional calculations. The original D and T hands were sharp $e_3$ and $e_0$. The T row for axes 1, 2 uses the same history with a different input. A history's likelihood depends on the preparation. Neither the rows nor their arithmetic mean estimate a population success rate.

Let $a\ge b>0$ be the two singular values, with the same arbitrary normalization. In Schmidt coordinates the conditional reference and output have coefficients $a,b$ divided by $\sqrt{a^2+b^2}$. The decoder can map the two output axes to the corresponding logical axes. For any decoder with operators $L_j$ its fidelity is
$$
 \frac{\sum_j |a(L_j)_{11}+b(L_j)_{22}|^2}{2(a^2+b^2)}
 \le \frac12+\frac{ab}{a^2+b^2}.
$$
Each diagonal list has norm at most one by trace preservation. The axis decoder attains equality. Every successful exact recovery operator composed with the branch map must be scalar on the input, since even superpositions must be recovered. The sum of those squared scalars is at most $b^2$ by the weaker axis. Attenuating the stronger axis by $b/a$ attains this bound. Conditioning gives $2b^2/(a^2+b^2)$ for the last column.

For a fixed code on the [mobile triplet](../TRIPLET_MEMORY.md), now include all branches with their actual weights in $a,b$. Stop on the next holder tick after $k$ nonaxial turns. The mean optimal fidelity is $\tfrac12+\tfrac12\sum ab$ and the mean exact success probability is $\sum b^2\le\sum ab$. The area estimate there gives $\sum ab\le e^{-\lambda k}$ with $\lambda=1.22571357\ldots\,10^{-7}$. This limit grants the decoder the entire path. It leaves the classical information already learned on that path intact.

### Why adding a fixed turn to the upper clock does not settle it

Suppose a proposed change inserts the same unitary $V$ before each approved turn, leaving all upper rates intact. Ask for the ordinary inverse transport to leave $V^n$ up to an overall phase on **every** record of $n$ approvals. A funded turn $U$ on the first approval followed by a ready face question gives $VU V$ in the new rule. Removing the old $U$ requires $U^\dagger VU$ proportional to $V$. Both events have positive probability on the mobile opening.

Thus $VUV^\dagger$ is proportional to $U$. The trace of the upper turn is nonzero, fixing the factor to one. The upper [port projectors](../../../../law_support/chime/ports.py) at 0 and 1 are distinct rank-one projections with squared overlap strictly between zero and one. Commuting with both forces $V$ to be scalar. The obstruction holds even for an arbitrarily small proposed split. It uses the two different turn axes and the requirement that the same decoder work on both paths.

There is a sharp dimension cost for one way around this. Require an independent clock that commutes with the transport and the **same two-dimensional polarization representation at each of two clock phases**. Two orthogonal eigenspaces of dimension at least two require at least four dimensions. Two copies suffice algebraically, with $U\otimes I$ and $I\otimes\operatorname{diag}(1,e^{i\omega})$. This is a lower bound within that class. A changing comparison frame or a path-dependent reading can avoid the premise. Supplying a second copy and a phase would still leave the physical frequency, its detector and the relation to energy unexplained.

## 1 · Substrate

### Can a collective encoding protect the lower hands?

Take the [settled sector](PROOF.md) of all singles, stable faces and any finite number of spare halves. Fix the block pattern. Let $t$ homes be lower. Keep their entire tensor product, including any entanglement with a reference, as a mathematical enlargement of the product preparations in the simulator. The remaining hands are independent upper spectators. Grant a decoder all lower outputs and the complete classical history. There is no intervening control.

At each lower home record $k$ turns on port 0 or 5 and one more local ready answer after the last of them. Stop once all these reports have been collected. For instance home 0 may wait until the corresponding entries arrive in its journal. Any later almost surely finite stop also works. The ordinary lottery gives each required contact positive probability with approvals bounded below at fixed budget. Successive scheduled contacts on a connected route can deliver every finite report. No common clock is needed.

For a fixed history $h$, the branch map factors as
$$
 M_h=\sqrt{p_h}\bigotimes_i K_{hi}.
$$
Here $p_h$ includes proposals and spectator probabilities. Every quiet turn factors by home. The payment rule changes classical prices. Later factors may depend on the complete earlier history. Independence of the different hands' records is unnecessary.

Replace each $K_{hi}$ by its largest singular term, obtaining a product $J_h$ of rank one. Write $E_{hi}=K_{hi}^\dagger K_{hi}$ and $D_{hi}$ for the positive part left after subtracting the leading squared singular term from $E_{hi}$. The discarded output is orthogonal to the retained one. Entrywise in the tensor product of the right singular bases,
$$
 (M_h-J_h)^\dagger(M_h-J_h)
 \le p_h\sum_i D_{hi}\otimes\bigotimes_{j\ne i}E_{hj}.
$$
The sum on the right can count a discarded component more than once. Also $D_{hi}\le s_1s_2 I$ for the two largest singular values of $K_{hi}$. Their product is the operator norm of its exterior square and hence at most the sum of the three areas from the three coordinate pairs.

**Why the local area bound still applies.** Fix $i$ and any unit vector of the other lower hands together. At a complete prefix, their squared norm supplies precisely the spectator weight multiplying the local area at $i$. Given that prefix the next proposal is independent. For a question touching $i$, the other answers have a complete measurement with probabilities summing to one. The local turn may depend on them but leaves area unchanged. For a missed question the summed area is unchanged. For an approved question the [weighted area argument](../TRIPLET_MEMORY.md#loss-of-distinguishability-at-one-question) applies at every price. On the specified nonaxial turns the two-plane estimate is the same at a fixed home as on a moving sign. Every retained history includes the required following ready mark. Truncating the stopped tree and taking increasing limits therefore bounds the weighted sum for each coordinate pair by $e^{-\lambda k}$. Since the spectator vector was arbitrary, this is a positive-operator bound even for a code entangled across homes. Summing gives
$$
 \sum_h (M_h-J_h)^\dagger(M_h-J_h)\le 3t e^{-\lambda k} I.
$$

## 2b · Observer comparison

For a purified input, retain the distinct records in orthogonal classical slots. Compare the joint output with the subnormalized output from the $J_h$. Half the trace norm of their difference is at most
$$
 \epsilon=\sqrt{3t e^{-\lambda k}}.
$$
Indeed for output vectors $u,v$ the trace norm of the difference of the outer products is at most $(\|u\|+\|v\|)\|u-v\|$. Sum and apply Cauchy–Schwarz. The sums of squared norms are one and at most one. Tracing out any reference cannot increase the error.

The retained rank-one instrument measures once and prepares an output for each record. It leaves only separable correlations with an external reference. For a deterministic decoder the Bell overlap on this subnormalized output is at most **half its trace**, by the squared overlap with a product vector. The actual Bell fidelity is at most $1/2+\epsilon$. To see this with the half trace norm convention, compare the centered Bell projector $|\Phi\rangle\langle\Phi|-I/2$, of operator norm $1/2$, on the two outputs after decoding. The decoder may be selected separately for every history.

At twenty lower homes, 108,546,444 turns **per home** suffice for the upper bound .51. This conservative estimate is a theorem far beyond the archived durations. It neither predicts when a given code fails nor excludes protection by an upper hand. A decoder using only records can retain learned classical facts indefinitely. A supplied quantum register, feedback during the run, unsettled signs and a different law require other arguments.

### Reproduce

The decompressed archive has SHA-256 `b89d25b04b099ca2d73c9f49f7ac8c7be696e582f51973947265503b6bf3f119`. The first command replays the original two preparations and the changed reset control. The second reconstructs both branch maps and checks each by replaying the complete native comparisons on a basis input and a superposition, comparing the final ray and the relative likelihood. The reset control is excluded from inversion.

~~~sh
python -m model.candidate_laws.duet.openwave.row_04.mobile --replay
python -m model.candidate_laws.duet.openwave.remote_time.recovery --replay
~~~
