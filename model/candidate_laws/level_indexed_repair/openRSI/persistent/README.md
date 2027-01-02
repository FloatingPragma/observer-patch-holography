# How accurately must observers keep a growing history?

**[PC-014213](https://openrsi.foundation/openrsi-physics/commons/p/PC-014213/) · 2a and 2b · 1 January 2027.** Each observer has a record of some of the questions in a history. Other observers may have recorded other questions. When can their chronological combination be used to assign probabilities to every coarse alternative?

We give a sharp growth criterion for **arbitrary finite outcome counts** with commuting persistent record measurements, including unsharp ones, **when the size of the last test is unrestricted**. If event $i$ has $d_i\ge2$ outcomes before the last test, set $N=\prod_i d_i$. With error budget $\epsilon$ per earlier question on its original family, the worst probability-sum discrepancy has order
$$
 \sqrt{N\epsilon}+N\epsilon .
$$
The constants are independent of the list of alphabet sizes. Thus a uniform guarantee of vanishing discrepancy is equivalent to $N\epsilon\to0$. This is a result for the specified chronological refinement. It does not settle the unrestricted problem for records that later interventions can disturb, or judge all alternative notions of a common refinement.

[Which of the earlier records must be the most accurate?](UNEQUAL.md) gives each record its own error and weight and covers a last test with few outcomes.

[Repeated unequal outcome counts](ALPHABETS.md) answer the first open question of that note. Limiting the number of answers at the last test can change the accuracy threshold by an unbounded factor. [Alternating families](FRAGMENTS.md) attain the new order with separate copies of the labels and errors that can be perfectly correlated.

[Denis Titov, PCR-5060](https://github.com/OpenRSI-Foundation/physics-commons/issues/5060) established the binary version with a binary terminal test in the lower example. We use his [first-error strategy and conditional padding](https://github.com/DTitovAI/physics-commons-research/blob/f94c58e162b78e5370866eb8f3c48b0e0281fb2f/pc-14213-persistent-records/proof.md). The change in the upper proof is to estimate the error **before replacing the current event**, so that even a very large current alphabet costs no extra factor. The lower construction uses a Fourier measurement with a growing terminal alphabet. We do not establish the nonbinary lower bound with only two terminal outcomes.

## What is compared?

Use a finite closed quantum experiment with unit input vector $\psi$, purifying a mixed preparation if necessary. Carry all projectors to one final description by the given unitary evolution. The projective events $P^1,\ldots,P^m$ and a last projective test $T$ occur in a specified order. Partition the events into families, each evaluated with all other families' events omitted. Agreement on order suffices for the indexing here. No duration is inferred.

For each early event $j$ use a record measurement with effects $R^j_b$ having the same labels. Require the effects of different measurements to commute, and every effect to commute with every **strictly later** event, including $T$. No commutation with the event being read is assumed. Within one measurement the effects need not commute. If $u_x$ denotes each unnormalized branch of its original family immediately before $j$, assume
$$
 \sum_{x,b}\langle P^j_b u_x,(I-R^j_b)P^j_b u_x\rangle\le\epsilon .
$$
This is a mean error. It follows from a whole-family decoder with that error by marginalization and summing over the later protected steps. The commutation assumptions still need checking for the selected readouts. Disjoint fragments ensure commutation between their readouts, while protection against subsequent interventions is an additional requirement.

In the merged chronological test let $w_h=P^m_{h_m}\cdots P^1_{h_1}\psi$ and $v_{hk}=T_k w_h$. For every subset $S$ of paths compare
$$
 D(S)=\left\|\sum_{(h,k)\in S}v_{hk}\right\|^2
       -\sum_{(h,k)\in S}\|v_{hk}\|^2 .
$$
The first term may exceed one for an inconsistent history family. The maximum absolute discrepancy is the quantity bounded here. Summing amplitudes over omitted complete tests recovers the chains of the original families. We also bound absolute complex overlaps of disjoint coarse events. There is no relative guarantee on rare conditional branches.

## Upper bound

**Unsharp records.** Introduce one private ancillary register per record, initially in a fixed pure state. On the system and the $j$th register the column isometry $V_j$ has entries $\sqrt{R^j_b}$. Extend the column by a unitary on the direct sum of an input slot and the outcome slots, using
$$
 U_j=\begin{pmatrix}0&V_j^\dagger\\ V_j&I-V_jV_j^\dagger\end{pmatrix}.
$$
It squares to the identity. Pull the output slot projections back by $U_j$, assigning the unused input slot to one outcome. Compression on the input slot gives the original effects. All entries belong to the algebra of that record's effects. The lifted projections still commute across records and with later events, which act trivially on the ancillary registers. Errors and branch overlaps are unchanged. Henceforth write $R$ for these projections.

**Cost of replacing a measurement.** On any vector $v$, with an alphabet of size $d$,
$$
 \sum_b\|(P_b-R_b)v\|^2
 \le d\sum_b\|(I-R_b)P_bv\|^2 .
$$
In the $b$th difference the two orthogonal pieces are $(I-R_b)P_bv$ and $-R_b\sum_{c\ne b}P_cv$. Bound the second squared norm by $d-1$ times the sum of its squared summands. Summing over $b$ proves the inequality. In a list of branches use the Euclidean direct-sum norm. Appending the outcomes of a complete measurement is an isometry.

Put $s_i=\sqrt{d_i\epsilon}$. Within an original family the difference between the actual prefix list and the one with events replaced by readouts costs at most the sum of the $s_i$ in that prefix. Indeed change the last measurement on the actual preceding list and use the isometry for the preceding error. For the merged prefix through $j$ the difference from its ideal record list is bounded by
$$
 B_j=\sum_{i\le j}(1+2(j-i))s_i .
$$
To see the induction step, propagate the preceding discrepancy through the next actual measurement. On the ideal preceding list commute the earlier readouts of other families through the current pair of actions and remove them by isometry. Insert the actual preceding list of the current family for both actions. This costs at most $2\sum_{i<j}s_i$ and the replacement itself costs $s_j$.

**The first mismatch.** Resolve the final branches into joint record sectors $r$. Let $p_j$ be the squared mass with first disagreement between history and record at $j$, summed over paths and sectors. Dropping the other comparisons only increases the mass. Commutation with later events removes them by completeness. Apply the contraction
$$
 v\longmapsto ((I-R_b^j)P_b^j v)_b
$$
to the actual merged prefix just **before** $j$. Passing to the ideal prefix costs at most $B_{j-1}$. Remove the other families' earlier readouts as above. Returning to the actual original prefix costs at most $\sum_{i<j}s_i$. The error of the contraction there is at most $\sqrt\epsilon$ by the measured premise. Therefore
$$
 \sqrt{p_j}\le\sqrt\epsilon+2\sum_{i<j}(j-i)s_i.
$$

Use the componentwise difference $\alpha=h-r$ modulo the respective alphabet sizes. Let $\mu_\alpha$ be the total squared mass with that difference, a probability distribution. At most $(d_j-1)\prod_{i>j}d_i$ differences first disagree at $j$. By Cauchy–Schwarz,
$$
 L=\sum_{\alpha\ne0}\sqrt{\mu_\alpha}
 \le\sum_j\sqrt{(d_j-1)\prod_{i>j}d_i}\sqrt{p_j}
 \le C\sqrt{N\epsilon},
$$
where one may take
$$
 C=\sum_{j\ge1}\left(2^{-(j-1)/2}+j(j-1)2^{-(j-2)/2}\right)<\infty .
$$
Every earlier $\sqrt{d_i}$ cancels against the corresponding factor in the prefix product. This is why no alphabet-size bound is needed.

At fixed difference the vectors in distinct sectors and terminal outcomes are orthogonal. More explicitly, a sector $r$ and a difference specify the entire early history, and within that sector distinct terminal projections remain orthogonal. The contribution of one difference to any selected sum has norm at most $\sqrt{\mu_\alpha}$. Only pairs of distinct differences contribute to the discrepancy or to the overlap between disjoint selections. Both absolute values are at most $2L+L^2$. At zero error the chronological refinement is exactly decoherent.

## Matching examples with redundant copies

Let $0<\epsilon\le1$, $e=\epsilon/100$. Label an orthonormal basis by the elements $h$ of the product of the cyclic groups of orders $d_i$. For each Fourier character $\chi_j$ nontrivial on the first coordinate add a separate orthogonal vector $g_j$. There are $M=N(1-1/d_1)\ge N/2$ such characters. Use
$$
 \psi=\sqrt{(1-e)/M}\sum_j g_j+\sqrt{e/N}\sum_h |h\rangle,\qquad
 z_j=N^{-1/2}\sum_h\overline{\chi_j(h)}|h\rangle.
$$
The early events read the successive coordinates, assigning zero to every $g_j$. Family A uses the odd coordinates. Family B uses the even coordinates and a terminal test with one-dimensional outcomes
$$
 t_{j,\pm}=(g_j\pm z_j)/\sqrt2
$$
and the complementary projector. These form a projective test by Fourier orthogonality.

A alone is exactly decoherent. Before B's final test the ordinary basis part of each B branch is uniform in the unmeasured first coordinate. It is orthogonal to every $z_j$. Only the all-zero B prefix has any $g_j$ component. Therefore the terminal projections preserve orthogonality of distinct B prefixes. For either family the constant-zero early record has whole-prefix error at most $e$. Copy the final test output perfectly into separate registers by an isometry controlled by its projections, extended to a unitary with initialized registers. This preserves inner products even on the family omitting that test.

In the chronological refinement the amplitude at $t_{j,\pm}$ on path $h$ is
$$
 a\,1_{h=0}\pm b\,\chi_j(h),\qquad
 a=\sqrt{(1-e)/(2M)},\qquad b=\sqrt e/(\sqrt2 N).
$$
Use a single coarse event. For each $j$ keep $h=0$ under both signs, then keep each remaining $h$ under the sign of $\operatorname{Re}\chi_j(h)$, breaking ties toward plus. Omit the complementary outcome. Let $Z_\pm$ be the sums of the characters over the two selected sets, and $S_j=\sum_h|\operatorname{Re}\chi_j(h)|-1$. The discrepancy contributed by $j$ is exactly
$$
 2ab S_j+b^2\big(|Z_+|^2+|Z_-|^2-N-1\big).
$$
Indeed $Z_++Z_-=1$ and $\operatorname{Re}(Z_+-Z_-)=S_j$. Since the sum of squared real parts is at least $N/2$ by character orthogonality, $S_j\ge N/2-1$ and $S_j\ge N/6$ (check $N=2$ directly). The bracket is at least
$$
 (1+S_j^2)/2-N-1\ \ge\ N^2/8-3N/2 .
$$
The total linear contribution is at least $\sqrt{(1-e)Me}/6$. For $N\ge32$ the bracket is at least $N^2/16$, so the quadratic contribution is at least $Ne/64$. For $N<32$ its negative part is at most $3e/4$, smaller than half the linear lower bound since $N\ge2$ and $e\le1/100$. In this range $N\epsilon\le\sqrt{32}\sqrt{N\epsilon}$. These estimates give the asserted order uniformly. Randomly partitioning the selected paths in two gives expected real cross overlap $D/4$, so the overlap conclusion also has matching examples.

**Protection and conditional accuracy.** The constant-zero registers can be copied arbitrarily often with perfectly correlated failures. For every original label to occur with conditional error at most $\epsilon$, take a second orthogonal block with the same total weight as the above experiment. In this block all events read predetermined complete labels, with the product distribution of two family laws. For each family give half its probability to the uniform law and half to its distribution of erroneous labels in the first block normalized to one (uniform when there is no error). Here an erroneous label means the true history for which the record failed. If label $x$ has error mass $d(x)$ in the first block its new block probability is at least $d(x)/(2e)$. Supply perfect copies in this block. The combined conditional error is at most $2e$ and the discrepancy halves. One may purify the classical mixture and leave the block flag untouched.

Store each copy in a separate fragment, including the terminal label for B. The early register operators commute with every later event. The number of disjoint copies can grow without bound, each containing one family label with size depending on the alphabets. Taking many copies makes each an arbitrarily small fraction of the environment. This is no claim for fixed absolute fragment size, local Hamiltonian generation or independent errors across fragments.

## What follows on level-indexed repair?

[The journal rule](../../SPEC.md) appends a new entry. It gives no legal operation that erases a past receipt. On [H's ordered prefixes](../../openwave/clock_response/paired/INTERVAL.md#did-h-lose-the-earlier-numbers) all 24 pairs still differ after a later command even when the last report sometimes agrees. Questions about those same written entries on the **same** histories have an exact common refinement by the complete words, with probabilities from the specified census. This classical observation does not supply the fragment decoders, projectors, unitary evolution or Born weights of the quantum theorem. A coherent laboratory experiment that need never leave an accessible shared outcome asks a different question from recovering a persistent record. See [the consensus argument](../../../../../paper/reality_as_consensus_protocol.tex#L1599-L1610).

Run `python3 -IBS check.py` for [independent finite checks](check.py) of the joint branches, original-family overlaps, coarse sums and an unsharp detector. The proof handles all finite alphabet lists. The numerical controls do not certify an experimental quantum history.
