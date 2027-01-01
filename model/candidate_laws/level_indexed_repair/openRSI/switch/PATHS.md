# One payment distinguishes the two paths on every return

**2a and 2b · two bounded Level 202 placements.** In the [two-path test](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/sign/coherence/README.md), W, P and Z record a squared circulation of 10 and then 2. A further 10 occurs in 32 of 384 paired windows. On those returns, one bit from N identifies the intervening path exactly. Ask **did Z make the first incoming payment of the second interval?**

If the two paths are encoded as orthogonal inputs to a common quantum instrument that includes this bit, **the return probability is 1/12 for every state on those two inputs**. Changing a relative phase cannot change that return rate. This conclusion needs no assumption of a lossless continuation. It is a prediction for a fixed apparatus. The archive contains no preparation with a scanned coherent phase.

## The comparison

Use the [same two tours](FORECAST.md). W (32670721), P (33363969) and Z (33358343) recover three consecutive addresses $s,x,y$ by their [own circulation measurements](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/README.md). N (33358336) uses its commissioning credit and counts sets of fourteen receipts. Use the **second** interval of each two-command window. Read its first incoming door. The matching is by enrollment order. No clock synchronization is used.

Square 10 has address $b=(1,0)$. Square 2 has two addresses $i=(0,1)$ and $j=(2,1)$. Select $s=b$ and $x$ in this pair. The [replay](paths.py) gives these counts per placement.

| Drive | Middle | Windows | Return to b, first payer Z | Return to b, first payer W | Return to b, first payer P |
|---|---|---:|---:|---:|---:|
| Paired | i | 192 | 16 | 0 | 0 |
| Paired | j | 192 | 0 | 16 | 0 |
| Independent | i | 16 | 1 | 0 | 0 |
| Independent | j | 16 | 0 | 1 | 0 |

The return split persists if the restriction on $s$ is dropped. There is a separate marker in the selected windows. The very first entry after N's middle receipt is an issue on outgoing slot 0 for i and slot 1 for j. An issue can finish the preceding command. The incoming-door test discards every issue, including that possible tail.

## What the extra bit changes

Represent the two calibrated middle inputs by unit basis vectors $i,j$. Assume one joint measurement of the payer bit and terminal address on this input space. It may use extra channels and process the early result before the final measurement. Everything that distinguishes preparations must pass through the stipulated input, with the apparatus and its auxiliaries fixed. The effect of an outcome is its positive probability operator on the input.

On the paired tour, in the order $i,j$, the diagonal entries of the two return effects $F_Z$ and $F_{\rm other}$ are $(1/12,0)$ and $(0,1/12)$. Positivity gives $|F_{ij}|^2\le F_{ii}F_{jj}$. Thus both off-diagonals vanish and
$$
 F_b=F_Z+F_{\rm other}=I_2/12.
$$
The control gives $I_2/16$. This is a conditional prediction even for inputs never prepared in the census. A return measurement alone cannot tell a coherent input from a mixture on this span. It does not establish the coherence of the preparation.

There is a useful sensitivity test. Suppose both paths still have the same return probability $r$ and each has a wrong-payer fraction at most $\eta\le1/2$ among returns, using Z versus other. For the two actual error fractions $a,c$ positivity bounds the off-diagonal of the combined effect by
$$
 r(\sqrt{(1-a)c}+\sqrt{a(1-c)})\le 2r\sqrt{\eta(1-\eta)} .
$$
Substitute $a=\sin^2\alpha,c=\sin^2\gamma$ to see the upper bound. This bounds the absolute change from r in any phase scan, since $2|\rho_{ij}|\le1$. With at most one wrong bit in each group of sixteen, a coherent input would give an expected count between $32-4\sqrt{15}$ and $32+4\sqrt{15}$ per 384. This is a tolerance calculation, without a sampling claim.

**Why the lossless test differs.** With just nine wave amplitudes, unitary propagation and one sharp output per address, the input effect for b has rank one. Its compression to two paths cannot equal $I_2/12$. The [two wave fits](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/sign/coherence/README.md) predict 64 returns in 384 for a particular coherent input when the middle paths remain unresolved. They fit the endpoint frequencies after resolving the paths. They cannot also represent the enlarged joint measurement by a single such unitary from the two-path input. A prior path measurement followed by a wave propagator is compatible with the bit. Merely hiding a recorded bit in analysis leaves the joint probabilities intact.

## All nine inputs

Now group *all* second intervals by $x$, separately for each drive. This defines nine preparations with 2,304 paired or 256 independent windows each. Use one fixed quantum measurement of N's local prefix $w$ and the terminal address $y$ from the other books. Write $F_{wy}$ for its joint effects and $E_y=\sum_w F_{wy}$. Start with arbitrary mixed input preparations $\rho_x$. The same measurement must account for the whole table. A detector additionally told $x$ or the previous command outside that input need not obey the bound.

**First payer only.** For every fixed y and each of the three payers there exists a starting address x for which y occurs and that payer is the only possible one on y. These three preparations force $\operatorname{rank} E_y\ge3$.

**Through the first receipt, including issues.** Each y has seven starting addresses with an exclusive word, meaning the word and y occur from that x alone. Delete those seven addresses. Each remaining address now has an exclusive word among those left. Thus **each terminal effect has rank at least nine**. The [reader](paths.py) also verifies nine successive eliminations using just the first issue slot and the number of issues before the first receipt grouped as 1–2, 3, 4, or at least 5. No incoming door is needed for that version.

For the proof, pick one word per eliminated preparation in order. Zero probability on any remaining preparation means that the word effect annihilates its support. Positive probability on the selected preparation supplies a vector in its support seen by this effect. The selected vectors are linearly independent modulo the kernel of $E_y$. In a proposed relation apply the first word effect, which kills the kernel and every later vector. This removes the first coefficient. Repeat for the others. The same argument proves the three-payer bound.

A diagonal measurement of the tabulated probabilities on nine mutually orthogonal inputs attains the nine-dimensional bound. A projective realization of the nine terminal effects on a larger space requires at least 81 dimensions because their ranges there must be orthogonal and compression cannot increase rank. This counts the space needed to retain the outcomes in that representation. The nine-dimensional model with general effects suffices. No lower bound on the rank of the **last detector** follows if a separate earlier instrument is allowed to store the record and prepare its input.

### How short can the local word be?

Among fixed-length prefixes of N's entries, counting both issues and receipts, **four entries suffice and three do not** to force rank nine at every y. This comparison uses the exact counts. Four entries need not contain the first receipt.

Number inputs by $3A+B$. Apply the same elimination to the first four entries. Six terminal tables finish immediately or after successive removals. At $(0,0),(1,0),(2,2)$ five inputs are removed. The remaining words are supported on the four edges of a cycle. The cycles in order are $(4,8,6,5)$, $(0,1,7,6)$ and $(1,2,4,3)$.

Restrict to the support of $E_y$ by projecting the input supports into it. The first five eliminations contribute five independent dimensions beyond the span of the remaining four supports. If this last span had dimension at most three, each remaining input would have rank one there. Indeed the two word effects on edges missing that input both annihilate its support and together have range of dimension at least two. Their nonzero response sets differ, so they cannot both be supported on the same line.

Write the projected preparations as $v_a v_a^*$, keeping their weights. A dependence $\sum_a c_a v_a=0$ forces $|c_a|^2 p_e(a)=|c_b|^2 p_e(b)$ on every edge $e=(a,b)$ by applying the square root of its word effect. Here $p_e(a)$ is the measured joint probability of the word and y on input a. All four coefficients would be nonzero by connectivity. Thus the products of the counts around the two orientations must agree, since the denominators cancel. For the paired terminal $(0,0)$ they are $44\cdot172\cdot16\cdot160$ and $20\cdot32\cdot32\cdot148$. The [reader](paths.py) verifies inequality on all three cycles in both drives.

For the first three entries at $(0,0)$, inputs 3 through 8 use only five words, 012, 120, 123, 201, 205 in the local code. One classical realization of that terminal block assigns a distinct coordinate to each of inputs 0 through 2 and a distinct coordinate to each of the five words for the other inputs. In the first three coordinates sample the measured conditional word distribution. In the other five, prepare the coordinate with the measured word probability and read it deterministically. Weight the block by the measured terminal probability at each input. Put the remaining terminals in separate blocks to complete a normalized model. The effect of $(0,0)$ has rank eight. Shorter records are coarsenings of these three entries.

## A second receipt gives a test for an extra preparation

With full words through the second receipt, all 81 ordered pairs $(x,y)$ have a directly exclusive word. Among the 234 distinct outcomes $(w,y)$, 198 occur from one input, 24 from two and 12 from three. There are 14,780 exclusive windows on the paired drive and 1,644 in the independent control.

Let $q_{xy}$ be the probability at x of all words exclusive to x with terminal y. These masses constrain a future experiment using a **tenth preparation on the same nine-dimensional apparatus**. The minimal dimension forces each $\rho_x$ to be pure. Indeed, for one fixed y choose a vector in the range of each exclusive effect that sees its own preparation. These nine vectors annihilate the other eight supports and are independent. Each preparation lies in the one-dimensional complement of the other eight vectors. Denote the resulting independent unit inputs by $\psi_x$.

For any new unit input $\psi=\sum_x c_x\psi_x$ the exclusive outcomes alone contribute $\sum_x q_{xy}|c_x|^2$ to the probability of y. For each outcome $o=(w,y)$ at most three vectors $F_o^{1/2}\psi_x$ are nonzero. Cauchy–Schwarz and completeness give
$$
 1=\sum_o\|F_o^{1/2}\psi\|^2\le 3\sum_x |c_x|^2.
$$
Thus every terminal probability on any further input, including a mixture, is at least $\min_x q_{xy}/3$. The universal floors from the replay are **1/1728 paired** and **1/384 independent**. A reliably lower probability would exclude this minimal common description. A larger space or a changed apparatus could admit a dark output.

## How much interference could the other outputs retain?

Use the preparations pooled over all $s$ and the joint measurement through receipt two. Assume an orthonormal encoding of the nine x for this comparison. Twenty-one of the 36 input pairs have disjoint joint outcome supports. For these, positivity kills every off-diagonal between the two inputs at every terminal. The remaining 15 pairs overlap at four terminals each.

For $i,j$ the only shared word is 1201423. The counts from the two inputs are as follows.

| Terminal | Paired, out of 2,304 per input | Independent, out of 256 per input |
|---|---|---|
| $(0,1)$ | 84, 6 | 10, 3 |
| $(2,0)$ | 56, 12 | 5, 3 |
| $(2,1)$ | 14, 42 | 5, 3 |
| $(2,2)$ | 56, 12 | 5, 3 |

For an equal coherent superposition the total variation distance of the terminal distribution from the equal mixture is at most
$$
 (\sqrt{504}+\sqrt{672})/2304\quad\text{paired},\qquad
 2\sqrt{15}/256\quad\text{independent}.
$$
These bounds are sharp over joint measurements on the specified orthogonal code. Each change is bounded by the geometric mean of the two probabilities in its row. Positive and negative changes must balance, so maximize the smaller of the two sums of these bounds over partitions of the four rows. A single row gives less than a pair. For two against two the optimal split groups a smallest term with a largest one. Set the off-diagonals for the shared word to real values saturating the smaller sum and distribute the opposite change over the other two rows within their bounds. Keep every other entry diagonal with the measured probabilities. The effects are positive and sum to identity, and the equal positive superposition realizes the bound.

This freedom concerns a model fitted to the pooled preparations. Keeping the earlier selection $s=b$ as a separate preparation retains the first issue distinguishing i and j at every terminal. With that marker and a fixed instrument on those two paths the corresponding bound is zero. Treating different preparations as the same apparatus without checking the marker would lose this distinction.

## Sensitivity of the rank test

Keep the exclusive-word groups fixed. Allow each preparation's joint distribution to differ by at most $\epsilon$ in total variation. At fixed y retain just the nine groups and condition on landing in their union. The conditional correct-label probability for x is at least $\max(0,1-\epsilon/q_{xy})$. The correct group has mass at least $q_{xy}-\epsilon$ and the other groups together at most $\epsilon$.

If G is the sum of these group effects, conjugate each group effect by $G^{-1/2}$ on its support and normalize the corresponding filtered inputs $G^{1/2}\rho_x G^{1/2}$. This yields an ordinary nine-answer measurement. Each correct probability is at most the trace of its effect, so their sum is at most $\operatorname{rank} G\le\operatorname{rank} E_y$. Consequently rank nine or higher is still required at every y for
$$
 \epsilon < \min_y\left(\sum_x 1/q_{xy}\right)^{-1}.
$$
The [exact thresholds](paths.py) are $2275/1825436$ paired and $79365/27281768$ independent. The extra-preparation floors above used the exact zeros.

Run `python3 -IBS paths.py` here. All counts concern the supplied enrollment and the fixed matching of the four books. This analysis uses quantum measurement rules to test a proposed calibration. The origin of those rules and of unscheduled outcome weights remains open.
