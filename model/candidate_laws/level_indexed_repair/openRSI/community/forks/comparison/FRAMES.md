# Can 33 and 38 compare two local frames by contact areas?

**2a and 2b · OPH-15, OW-26 and OW-27 calibration.** Each observer counts marks on its own three contacts. At a matched completion, how many marks does 33 see when 38 reports a mark on the link to 37? The answer is too large for one proposed spatial reading. That reading identifies a single frequency with squared length, a mixed pair frequency with squared area after transport, and a triple with squared volume. **No rotation between the two local three-dimensional frames works.** Even averaging over changing rotations fails.

The failure remains on two schedules where all 31 contact probabilities are exactly the minors of one response matrix. [Keeping the original rates](#restoring-agreement-at-unchanged-rates) gives a particularly useful control. Changing when 37 replaces payments makes a complex phase in the contact representation disappear. The spatial obstruction survives.

[Two new acquisitions and exact checks](frames.py) · [Short run](frames.gz) · [Extended run](extended.gz) · [D2 records](calls.gz) · [Level-indexed repair v0.1](../../../../SPEC.md)

## Three readings

Continue the [same seventeen-worker opening](CALLS.md#local-decisions-and-the-comparison-at-33), Level 2 seed 1492 with 14 million at 58, after settlement. The laboratory grants one unit at 33. A specified collection at 1, 37 or 7 pays for a replacement there. Otherwise the trial ends. Only one surplus moves. A turn at 33 means three issues on its own book, in order 96, 38, 0. Trials and turns are different. Every completed trial counts once.

Use the last issue at each end of a link. Mark the contact when either end last paid the other. The two observers can compare the marks on five links, in this order,
$$
 33\to96,\quad33\to38,\quad33\to0,\quad38\to35,\quad38\to37 .
$$
The arrows set signs for [a separate path reading](#the-signed-comparison). The marks themselves are undirected. Each call from 33 into 38 begins on 38 with a receipt from 33. A call onward to 35 or 37 that returns has its next receipt from that child. If the next entry is instead a fresh receipt from 33, or the trial has closed without a return, the child did not pay back. Thus 38 can reconstruct these two marks locally. If a trial does not reach 38, its previous report stands. The laboratory supplies the cleared cuts. Directed payment ordinals match reports afterwards. No simultaneous slice, common rate or duration is used.

Let $N$ be the number of 33's three marks and $B$ the event that 38 sees the link to 37 marked. The three readings are
$$
 T=\mathbb E N,\qquad V=\Pr(N=3),\qquad H=\mathbb E[N\mid B].
$$
Here $H$ denotes a count, not the entropy used in [DIRECT](DIRECT.md). The same offers as D2 at 1 and 7 are used throughout. Only 37's rule changes.

| Schedule | $T$ | $V$ | $H$ | Least common absolute error allowing the three readings |
|---|---:|---:|---:|---:|
| D1, odd replacements | $2355028/1234343$ | $253317/1234343$ | $2991643/1621905$ | 0.05967756 |
| D2, original | $2449843/1292065$ | $1/5$ | $729935/401956$ | 0.05400127 |
| D47, same rates as D2 | $2449843/1292065$ | $1/5$ | $34372735/18931984$ | 0.05390749 |

The last column is rounded down within $10^{-8}$. It measures the discrepancy in these three dimensionless summaries, with no sampling noise attributed to the finite records.

## A constraint on any such spatial reading

At 33 let $u_i$ be three real spatial vectors in a fixed local frame, allowing also complex vectors for the mathematical test. Write $A$ for their Gram matrix. Test the following rule on one preparation.

* The $i$th mark has probability $\|u_i\|^2$ and $V=\det A$.
* The mark at 38 has probability $b=\Pr(B)>0$. Represent it at 33 by $w$ with $\|w\|^2=b$. The probability of both marks is the squared area $b\|u_i\|^2-|\langle u_i,w\rangle|^2$. A mixture may average these areas over any **common** distribution of transported directions for the three comparisons.

This allows a curved space with a chosen transport and even variable transport across paths. The local vectors at 33 are fixed for this test. It does not require all sites to lie in a flat chart. It presumes a definite relation between *cross-observer* coincidences and spatial areas.

If $\lambda$ is the least eigenvalue of $A$, then $T=\operatorname{tr}A$. In dimension three, $\sum u_i u_i^*$ has the same eigenvalues. The mixed pairs give
$$
 T-H=\frac1b\mathbb E\sum_i|\langle u_i,w\rangle|^2\ \ge\ \lambda .
$$
The other two eigenvalues have product at most $(T-\lambda)^2/4$. Since $x(T-x)^2$ increases up to $T/3$, in the observed regime $H>2T/3$ the prediction is
$$
                     V\le (T-H)H^2/4 .
$$
The three rows violate it. The gap cannot be removed by choosing arm signs, fitting a speed, or a change of length units common to this squared-volume rule.

For a common absolute tolerance $e\le0.06$ on $T,V,H$, the most favorable right side is at $T+e,H-e$, since $H-e>2(T+e)/3$ throughout. Thus the least error solves
$$
             V-e=(T-H+2e)(H-e)^2/4 .
$$
The right side increases in this interval. The replay brackets each root by rational bisection. For sharpness take a diagonal local Gram matrix with entries $T-H+2e,(H-e)/2,(H-e)/2$ and let $w$ lie along the first axis with the measured squared length $b$. First choose disjoint events for the first mark and $B$, whose probabilities sum to less than one in every case. Put $q=(H-e)/2$. When the first mark occurs choose the last two independently with probability $q$ each. Otherwise, including on $B$, give patterns $11,10,01,00$ probabilities $2q-1,1-q,1-q,0$. This keeps $N\ge1$, gives the specified singles, triple and mixed pairs and realizes the three adjusted summaries exactly. It need not reproduce the local pair minors, the full protocol or any untested frequency.

The smallest practical check here asks 38 for one bit and 33 for a count at the same cut. In particular, fitting three directions separately at each site and choosing a rotation afterwards cannot justify this calibration. Models using different joint observables, extra variables or changing local shapes remain possible.


## Restoring agreement at unchanged rates

At 37 count issues to the collector in order, starting at one after settlement. D1 replaces every odd one. D2 uses the [original rule](CALLS.md#local-decisions-and-the-comparison-at-33), 13 replacements per 40. D47 uses 94 successive blocks of 20. Replace the first seven issues of each of the first 47 blocks and the first six of each remaining block. Repeat. Thus D47 has exactly D2's 13 replacements per 40 issues **on average**. All these funding choices are supplied.

| Schedule | Issues recorded at 33 | Calls to 38 in its closed branch period | Turns at 38 in that period | Complete trials by recurrence | Contact probabilities matching work |
|---|---:|---:|---:|---:|---:|
| D1 | 4,071 | 1,357 | 658 | 7,406,058 | 31 of 31 |
| D2 | 2,109 | 703 | 329 | 3,876,195 | 7 of 31 |
| D47 | 99,126 | 33,041 | 15,463 | 182,181,165 | 31 of 31 |

D1's matching prediction and D47's restoration were made before their respective native continuations. The replay checks both receipt priorities and the original and reversed traversals. Every internal payment and funding decision is matched. Each of 33's three arms repeats from its checked doors, last reports and funding phase. The long cycles follow from this closure with adequate recording space. They were not simulated in full.

Here is the choice of schedule. In one turn of 38, it issues once to each of 35, 37 and 33. The active children make a call return or end in a loss. Each loss requires another call from 33 before the turn sequence can continue. So over a closed block the call count at 38 is the number of turns plus the numbers of losses at the two children. On 35 the verified word has 144 returns in 329 calls.

* On D1, 37 returns once every two calls. The two child periods are coprime. In 658 turns each pair of positions occurs exactly once.
* On D2, 37 returns 20 times in 47 calls. This period divides 329. In the 329 turns, the expected number of joint returns for independent positions would be $144\cdot20/47$, which is not integral.
* On D47, 37 starts at its first collector door. It makes two collector issues and one payment to 38 per turn. Each unrefunded issue ends a call. The twentieth collector issue in each block is unrefunded and restores the doors. Thus each of the first 47 blocks gives the same 23-bit word with ten returns. Each of the next 47 gives a repeated 24-bit word with ten returns. Both lengths are coprime to 47. In the resulting 2,209 bits **each residue modulo 47 has 20 returns**. Conditional on that residue, the remaining periods of 35 and 37 are 7 and 47, coprime. This gives independence, including any fixed relative shift. The two child words close in $329\cdot47$ turns of 38.

For all three schedules 96 and 0 return 48 in 123 and 39 in 81 respectively. The latter has 13 returns in each residue modulo three. The period in calls to 38 is coprime to both. To compute the joint frequencies, retain 38's last door and the last inward bits from its children after each call. Use the [turn residue count](CALLS.md#what-was-run-and-what-follows-exactly) at 33, reading any arm not yet called this turn at its previous position. Count a cut after the call that fails. This yields all 48 possible reports of the two central doors and four inward bits. The last bits of a period agree with the initial reports.

### The response used for the prediction

Order the six workers as $(33,96,38,0,35,37)$. For each outer worker $i$ use its measured return fraction $r_i$ on calls from its parent. These are $16/41,13/27,144/329$ and respectively $1/2$ or $20/47$ in order 96, 0, 35, 37. In the closed turn equations each centre has diagonal three. At an outer worker the turns are $r_i$ times the incoming calls from its parent. Eliminating its descendants therefore gives effective diagonal $1/r_i$. Put $-1$ on the five shared links in both directions and zero elsewhere to form $L$. With incidence columns $e_u-e_v$ in the listed orientations, put
$$
 K=D^T L^{-1}D .
$$
This is a prediction from the branch rates on the recorded law, with the [work interpretation](ADVANCE.md#which-reports-count) of the linear response. No extra six-site purchase is assumed.

Directly enumerate the two central doors and four choices of inward or outward at the tips. Disallow mutual last payments. Weight each remaining report by the product of $r_i$ for inward tips and $1-r_i$ for outward tips, then normalize. This is the rooted-tree count for $L$ after combining the outer exits to one root of weight $(1-r_i)/r_i$ at each tip. Expanding the determinant over the six outgoing choices kills directed cycles. Every surviving tree contributes its weight. Increasing the edge weights by $t_j$ changes the determinant by the factor $\det(I+\operatorname{diag}(t)K)$ by the determinant lemma. Comparing square-free coefficients gives the predicted probability that *all* links in each subset are marked, allowing additional marks.

All 48 normalized weights and all 31 probabilities match D1 and D47. Every D2 subset involving a new link fails, even though every subset at 33 passes. For example the five together give $66977/1292065$ on D2 against $3159424/60727055$ predicted. D47 gives the latter exactly.

**Why 47 is minimal.** Keep 96 and 0 unchanged, the same mean grants, and require return of all doors and the D2 phases outside 37. Integrality of turns at 35 forces $329m$ turns at 38 and hence $703m$ calls to 38 by balance. A common period of 33 must be a multiple of $\operatorname{lcm}(123,81,703)=2334663$ turns. The trial rate fixes $3876195$ trials per such base period. Multiplying the target five-contact probability by this number leaves reduced denominator 47. Thus exact agreement on a closed comparison requires at least 47 base periods. D47 attains the bound. This concerns whole cycles, not the measured prefix length.

## The signed comparison

For each report orient the chosen last edges towards the exterior root. For every link $u\to v$ trace both endpoints to the root and subtract their signed traversals. Put this result in the column for that link. A diagonal entry is its mark. No identification of the exterior with a spatial observer is needed. The [path formula](../../loop/PATHS.md#path-counts-including-mixed-minors) predicts mean $K$ on the weighted trees. The direct count gives that matrix on D1 and D47. On D2 only the two-by-two block for the two new links fails. The difference between its off-diagonal entries in order 35 then 37 is $2356/1292065$. A symmetric response misses the order of these signed comparisons.

For the matching cases let $A$ and $C$ be the two three-link blocks of $K$ and $Z$ the cross block, with the shared edge oriented the same way in both. Any map between orthonormal frames representing these signed inner products has, up to orthogonal factors, matrix $A^{-1/2} Z C^{-1/2}$. The shared vector supplies singular value one and $\det Z=0$. The remaining squared singular value is
$$
 q=\operatorname{tr}(A^{-1}Z C^{-1}Z^T)-1
   =1-\frac{K_{22}\det K}{\det A\det C},
$$
where 2 denotes the shared edge in one-based indexing. The determinant equality follows by projecting the other four vectors off the shared one and taking the Schur complement, or by direct substitution in the replay. We obtain $20150886263/137819393703$ at D1 and $123464497183/775047515967$ at D47. The transverse singular values are therefore $\sqrt q$ and zero. Even a real average of proper rotations fixing a common directed axis has equal transverse singular values, since its transverse block is a linear combination of the identity and the quarter turn. The signed response loses one transverse direction completely.

## What can still represent the unsigned reports?

D2's contact probabilities alone admit a complex Hermitian matrix of principal minors, though no real Gram matrix. This test ignores the additional signed readings. For links $i,j,k$ write $p$ for the corresponding inclusion probabilities and put
$$
 d_{ij}=p_i p_j-p_{ij},\qquad
 h_{ijk}=p_{ijk}-p_i p_j p_k+p_i d_{jk}+p_j d_{ik}+p_k d_{ij}.
$$
For a Hermitian representation these are $|K_{ij}|^2$ and twice the real part of $K_{ij}K_{jk}K_{ki}$. The invariant squared sine of the phase on links $2,4,5$ is
$$
 1-\frac{h_{245}^2}{4d_{24}d_{25}d_{45}}
 =\frac{6835093522143741175}{309974693522277368816}
$$
on D2. It is zero on D47, with the same work matrix. A real symmetric Gram matrix would require zero.

For sufficiency fix the first three entries as the measured local work block. Choose phases and divide the last two vectors by $\sqrt{d_{2j}}$ so each has inner product one with the shared vector. Their other inner products with the first three are real and fixed by the triples through link 2. The replay checks the squared moduli. The remaining entry $45$ has real part $h_{245}/(2d_{24}d_{25})$ and modulus squared $d_{45}/(d_{24}d_{25})$. For any principal minor containing both last indices the imaginary part subtracts its square times the minor with both removed. The linear terms cancel by conjugation. Undo the scaling and check all 31 minors exactly. They are positive. Inclusion-exclusion gives nonnegative principal minors of the complementary matrix, so the kernel also lies below identity.

This phase describes the pooled frequencies of a classical sequence of repairs. It supplies neither a phase-sensitive quantum experiment nor a gravitational response. These comparisons leave open which observables, if any, give spatial area across observers. [One change of optical frame](COLOURS.md) and [a repeated report instrument](MEMORY.md) impose different operational demands.

Run `python3 -IBS frames.py` here. In the model environment `python3 -IB frames.py --acquire` repeats D1 and D47 natively, comparing every uncompressed byte. D2 is checked against the earlier archive.
