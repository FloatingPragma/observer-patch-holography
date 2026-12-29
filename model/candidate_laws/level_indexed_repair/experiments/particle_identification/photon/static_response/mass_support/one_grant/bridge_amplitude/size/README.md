# The single-bond discrepancy depends on the size of the enrolled loop

**Doubling the perimeter from six to twelve stations on the same Level 202 sphere changes the earliest-hit products from 64 versus 63 to 10,803,704 versus 10,803,705.** The two sources, the two output dealers, their catchers and both paid clocks are the same physical stations. A change of local door orientation reverses the sign. Each difference has magnitude one over the complete recurrent opening menu. Expressed in products of per-launch probabilities, it falls from $1/320^2$ to $1/103680^2$. The difference survives exactly while becoming much harder to resolve by sampling. [Six-station measurement](../README.md) · [Twelve-station bilateral books](level202.json.gz)

### 2a, 2b · Same instruments, longer loop

The twelve surveyed sites have two and only two ring neighbours apiece. Their remaining physical door ends at a held exterior observer. Some of these exterior observers are shared. The two science outlets each have a unique ring payer. Start all working ring sites occupied, leave station 11 (32670726) vacant and hold it. Launch once at 0 (32670721) or 1 (33358336). To reach the science outlets of 2 (33363969) or 3 (33360896), the grant must cross the bond 1→2. The catchers 33363974 and 33360903 receive a first mark from motor stations 33363971 and 33360898 before either separate launch and receive four further marks. Direct one-contact trials set their graduation. Blanks register only motor payments. [Native acquisition and complete mounting](acquire.py)

A first possible hit from source $s$ to the outlet of $d$ must pay $s\to s+1\to\cdots\to d$ and then the outlet, taking $d-s+1$ payments. A reversal costs at least two additional payments; a transfer to any held exterior stops the flight. All openings consequently give the same yes/no answer to this earliest-bin question if their first four ready doors agree. Run all 81 such configurations with each source and two different settings of the eight other hands, on collars four and six. Every forecast follows the actual tickets at both ends and the catcher’s own dated receipt. These 324 single-source exposures per collar and their direct and blank controls resolve the local question for every completion. Weighting the observed answers by the exact number of recurrent completions gives the table. The full 103,680-opening figure is a deduction from these measurements.

| Opening menu | 0 → outlet of 2, interval 3 | 1 → outlet of 2, interval 2 | 0 → outlet of 3, interval 4 | 1 → outlet of 3, interval 3 |
| --- | ---: | ---: | ---: | ---: |
| Six sites, 320 recurrent openings | 8 | 21 | 3 | 8 |
| Twelve sites, 103,680 recurrent openings | 4,181 | 6,765 | 1,597 | 2,584 |
| Twelve sites, all $3^{12}$ independent openings | 19,683 | 59,049 | 6,561 | 19,683 |

### Why the six-site answer is one

Call the **last-used** door at each ring site $L,R$ or $E$ according as it points left, right or to a held exterior. In the original recurrent enrollment, following any chain of these arrows reaches the exterior. On a simple ring the only forbidden loops are an adjacent $R,L$ and the two constant words of all $L$ or all $R$. An equivalent graph count uses directed trees rooted at the exterior with every outlet wired to a common sink.

First suppose the four local native door cycles are $L,R,E$ in that order, as on the six-station ring. An earliest path of $d-s$ ring moves has forced last arrows $L^{d-s}R$. The remaining $m=n-(d-s)-1$ letters must interpolate between the final $R$ and the initial $L$. Starting after the forced $R$, count partial words by whether they end in a non-$R$ or an $R$. Appending a letter acts on that column by
$$
T=\begin{pmatrix}2&1\\1&1\end{pmatrix}.
$$
Only words ending in non-$R$ can precede the fixed $L$. Their counts $f_m$ start at 0 and 1 and obey $f_{m+2}=3f_{m+1}-f_m$. Thus the four entries are $f_{n-3},f_{n-2},f_{n-4},f_{n-3}$. The recurrence gives $f_j^2-f_{j-1}f_{j+1}=1$ at every $j\ge1$. At $n=6$, $8^2-3\cdot21=1$. On independent doors there is no completion constraint. Each prescribed door costs a factor of three, and the two products always agree.

### Which part survives on a differently shaped physical ring?

On the twelve-site circuit the actual cyclic order at site 0 is $L,E,R$, while 1, 2 and 3 retain $L,R,E$. The source can therefore pay its required right neighbour when its last arrow was $E$. Both possible final letter types in the free segment may precede this $E$. At a destination with the reversed orientation, the last arrow before an outward payment would instead be $L$.

More generally let $v_s$ be the row $(1,0)$ for a source of the original hand and $(1,1)$ for a reversed hand. Let $e_d$ be the column $(0,1)^T$ for a destination of the original hand and $(1,0)^T$ for a reversed hand. The number of completions is
$$
v_s T^{n-1-d+s}e_d.
$$
All intermediate forward-ready sites have non-$R$ last arrows, so their internal constraints hold in either orientation. The transposed two-by-two count matrix factors as
$$
\begin{pmatrix}v_0\\ v_1 T\end{pmatrix}
T^{n-4}
\begin{pmatrix} T e_2 & e_3 \end{pmatrix}.
$$
The middle determinant is one. Each outer determinant lies in $\{-1,1,2\}$, giving a nonzero integer discrepancy in $\{-2,-1,1,2,4\}$ for every $n\ge6$ under these geometric and opening assumptions. Direct positive weights over *all* independent doors give zero discrepancy even if the hand changes. [Exact transfer count and receipt reader](read.py)

The total number of recurrent openings is $N_n=\mathrm{tr}(T^n)-2$. To see the trace count, use three letter states and allow every transition except $R\to L$. Its transition matrix has identical rows for $L$ and $E$, hence its nonzero eigenvalues are those of the two-state count above. The trace counts labelled cyclic words, and subtracting two removes the constant interior loops. For $\lambda=(3+\sqrt5)/2$, this gives $N_n=\lambda^n+\lambda^{-n}-2$. At fixed local handedness the raw determinant stays constant; its per-launch probability-product discrepancy therefore decreases as $\lambda^{-2n}$.

The direct square-law test presumes one common scalar transfer across the enrolled openings, as in the [original bridge analysis](../README.md). The directed-tree counts already explain why the recurrent choice violates that prediction at either aperture. Both perimeter measurements concern the same Level 202 mounting. Complete Level 1 reproduced the six-site measurement. Increasing a guide perimeter at fixed source separation is a different comparison from increasing the ambient sphere level or establishing photon polarizations.

Run `python3 -IBS read.py` for the bilaterally checked prefixes, the completion count and all local hand orientations. Run `python3 -IB acquire.py` with the simulator dependencies to reacquire both collars.
