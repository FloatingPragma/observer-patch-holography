# Which observers can use one qubit?

**2a and 2b · Same physical apparatus, two sets of comparisons.** On the [four-turn experiment](README.md), compare preparations by the probabilities of every allowed report. Each draw permits one command word and one detector setting. The operator knows what it asked. It gets no input label, intermediate book or repeat of the private draw. All weights below are laboratory choices.

For **six specified preparations and all their mixtures** the smallest exact positive matrix descriptions have these dimensions.

| Reports compared | Dimension | What distinguishes the preparations |
|---|---:|---|
| Final book and page, either question | 2 | Three correlations |
| Add one agreement bit to the adjacent question | 4 | The balanced X and Z preparations are perfectly distinguishable |

These are bounds on predictive descriptions with ordinary mixtures, one common measurement per question and word, and identical states for preparations that agree on every permitted comparison. The extra bit changes which comparisons are possible. Neither dimension is evidence that the law selects a Hilbert space of that size.

## One reader

On the bounded patch 3667 can decode the ordered signs of the selected pair. The same holds at 5535 and 3249 in the other two placements. Use $s_i=+1$ for bit 0, $-1$ for bit 1 in a source ticket. The [replay](calibrate.py) establishes for each ticket that after $k$ turns the reader gets $(s_k,s_{k+q})$, indices modulo four. Use $q=1$ for adjacent and $q=2$ for opposite. The receipt and page have exactly four possible values, the same decoder for all commands.

Consider the class of mixtures with fair individual signs and the following measured product means, writing $E_{ij}$ for the mean of $s_i s_j$.

$$
 E_{01}=x,\quad E_{12}=y,\quad E_{23}=-x,\quad E_{30}=-y,\qquad E_{02}=E_{13}=z .
$$

These are testable restrictions on preparations. A pair with mean product $r$ has probabilities $(1+r)/4$ for **each** equal orientation and $(1-r)/4$ for each unequal orientation. Thus $(x,y,z)$ classifies all the reader's comparisons. A turn sends it to $(y,-x,z)$. In particular the last two adjacent means have to reverse the first two, and the opposite question must keep the same probabilities.

**Exactly which triples occur?** For three signs, their three pair products have product $+1$. For any signs $a,b,c$ with $abc=+1$, one plus their signed sum with coefficients $a,b,c$ is either zero or four. Apply this to positions 012 and 123 on each ticket and take averages. The triples of means are $(x,y,z)$ and $(y,-x,z)$. Together they give every inequality $1\pm x\pm y\pm z\ge0$. Hence

$$
 |x|+|y|+|z|\le1 .
$$

The six vertices of this octahedron are attained. Each row uses four equally weighted tickets. Rotate the first row by one, two and three places to obtain $Y-, X-, Y+$.

| Preparation | Tickets | $(x,y,z)$ |
|---|---|---|
| X+ | 0001, 0010, 1101, 1110 | $(1,0,0)$ |
| Z+ | 0000, 1111, 0101, 1010 | $(0,0,1)$ |
| Z− | 0011, 1100, 0110, 1001 | $(0,0,-1)$ |

Mixing proves sufficiency. The two descriptions below give identical predictions throughout the octahedron, including the ten-ticket example $(3/5,1/5,1/5)$.

* Use $\rho=(I+xX+yY+zZ)/2$ for the Pauli matrices. It is positive by the bound. Apply $\exp(i\pi Z/4)$ per turn and measure X or Z for the agreement. Split each effect equally between the two orientations to predict the full report. Perfectly distinct X poles require dimension at least two.
* Give three classical signs $a,b,c$ weights $(1+ax+by+cz)/8$. These are also positive. Rotate by $(a,b,c)\mapsto(b,-a,c)$ and read $a$ or $c$ with the same fair orientation. Thus even an affine fit respecting every one-reader equivalence can be classical.

The orientation rule here summarizes the census. The simulator never uses a random orientation or a Born sampler.

**Why ten tickets?** Ten is minimal for four distinct adjacent mask-3 counts at fair marginals and fixed opposite probabilities. With $2m$ tickets write $S_i$ for the $m$ tickets with bit $i$ zero. Opposite intersections have a common size $h$. Adjacent intersections give the desired counts. If one reaches $m$, the two sets coincide and both neighbouring counts equal $h$. If one reaches zero, the sets are complements and both neighbours give $m-h$. Four distinct counts therefore have to fit strictly between zero and $m$.

## One extra bit

In a second acquisition, install the [extra path](extra.py) before the initial write. First verify that with the path idle the original payment tapes recur on every input, word and question. After an adjacent answer, grant one unit to outlet 3. This directs the fourth sign into outlet 2. On its second receipt, **651** compares its two signs. On Levels 4 and 5 use **1** and **2753**. Only their equality bit $B=s_{k+2}s_{k+3}$ is shared. Compare it with the agreement $A=s_ks_{k+1}$ decoded from the first reader's record on the same release. The original reader's word and page survive intact. The [Level 4](extra4.json.gz), [Level 5](extra5.json.gz) and [bounded 202](extra202.json.gz) tapes cover every ticket and word.

| Equal mixture | What 3667 alone records at either question | $AB=+1$ on the joint test |
|---|---|---:|
| X+ and X− | Every ordered pair twice in eight | 0/8 |
| Z+ and Z− | Every ordered pair twice in eight | 8/8 |

Indeed $AB$ is the product of all four signs, unchanged by any turn. All X and Y tickets have odd parity, all Z tickets even. **Keeping the old identification costs exactly 1/2 in worst total variation.** The two joint laws are disjoint, so any common prediction misses at least one by that much. Keeping the exact one-reader prediction and appending a fair independent bit always costs at most 1/2. This bound concerns disclosure of only the agreement bit.

**Refitting the six preparations.** Any exact matrix fit must put the X and Y preparations on a subspace orthogonal to both Z preparations. The effect for $AB=+1$ acts as zero on the former supports and identity on the latter. Within each subspace a perfectly distinguished pair (X± or Z±) needs at least two dimensions. Four suffice. Use the earlier qubit on the odd sector and a separate diagonal pair for Z on the even sector. On the odd sector the opposite answer is fair. On the even sector the adjacent answer is fair and turns do nothing. In either sector split the orientations fairly as before, and set $B=-A$ on odd and $B=A$ on even. The block weights and the weighted X, Y and Z means are measurable, so this representation also identifies every equivalent mixture of the six. A classical fit can likewise retain the sector.

## If individual tickets can be prepared

**Keeping just parity also loses information.** Compare the ten-ticket panel counted twice with a mixture of three panels of X+, one Y+ and one Z+. Even the number with positive parity agrees at 4 in 20. Every one-reader question agrees as well. Yet after four straight commands, 3667 reports 00 together with agreement at 651 twice in the first census and once in the second. The full joint distributions have total variation $4/20$ at every orientation.

Over arbitrary mixtures of the 16 tickets the wider report determines **every weight**. Adjacent and opposite questions give all single and pair moments. Multiplying either decoded sign by $B$ gives triple moments, and $AB$ gives parity. Rotate to get every subset. For any fixed sign string $t$ its weight is $\mathbb E[\prod_i(1+t_i s_i)]/16$. This inversion uses repeated preparations. Each draw reveals only the selected reports. For single tickets any two different strings admit a question with disjoint answers. Their supports must be mutually orthogonal, so dimension 16 is necessary and a diagonal model suffices.

The example isolates a premise for a physical calibration. Establish which comparisons survive actual delivery before identifying preparations. Here one additional report is a feasible operation on the same apparatus. The law has yet to select either the source mixtures or a restriction to one reader for a physical mode.
