# What can a shared random choice buy at entry 30?

**2a · bounded Level 202 · q97 · seed 1477.** Observer 170 wants to predict the longest payment path between its third and eighth receipts from 135. The answer is encoded as 0 for 26 handoffs and 1 for 24. On the [memory test](MEMORY.md), with a shared random choice, the best success probability on the worst input is **4/5 with one classical bit** and **about 0.8548883363 with one qubit**.

## The comparison

Use the signed entries after the purchase. Let $u,v,x$ be the tests for receiving from 135 at entry 16, paying 215 at 20 and receiving from 215 at 29. At the cut after entry 30 the encoder knows only $(u,v,x)$. The decoder later gets the message and $y$, the test for receiving from 135 at 31. It must answer just the requested column.

| Label | $(u,v,x)$ | $y=0$ | $y=1$ |
|---|---|---:|---:|
| A | 010 | 0 | 0 |
| B | 011 | 0 | 1 |
| C | 111 | 1 | 1 |

The [replay](shared.py) checks one signed history per cell using ordinary triples on A and eight-buyer purchases with an extra grant at 77. It recomputes the path lengths at 170 and at the corresponding stops at 131. Any additional triples with the same response labels can reuse their codes. Neither the encoder nor the decoder gets the preparation name, a separate mark or the rest of the book.

The encoder and decoder may share classical randomness independent of the triple and the question. Each input is fixed before averaging over the randomness. There is no shared entanglement. These are capacity comparisons for a supplied memory and readout. The six records supply the retrieval problem. They do not establish a qubit instrument or turn a handoff into physical time.

## One shared random choice and a classical bit

For an upper bound weight the cells in table order by $(1,2,2,2,2,1)/10$. Fix the random choices. Two labels must send the same bit. If these are A and B or B and C, the differing column costs at least $2/10$. If A and C coincide the decoder loses at least $1/10$ on each column. Averaging preserves this error bound, so some input has success at most $4/5$.

To attain the bound choose uniformly among these five lists of decoded answer pairs for A, B and C. Each list uses two different pairs, so one bit specifies the pair once the choice is known.

| A | B | C |
|---|---|---|
| 00 | 00 | 11 |
| 01 | 01 | 11 |
| 00 | 01 | 01 |
| 00 | 11 | 11 |
| 10 | 01 | 10 |

Each cell is wrong exactly once. The last list matters. Because only one answer is requested, the decoder may use 10 even though no row has that label.

## One shared random choice and a qubit

Use bias $2\Pr(\text{correct})-1$, with answer 0 represented by sign $+1$ and answer 1 by $-1$. Let $t$ be the unique root in $(2/3,7/10)$ of

$$8t^3-12t^2+3=0.$$

The cubic decreases there and changes sign. Put $k=4t^2-1$ and $K=1+3k$. Weight the table by

$$
\frac{1}{2K}\begin{pmatrix}k&1\\2k&2k\\1&k\end{pmatrix}.
$$

Fix the classical randomness. Each binary qubit measurement is a mixture of projective measurements, including constant answers. To see this, diagonalize its effect for answer 0. Independently include each eigenvector in a projector with probability equal to its eigenvalue. The average projector is the original effect. It suffices to bound the weighted bias for every pair of projective measurements.

If either answer is constant, the error on that column alone is at least $1/(2K)$ because $3k>1$. Otherwise the two measurements have unit Bloch axes $r,s$. A state with Bloch vector $w$ has expected signs $w\cdot r$ and $w\cdot s$, with $\|w\|\le1$. For each row the best vector points along the signed weighted sum of the two axes. With $z=\|r-s\|/2$ the resulting weighted bias is

$$
\frac{\sqrt{(1+k)^2-4kz^2}+2kz}{K}
\ \le\ \frac{(1+k)^{3/2}}{K}
=\frac{8t^3}{K}=\frac{3k}{K}.
$$

The inequality is Cauchy–Schwarz on the vector with components $\sqrt{(1+k)^2-4kz^2},2\sqrt{k}z$ and the vector $(1,\sqrt{k})$. Equality holds at $z=t$. Thus even a shared mixture has some cell with bias at most $3k/K$.

**Attainment.** Choose axes with $r\cdot s=1-2t^2$. Use the following Bloch vectors for A, B and C, respectively.

$$
 \frac{kr+s}{2t},\qquad \frac{r-s}{2t},\qquad -\frac{r+ks}{2t}.
$$

All have unit norm. Their biases are $t$ except on A’s second question and C’s first, where the bias is $J=3t-4t^3>t$. A second strategy selects a coordinate uniformly in advance and sends its answer in an orthogonal two-state code. When asked for the other coordinate the decoder guesses 0 for the first and 1 for the second. This gives bias zero on those two exceptional cells and one elsewhere.

Choose the first strategy with probability $p=1/(1+J-t)$ and the second otherwise. The six biases coincide at $pJ$. The cubic gives $J=3k(1-t)$ and hence $pJ=3k/K$. The exact success probability is therefore

$$1-\frac{1}{2K}.$$

Run `python3 -IBS shared.py` here. The checker enumerates all 128 deterministic classical codes, checks the two mixtures’ ingredients and verifies the polynomial identities by exact interpolation. Rational bisection encloses the optimal qubit probability strictly between 0.854888336301021 and 0.854888336301022.
