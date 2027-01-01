# How much memory does the phase comparison need?

**2a · [The one-unit test](SINGLE.md).** In the aligned opening, reading after every second payment to C gives agreement counts **8, 4, 0, 4, 8**. One qubit can represent those frequencies by quarter turns. Resolve each individual payment and the counts become **8, 2, 4, 6, 0, 6, 4, 2, 8**. A single qubit can no longer represent them, even if each requested measurement is chosen separately.

## Which reports are allowed?

Prepare a lead $j$ modulo eight, choose $k=0,\ldots,7$ near payments on C and ask for the binary agreement frequency at the end. Equivalently give equal weight to the eight sampled windows. The table of probabilities is $T_{jk}=M(j+k)/8$. This question hides the sample index, earlier outcomes, individual branch histories and credit numbers. It asks for one final distribution per choice. The observed extra step at eight repeats the initial distribution.

All preparation information must pass through the proposed memory. Allow arbitrary positive trace-one matrices and binary effects. Preparation mixing is affine. A stronger requirement identifies any two mixtures with identical rows of predictions across **all** these choices. This is a restriction on the information retained in the description. It would need to be reconsidered if more reports were available.

| Memory rule | Exact minimum |
|---|---:|
| Quantum, may keep distinctions invisible on this menu | 3 dimensions |
| Quantum, equal predictions for mixtures require equal states | 4 dimensions |
| Classical, equal predictions for mixtures require equal distributions | 8 labels |

Every construction below also works with one repeated transformation and a fixed detector. Every lower bound allows a separate detector for each $k$.

## Why the qubit fails

A memory of dimension $q$ gives $T_{jk}=\mathrm{tr}(\rho_j E_k)$, hence real rank at most $q^2$. The [integer replay](check_single.py) gives determinant **1024** on the first five rows and columns of $8T$. This already excludes $q=2$.

There is a finite error bound too. Set $\theta=\pi/4$ and $a=(1-1/\sqrt{2})/2$. Direct substitution gives

$$
2T_{jk}-1=a\cos((j+k)\theta)+(1-a)\cos(3(j+k)\theta).
$$

On eight points the constant, cosine and sine vectors at frequencies one and three are orthogonal. The nonzero singular values of $T$ are $4,2(1-a),2(1-a),2a,2a$. Any rank-four prediction vanishes on some unit vector in the five-dimensional row space. On that vector the error has norm at least $2a$. The error matrix has Frobenius norm at most eight times its largest entry in absolute value. Thus **at least one probability misses by $a/4$, about 3.66 percentage points**, or more. The bound is for the exact finite table.

## Three or four quantum dimensions

With hidden memory, take $b=\sqrt a\,|1\rangle+\sqrt{1-a}\,|2\rangle$ and start in $(|0\rangle+b)/\sqrt2$. One payment acts by the diagonal unitary with entries $1,e^{i\theta},e^{3i\theta}$. Prepare by $j$ turns and apply $k$ more. The effect $(I+|0\rangle\langle b|+|b\rangle\langle0|)/2$ gives the displayed probability. The relative phase between components 1 and 2 survives in the state even when this detector cannot see it.

With mixture identification, let $\sigma=(\rho_j+\rho_{j+4})/2$. All such mixtures give a fair reading for every $k$, so $\sigma$ is independent of $j$. The effect for $k=-j$ modulo eight distinguishes each pair perfectly. Its two states therefore have orthogonal supports. On the support of $\sigma$ each pair is a split of $2\sigma$ into orthogonal blocks. Rank at most two contradicts the table rank. At rank three each split has a one-dimensional block. Since its state has trace one, that line must have eigenvalue $1/2$ in $\sigma$. There is room for only one such line in a positive rank-three state of trace one. Every pair would then be the same two blocks, contradicting the eight distinct rows.

Four dimensions suffice. Use two orthogonal qubit blocks with weights $a,1-a$. Start each on the positive X axis and rotate the equatorial angle by $\theta$ or $3\theta$ per payment. Read positive X in either block. The four sine and cosine coefficients of a mixture are uniquely recoverable from its eight probabilities by orthogonality. Thus equal predictions give equal matrices.

## Eight classical labels

In a classical model the common balanced mixture must give a definite answer $X_i=\pm1$ at each occupied label for every setting $i$. Indeed, the opposite preparations for that setting give certainty and impossibility, and their mixture covers every occupied label. Each answer is unbiased. Conditioning on $X_i=+1$ prepares the distribution for $j=-i$. The probability of agreement between $X_i$ and $X_k$ is therefore $M(k-i)/8$.

Write $Y_i=(-1)^i X_i$ for $i=0,1,2,3$. Consecutive signs differ with probability $1/4$ and the two ends differ with probability $3/4$. Thus the expected number of switches equals the probability of different ends. No occupied label can have more than one switch. Each switch position and the no-switch case has weight $1/4$. Zero mean of each consecutive difference forces equal weights for the two orientations of each switch. Zero mean at the first position does the same for the constant pair. All eight patterns are necessary.

Use those eight patterns with equal weights and extend by $X_{i+4}=-X_i$. Condition on $X_{-j}=+1$ for preparation $j$. Rotate the pattern by one place per payment and read the first sign. The replay checks closure and all 64 probabilities. The conditional weight of a label is $(1+X_{-j})/8$. Its dependence on $j$ beyond the constant changes sign after four steps. Every such vector lies in the four-dimensional span of the same odd harmonics determined by the readings. Thus this model also identifies all equivalent mixtures.

These are representation bounds for the observed frequencies. An eight-position classical process already explains them. No quantum carrier, source of random outcomes or universal clock follows.
