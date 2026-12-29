# Can an observer's memory supply the missing fluctuations?

**A local memory gives the symmetric two-point function in a long-history calculation. The settled books are too short.** The unfiltered motion already obeys the [field equation](README.md). Its equal-time fluctuations are white in area units. The new reader splits every entry equally between two adjacent memory bins. On the available histories the relative powers across modes are still wrong. If one allows a single overall rescaling, the short memory actually fares worse than the unfiltered readings.

This is a test within Janus Interval. Janus remains the reference law and the final law is open. The [quiet field](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1074-L1089) also has an ordered imaginary part. Every reading here admits a joint classical description. OPH-11 remains open.

[Plan](MEMORY_PLAN.md) · [Local operation](law.py) · [Prediction](memory.py) · [Records](memory.json) · [Checks](test_ring.py)

## 1 · Substrate

Each home keeps a row of bins for each of its three corners, initially empty. When the ring comparison completes, move half of each bin to each of its two neighbours. Add the new incoming mean at zero. Use the difference of the two central readings across the first seam to set the temporary detector turn. The bin labels are local memory addresses. The cell uses no mode decomposition or distant readings.

After $2j$ splits, exactly $\binom{2j}{j}$ paths of weight $4^{-j}$ reach zero. None return after an odd number. At comparison $t$ the reading is therefore

$$
y_t=\sum_{j=0}^{\lfloor(t-1)/2\rfloor}c_j x_{t-2j},
\qquad c_j=\binom{2j}{j}/4^j .
$$

The first input is $x_1$. The original launch also gives $x_0$ when the participants pool their outgoing signs. The memory starts with the incoming report. With a fixed maximum lag, the same linear combination at successive times obeys the original wave equation wherever all the terms exist. The growing window during startup need not obey it. In particular at $t=5$ a new term $3x_1/8$ enters. Extending the same window used for $t=3,4$ would miss it.

## 2a · Observer measurements and effective fields

### What the unfiltered launches predict

Let $D$ be the diagonal matrix of ring sizes, $J$ the ring adjacency and $B=D^{-1/2}JD^{-1/2}$. The area matrix is $A=D/6$. Work under independent uniform questions and ideal poles. The vector of directed launch signs is centred with covariance $I$. Reflection and exchange together form an orthogonal map on those reports. This preserves covariance, even though the transformed entries need no longer be independent.

Write $u_t=D^{1/2}x_t$. The normalized sums over distinct destinations use disjoint coordinates. Each neighbouring source and destination share exactly one directed report. Thus

$$
\mathbb E[u_tu_t^T]=I,\qquad
\mathbb E[u_{t+1}u_t^T]=B,\qquad
\mathbb E[u_{t+r}u_t^T]=T_r(B).
$$

The last equality follows from the wave recurrence, with $T_r(\cos\theta)=\cos(r\theta)$. These statements include the outgoing column at zero. For rings $d$ seams apart the first possible nonzero covariance is at lag $d$, where the leading term $2^{d-1}B^d$ is strictly positive for $d>0$. This is a propagating correlation at unequal comparison counts. It differs from the finite spatial range of the old angular contrast. The [integer audit](test_ring.py) checks the covariance identities through five exchanges by acting directly on all directed inputs.

For an area-normalized mode $e$ with $D^{-1}Je=\beta e$, put $q=e^TAx$ and $\beta=\cos\theta$. Drop the common displacement. The graph is connected and has triangles, so $-1<\beta<1$ on this subspace. The modal variance is $1/6$ and the lagged covariance is $\cos(r\theta)/6$. With $h^2=1/3$, the paper gives $w=6(1-\beta)$ and

$$
\omega^2=w(1-h^2w/4)=\sin^2\theta/h^2,\qquad
\langle q_r q_0\rangle_{\rm quiet}=\frac{\kappa}{2\omega}e^{-ir\theta}.
$$

Here $h$ is a dimensionless step parameter. A common amplitude conversion cannot give the required power for two different values of $\sin\theta$ from the unfiltered measurements.

### A test with two distant rings

Use the centred momentum $p=(u_2-u_0)/(2h)$. This removes the constant component. Its covariance is $(I-B^2)/h^2$. The quiet symmetrized prediction in this normalization is proportional to $\sqrt{I-B^2}$. For distinct rings more than two seams apart the former is zero and the latter is strictly negative. Indeed

$$
\sqrt{I-B^2}=I-\sum_{k\ge1}\frac{c_k}{2k-1}B^{2k}.
$$

The coefficients are positive and summable. Every pair admits an even walk because the graph has an odd cycle. On eighty homes take the rings through $(0,4,12,16,8)$ and $(58,61,73,78,70)$. Their first connecting power is six. On twenty homes use $(0,1,3,4,2)$ and $(14,15,18,19,17)$. The distance is three and the fourth power is positive. Both momentum readings can be assembled by receipt six. This is an exact ensemble discrimination. No estimate of a tiny covariance from 32 launches is required. Any preparation in which the two centred momenta are functions of disjoint independent inputs faces the same obstruction.

### Why the split is fixed in a small class

Take the mathematical continuation on a fixed chart. At any nonconstant frequency let $z=e^{i\theta}$. The causal memory has response

$$
H(z)=\sum_{j\ge0} c_j z^{2j}=(1-z^2)^{-1/2},\qquad
|H(z)|^2=\frac{1}{2\sin\theta}.
$$

The series converges by the decreasing coefficients and bounded geometric sums. Its value follows by approaching from inside the disk. Applying it at both times multiplies the cosine covariance by this power. In the limit the area-normalized modal covariance becomes $\cos(r\theta)/(12\sin\theta)$. Its normalization would correspond to $\kappa=1/(6h)$ for these amplitudes. Scaling the detector rescales that value. There is no independent measurement of the quantum of action here.

Allow instead fixed fractions $a,b,c\ge0$ to go left, right or stay, with $a+b+c=1$. The central return series is the constant term in the slot variable $v$ of $1/[1-z(av+b/v+c)]$. Pairing the equal numbers of left and right moves gives

$$
H(z)=[(1-cz)^2-4abz^2]^{-1/2}.
$$

Agreement up to one gain at three distinct mode cosines requires $|(1-cz)^2-4abz^2|^2$ proportional to $1-\cos^2\theta$ there. Both are polynomials of degree at most two in $\cos\theta$. They must agree up to that gain everywhere. At $z=1,-1$ the unsquared denominator inside the root takes the values $(a-b)^2$ and $(a-b)^2+4c$. Both must vanish. This forces $a=b=1/2$ and $c=0$. The argument uses the limiting frequency response where it exists. It says nothing about other memory architectures or optimal short windows.

### How far the finite books get

For a fixed window ending after at most $m$ returns, put $R=2\sin\theta\,|\sum_{j=0}^m c_j z^{2j}|^2$. The table gives the worst $|R-1|$, the mean of $(R-1)^2$ counting multiplicities and the minimum worst error after any positive common gain. That last value is $(\max R-\min R)/(\max R+\min R)$. This is a calculation on the law. The gain comparison was added to check sensitivity to the normalization. No gain changes a run.

| Homes | Returns | Worst | Mean square | With one free gain |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 0 | 0.95959 | 0.75798 | 0.04555 |
| 20 | 1 | 0.35333 | 0.07120 | 0.28522 |
| 20 | 2 | 0.36384 | 0.10398 | 0.33055 |
| 80 | 0 | 0.99108 | 0.73077 | 0.28179 |
| 80 | 1 | 0.81590 | 0.14040 | 0.54603 |
| 80 | 2 | 0.53276 | 0.12211 | 0.47012 |

Twenty homes allow no return to the centre before settlement. Its longer rows are mathematical continuations. Eighty homes reach one return before the last angular test and two only at the terminal receipt. Summation by parts bounds the tail by $c_{m+1}/\sin\theta$. Hence $m\sin\theta\to\infty$ suffices for relative convergence. A growing history alone gives no uniform control of frequencies tending to zero. If $m\theta\to0$, then $R\to0$ since $\sum_{j=0}^m c_j=O(\sqrt{m+1})$. The constant component must be removed before taking any limit. The seam detector does this by differencing.

**A finite obstruction independent of memory length.** On these finite charts the two squared mode cosines $1/5,1/25$ occur on twenty homes and $1/9,1/36$ on eighty. The [determinant checks](test_ring.py) use the integer matrix $30D^{-1}J$. For each squared eigenvalue choose a nonzero rational vector in its eigenspace for $(D^{-1}J)^2$. It has zero area mean. The variance of its area projection divided by its squared area norm must have a ratio between the two spaces of $\sqrt{6/5}$ or $\sqrt{35/32}$ respectively in the quiet field.

Every finite book here has probabilities in $\mathbb Q(\sqrt5)$ under the ideal draws. The [pole weights](../../janus/law.py) lie in this field and the number of possible reported outcomes is finite. Rational readings on such books have both normalized variances in the same field. Neither ratio lies there. Squaring a number $r+s\sqrt5$ with rational $r,s$ gives a rational number only when $rs=0$, and neither squared ratio is a rational square or five times one. Thus even a much longer finite rational reader cannot match the exact quiet covariance on either whole chart. This leaves approximation, different probability laws, different readouts and limits open.

### Two remaining quantum tests

A real linear projection of a finite independent sign vector has fourth cumulant $-2\sum_i l_i^4$ for coefficients $l_i$. It cannot have the quiet Gaussian moments at positive variance. Also, commuting records have symmetric products, whereas the required ordered two-point function has an imaginary part at one comparison of $-\kappa h/2$ per mode. Even a Gaussian approximation to the symmetric part would leave the operational comparison of incompatible measurements open.

## 2b · Shared predictions

For 48 fresh launches on eighty homes the reader predicts each stored value by counting return paths from the launch columns. A separate local calculation splits the measured incoming means bin by bin. All 57,600 readings agree. Use replies eight and ten for the angular test, with the same calibration as the [first test](README.md). The launch, extra pulses and accumulated hand counts agree on the first eight matched runs with the instantaneous detector.

| Executed | Readings | Split excluded | Instant excluded | Unsplit sum excluded | Still excluded | Opposite excluded |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Split | 7,680 | 0 | 119 | 266 | 339 | 770 |
| Instant | 1,280 | 18 | 0 | 51 | 57 | 127 |

For example, the instantaneous and split forecasts disagree in 1,179 of the 7,680 split tests. Of these, 119 replies rule out the instantaneous prediction. The rest leave both possible. The projected angular mean is 0.32479 with simultaneous radius 0.03876. The control gives 0.35189 with radius 0.09494. The [receipts](memory.json) preserve the counts for every rival. The [replay](README.md#replay) includes the memory experiment.
