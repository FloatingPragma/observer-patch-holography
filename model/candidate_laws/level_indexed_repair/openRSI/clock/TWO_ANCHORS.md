# Predicting arbitrary clock inputs by mixing two preparations at a time

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/).** Ada measures the spatial contrast with a clock left unread. Bo measures a matched reference. With at most $5N-10$ distinct inputs for $N=2d^2-d$ in dimension $d\ge2$, their absolute squared scans predict both contrasts on **every** mixed or coherent input. This needs neither a scalar reference nor a nonzero clock gap. It does require classical midpoint mixtures, two rounds of choices based on the readings, and the [fixed linear fringe model](VISIBILITY.md#records-and-test). This is a conditional calibration theorem.

[Exact replay](two_anchors.py) · [A direct test on one pair](MIXED_BALL.md)

The [OpenRSI proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/15826) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16888) separate calibration from the gravitational measurement. The construction below predicts a signal from other measurements of the apparatus. An independent prediction of the proper-time difference and an observed fringe are still needed to test the gravitational explanation.

## Measurements

For each of $M=A,B$ let $Q_M(\rho)=|\operatorname{tr}(\rho M)|^2$. Keep the squared scans on a common calibrated scale for each instrument. The unitary prediction U is independent. For a midpoint choose between the two preparations with equal probabilities. Pool the raw detections at each position of the phase scan **before** measuring contrast. Maintain the relative phase origin across the two components of the mixture. A new overall origin for a whole scan is harmless. Disclose losses and allow no input-dependent selection. Let $\delta_M$ bound all absolute errors including preparation and reference drift on one simultaneous event valid for the data-dependent choices.

Start with these N pure inputs $\sigma_i$ in a fixed orthonormal basis.

* All d basis levels.
* For each unordered pair of levels j,k the four superpositions $(|j\rangle+\lambda|k\rangle)/\sqrt{2}$ for $\lambda=1,-1,i,-i$.

Take $Q_M$ on these inputs. Then choose two of the inputs as anchors in succession by the rule below. For an anchor a take also $Q_M((\sigma_i+\sigma_a)/2)$ for every other i. Reuse the one common midpoint of the two anchors. This gives at most $3N-3$ readings per instrument. The two instruments can choose different anchors. With k distinct anchors across both, only pairs touching an anchor need a midpoint. Thus the number of distinct inputs is at most

```math
N+\binom N2-\binom{N-k}2=N+kN-k(k+1)/2\le5N-10
```

since $k\le4$ and $N\ge6$. The optional direct tests below are counted separately.

## Prediction and error

Fix one instrument and write $\delta=\delta_M$. For any real coefficients with $\rho=\sum c_i\sigma_i$ the estimate below satisfies

```math
|\widehat Q_M(\rho)-Q_M(\rho)|\le48\delta\left(\sum_i |c_i|\right)^2.
```

Use the populations for the basis coefficients. For each off-diagonal entry $w=\rho_{jk}$ with $j\lt k$, take $\operatorname{Re} w$ times the difference of the two real superposition projectors and $-\operatorname{Im} w$ times the difference of the two imaginary ones, in the order given above. Thus the coefficient sum in absolute values is at most $1+\sqrt2 L$ with $L=2\sum_{j\lt k}|\rho_{jk}|\le d-1$. The last inequality follows from positivity and Cauchy–Schwarz. Mixture weights used in the laboratory are nonnegative. Negative coefficients enter only the calculation.

With $W=|\operatorname{tr}(\rho U)|^2$, predict $R=Q_A-WQ_B$ by subtraction with error at most $48(\delta_A+W\delta_B)(1+\sqrt2 L)^2$. For an uncertain W include its absolute error after clipping squared readings to $[0,1]$. Use a ratio only if the lower bound on $Q_B$ is positive. A discrepancy resolved outside the budget rejects the prediction. For a uniform error budget the estimate is informative only when it beats the trivial range. At $d=3,L=2$ the factor is below 704, requiring $\delta_A+W\delta_B\lt 1/704$ as a sufficient precision for error below one. Use the direct comparisons for sparse inputs when tighter.

## Choosing the anchors

Each fringe amplitude $m_i=\operatorname{tr}(\sigma_i M)$ is a vector in the real plane. Its real Gram matrix G is positive semidefinite of rank at most two. Put $q_i=G_{ii}$. The observations give

```math
G_{ia}=2 Q_M((\sigma_i+\sigma_a)/2)-(q_i+q_a)/2.
```

Clip the measured $\hat q_i$ to $[0,1]$. Substitution gives $\hat G_{ia}$ to $3\delta$, taking the diagonal from the original observation. This relation uses no phase comparison between scans.

1. Choose index a maximizing $\hat q_a$. If $\hat q_a\le\delta$, use the zero matrix. Otherwise put $t=\hat q_a+\delta$. Clip each $\hat G_{ia}$ to $[-t,t]$ to obtain $u_i$ and set $\hat P=uu^T/t$.
2. Put $r_i=\hat q_i-\hat P_{ii}$ and select b maximizing $r_b$. If $r_b\le9\delta$ use $\hat P$ alone. Otherwise put $h=r_b+9\delta$. Clip each $\hat G_{ib}-\hat P_{ib}$ to $[-h,h]$ to obtain $v_i$. Use $\hat G_{\rm out}=\hat P+vv^T/h$.

Return $\widehat Q_M=c^T\hat G_{\rm out}c$, using the matrix selected on early stopping if applicable.

**Proof.** For a positive semidefinite matrix D with all diagonal entries at most t, let $d=D_{aa}\gt 0$. Projecting the vectors onto the direction of a contributes $P_{ij}=D_{ia}D_{ja}/d$. Then $|P_{ij}|\le t$ and $|D_{ia}|\le t$. If the column is known to error e, clipping to $[-t,t]$ does not increase this error. Using the clipped products divided by t costs at most $2e$ by telescoping, plus $(1-d/t)|P_{ij}|\le t-d$ for using t instead of d.

On the first step $t-d\le2\delta$ and $e\le3\delta$, hence every error in $\hat P$ is at most $8\delta$. The exact remainder $D=G-P$ is positive semidefinite of rank at most one. Its diagonal is known to $9\delta$ and its b column to $11\delta$. On the second step $h-D_{bb}\le18\delta$, so the projection error is at most $40\delta$. This projection exhausts D. A stop on either step leaves at most $2\delta$ or $18\delta$ respectively in each omitted entry by positivity. The denominators are positive on the active steps. The total entry error is at most $48\delta$, proving the claim. Exact data give exact predictions even for zero amplitudes or collinear responses.

## A direct test for an off-diagonal entry

Optionally add just the incoherent equal mixture of j and k per pair. For $\lambda=1,i$ take

```math
D_\lambda=\tfrac12(Q_{+\lambda}+Q_{-\lambda})-Q_{\rm mix}.
```

The two fringe amplitudes differ from the mixture by opposite amounts $\pm(\lambda M_{jk}+\bar\lambda M_{kj})/2$. Therefore

```math
|M_{jk}|^2+|M_{kj}|^2=2(D_1+D_i).
```

Each measured D costs at most $2\delta$ in error, so the sum of squared entries costs at most $8\delta$. An individual amplitude is at most the square root of this sum's upper limit. Taking the adjoint leaves all squared scans invariant and can exchange the two magnitudes. A choice of orientation requires more information.

This extra measurement is optional because the two anchors predict every such midpoint with error at most $48\delta$. The direct reading improves the error budget.

## Why this order of growth and these readings matter

Consider any deterministic adaptive protocol restricted to squared-contrast measurements on individual input densities. On the perfectly calibrated response $A=rU,B=rI$ with $0\lt r\lt 1$, fewer than $d^2$ distinct signal inputs leave a nonzero Hermitian H orthogonal in trace to every tested input. Thus $A\pm sH$ reproduce every measurement and adaptive choice, for s small enough to keep both contractions. At an eigenvector of H with nonzero eigenvalue, the mean of the two squared signals exceeds the baseline by the square of that eigenvalue times $s^2$. At least one changes the prediction there. This proves the quadratic order is necessary for exact universal prediction among unrestricted contractions.

The [synthetic control](two_anchors.py) uses $A=(I+iX_{01})/2$ on three levels, where $X_{01}$ exchanges the first two and vanishes on the third. The equal incoherent mixture gives $1/4$. The coherent equal superposition at the same populations gives $1/4+1/9$. Off-diagonal information affects the observed contrast.

Run **python3 -IBS two_anchors.py** for the zero, collinear, two-component and coherent controls.
