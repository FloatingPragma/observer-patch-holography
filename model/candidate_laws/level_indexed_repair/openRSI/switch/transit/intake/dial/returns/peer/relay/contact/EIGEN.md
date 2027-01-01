# Five changes of payee can time the long gap

**2a and 2b · bounded Level 202 · q97 · seed 1477.** How fast can 170 distinguish two different positions of its [hand](HAND.md)? On the purchase with one more unit at 75, a lower bound on five changes of payee fixes the long gap at both **170 and 96**. A quantum clock can provide the bound under an independent calibration. Even complete knowledge of its evolution at regular sample times leaves the answer open without a restriction between samples.

[Replay](eigen.py) · [Purchases and records](REPORTS.md) · [Open ratio on S75](THIRD.md) · [Transfer to 96](BRIDGE.md#one-reading-to-test-an-open-ratio)

## The comparison

Use opening A, the base purchase with 168 and the three single additions S33, S54 and S75. Assume the [short waits](WAITING.md#what-the-observers-compare) within each purchase. These are repeatable positive delays between closes for the same directed contact, issue position and ordered list of zero or one subsequent payers. Use the same eleven books and positive affine clock conversions. The measurements identify the contact, issue position and subsequent payers. Repetition of the elapsed delays is a hypothesis.

Let $G,H$ be consecutive elapsed intervals at 170 between lifetime credits 20, 23 and 35. The same intervals at 96 run between 53, 58 and 79 in comparable units. The replay checks the intervening intake closes and the predicted next payee at each. Previous issues fix the payee cyclically. At 96 the last payment in the opening goes to 131 and the next to 71. At 170 use the calibration in [the hand test](HAND.md#a-reading-at-a-named-stop). The closes are selected retrospectively.

On the base, S33 and S54 the short waits imply $H/G=13/2$. On S75 let $L_{ij}$ be elapsed time from 170's credit $i$ to $j$ and write $r_{ij}=L_{ij}-G/2$. Exact elimination of the short waits gives

$$
\begin{aligned}
H-13G/2 &=6r_{27,28}+r_{45,46},\\
9(13G/2-H)&=11r_{20,21}+31r_{30,31}+25r_{44,45}.
\end{aligned}
$$

| S75 credits at 170 | Predicted payees |
|---|---|
| 27 to 28 | 215 → 131 |
| 45 to 46 | 135 → 131 |
| 20 to 21 | 131 → 135 |
| 30 to 31 | 135 → 131 |
| 44 to 45 | 215 → 135 |

**If each change takes at least half the first gap, each takes exactly half and the ratio is $13/2$.** Both displayed sums must vanish. Conversely a smaller ratio requires a faster change in the first two rows, a larger ratio one in the last three. The test uses later records and requires no measurement of $H$ to make the prediction.

## An independent calibration that suffices

Suppose a prepared hand at 170 evolves undisturbed as $U_t=e^{itK}$ and has a fixed three-outcome readout. Use the same initial pure vector within a purchase and a fixed measurement. Require this orbit to predict each of the five S75 pairs and the readings at 20, 21 and 23 with certainty. On repeated preparations independently establish these properties.

1. Sampling at an interval $\tau$ gives $D$ mutually orthogonal successive vectors in dimension $D$, starting at the prepared vector. This concerns the complete clock, including memory. It requires a test finer than reading the three payees.
2. The spectral width of $K$ is less than $2\pi/\tau$. For a faithful modular reference $K=\log\sigma$, the width is $\log(\lambda_{\max}/\lambda_{\min})$.
3. Time the **first** gap to establish $G<3\tau$.

The sampled unitary shifts an orthonormal basis, returning the last vector to the first up to phase. Its eigenphases are equally spaced with equal weights in the initial vector. By the width bound, ordering the lifted frequencies gives a spacing $2\pi/(D\tau)$. The absolute overlap after elapsed time $t$ is therefore

$$
A(t)=\left|\frac{\sin(\pi t/\tau)}{D\sin(\pi t/(D\tau))}\right|
$$

with value one at removable singularities. A pair of different certain outcomes requires orthogonal vectors. Every such separation is a positive integer multiple of $\tau$. The first gap at 170 contains the sequence 131 → 135 → 131 at credits 20, 21, 23. Thus $G=2\tau$ and the five-interval test applies. At 96 the corresponding first gap also contains two changes, 69 → 71 → 131 at 53, 55, 58.

**Finite error.** Suppose each answer errs with probability at most $\epsilon\le1/2$ and an independent comparison gives $G\le2(1+\eta)\tau$ with $\eta\ge0$. Keep the exact spectral calibration. The error bound applies separately at each stop on that same orbit. Test one stop per identically prepared run so a noisy reading need not preserve a later one. For different answers, splitting an inner product by the first answer's effect and its complement bounds $A(t)$ by $s=2\sqrt{\epsilon(1-\epsilon)}$ by Cauchy–Schwarz. For $0<x=t/\tau<1$ the formula gives $A(t)\ge\sin(\pi x)/(\pi x)\ge1-x$. The last inequality follows from $\sin y\ge y-y^3/6$ for $0\le y\le\pi/2$ and reflection about $\pi/2$. Thus every change takes at least $(1-s)\tau$. With $\delta=(s+\eta)/(1+\eta)$ the two sums give

$$
-\frac72\delta\ \le\ \frac HG-\frac{13}2\ \le\ \frac{67}{18}\delta .
$$

**A check on the controls.** On each of the other three purchases the replay finds different payees separated by every multiple of $G/2$ from 1 through 30 at 170 and 1 through 43 at 96. Take $N=31,44$ respectively. On one undisturbed orbit with the same error tolerance, the $N$ vectors sampled at $G/2$ have off-diagonal overlaps of modulus at most $s$. Their Gram matrix $M$ has trace $N$ and satisfies $\operatorname{tr}(M^2)\le N+N(N-1)s^2$. By Cauchy–Schwarz the number of occupied eigenphases is at least $N/(1+(N-1)s^2)$ since these vectors span at most one direction per eigenphase. This test needs no assumed spectrum or bandwidth. The books alone supply no clock error estimate.

## A second reference with the same sampled evolution

Dropping the width bound admits two exact descriptions with identical preparations and readouts between the descriptions, identical evolution channels at **all** multiples of $\tau$ and different ratios on S75. Use $\tau=2$, $D=65536$ and $B=D+1$. In a Fourier basis choose the two generators

$$
K_j=\frac{2\pi j}{D\tau},\qquad K'_j=B K_j,\qquad 0\le j<D .
$$

Both have faithful references proportional to the exponential of their generator. The reference sets the generator. The prepared clock vector is separate, since the reference itself would be stationary. Normalization contributes a global phase. In the conjugate basis both shift by one slot per sample. The second also shifts by one slot after $\tau/B$.

Start with the [strict integer dates](THIRD.md#why-two-equalities-fail) and add one to each date. For the second description on S75 alone add $2\cdot256\,x/B$ as well. The replay holds $G$ fixed, sets the free coordinate 46[110] to one in the homogeneous short-wait equations and the other free coordinates to zero, then subtracts a constant per book. It verifies $|x|\le12$ and the repeated delays directly. Every date difference changes by less than one, preserving every strict order between dated closes. Undated events can again be inserted in order. The shift in $x$ across $H$ is $-2$ at both observers. The two ratios on S75 are therefore

$$
13/2 \qquad\text{and}\qquad 13/2-256/65537 .
$$

Each purchase and observer has its own supplied initial slot. Each observer uses one fixed readout over its three payees. The replay uses the same initial slots in both descriptions and checks all 40 payees at 170 and 59 at 96 on each purchase. No visited slot requires two different answers. Assigning these answers and filling unused slots arbitrarily completes the readout. This allows purchase-dependent preparation and does not test a blind common reset across purchases.

These clocks are constructions. The actual payee rule responds to incoming funds. An experiment would have to demonstrate autonomous operation, calibrate the elapsed first gap and check evolution **between** samples. For these two references the overlap after $\tau/B$ is positive for the first and zero for the second. That comparison would distinguish them without timing the long gap.

Run `python3 -IBS eigen.py` here.
