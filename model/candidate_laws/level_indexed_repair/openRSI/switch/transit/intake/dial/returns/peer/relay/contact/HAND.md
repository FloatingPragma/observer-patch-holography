# Can the next payee serve as an autonomous clock?

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Observer 170 can predict its next payee from the last issue. But the same predicted payee can lead to two different readings after equal elapsed intervals. Under the [short-wait assumption](WAITING.md) this happens for **each of the three payees** on all six purchases.

An autonomous clock reproducing those readings with certainty must distinguish at least six preparations. A stronger test of a single uninterrupted modular flow gives at least 31 distinct phases on each of the three ten-buyer purchases. The tests constrain a proposed clock. The actual hand advances on paid issues and can respond to incoming payments.

[Replay](hand.py) · [Six preparations](ELEVEN.md#two-calendars-on-exactly-the-same-books) · [Earlier hand experiment on Level 1](../../../../../../../../../experiments/interval_clock/reference/README.md)

## A reading at a named stop

Use 27, 50 and 71 with the extra unit at 168 on openings A, B and C, on both the ten- and eleven-buyer menus. Count lifetime receipts at 170. At the last receipt of an intake, call the destination of the next issue the **hand**. Starting with the first observed payment, advance through 131, 215, 135 in cyclic order after each issue. The previous payee fixes the next before it is paid. The replay checks every prediction and matches the issues to the three receiving books by directed ordinal, including the initial calibration.

The stop is identified retrospectively when the next entry is an issue. Every endpoint below has this check. The payee prediction uses the last issue available at the stop. The grant-dependent wait from the stop to payment has no assigned duration here. Calling the predicted mark a sharp reading of a clock at the stop is a separate hypothesis.

## Three comparisons at 170

In each row the two intervals are equal under the timing assumption. The table gives the recorded payees at both ends. Times need only be comparable within one purchase.

| First interval | Payees | Second interval | Payees |
|---|---|---|---|
| 27 to 30 | 215 → 135 | 33 to 35 | 215 → 131 |
| 18 to 33 | 135 → 215 | 21 to 36 | 135 → 135 |
| 20 to 36 | 131 → 135 | 23 to 38 | 131 → 131 |

**Timing premise.** Use the eleven [timing books and matching rule](WAITING.md#what-the-observers-compare). Keep payments with zero or one subsequent payer in the receiving intake. Require a repeatable positive delay between closes only for the same direction, issue position and ordered list of subsequent payers, with positive affine conversions of local dates. For each retained label, subtract the first matched delay from each other one. Exact rational elimination reduces the difference between the two intervals in each row to zero. This works even on eleven-buyer B, where these assumptions alone leave the [earlier ratio](WAITING.md#the-remaining-comparison-on-b-with-eleven-buyers) open.

**Control.** Retaining only the final receipts frees the first equality. The [eight-close shift](WAITING.md#what-if-only-the-final-receipts-are-used) moves 170[35] alone among its four endpoints. All final-receipt delays and the full signed order survive. The measured operations do not establish the short-wait premise.

## Which preparations must a clock distinguish?

Assume a fixed readout with three positive effects summing to the identity, and the same evolution over equal elapsed intervals. Include in the clock every memory that can affect the answer. No intervention, external control or reset may tell it which occurrence is being tested. In each row a single preparation for the common starting mark would give the same later distribution twice. The two correct later answers differ, so the worst error would be at least one half.

With perfect responses, the two starting preparations in a row are perfectly distinguishable by the later reading. Preparations from different rows are distinguishable by the current reading. These are six mutually distinguishable alternatives. In a quantum model, pull each later test back through the common channel for its row. A binary effect certain on one preparation and impossible on another has their supports in orthogonal eigenspaces. Hence the clock needs **at least six dimensions**, with at least two in each sharp hand sector. This argument allows a different channel for each row. It needs neither a unitary hypothesis nor joint measurements of the present and future hand.

**Finite error.** Suppose the current reading errs by at most $\delta$ on each of these six preparations, and the later reading by at most $\epsilon\le1/2$. Dimension at most five requires

$$
6\delta+2\sqrt{\epsilon(1-\epsilon)}\ \ge\ 1 .
$$

Thus a common error below $(4-\sqrt 6)/20$, about 7.75%, still forces six dimensions. This concerns probabilities on repeated preparations with the stated accuracy. The archives give no such error estimate for a physical quantum clock.

To see the bound, one of the three current effects $E$ has trace at most $5/3$. Write $\rho,\eta$ for that pair of inputs. Let $F$ be the later test pulled back to the input, accepting the first with probability at least $1-\epsilon$ and the second with probability at most $\epsilon$. In operator norm $\|\sqrt\rho\sqrt\eta\|\le s=2\sqrt{\epsilon(1-\epsilon)}$. Indeed for unit vectors $x,y$ split the inner product of $\sqrt\rho x$ and $\sqrt\eta y$ using $F,I-F$. The two pairs of component norms each have Euclidean norm at most one. The first pair’s second component and the second pair’s first component are at most $\sqrt\epsilon$. Their dot product is at most $s$, by enlarging each unrestricted component to the unit circle.

The block Gram matrix of $[\sqrt\rho\ \sqrt\eta]$ has diagonal blocks bounded by the identity and off-diagonal norm at most $s$. Thus $\rho+\eta$ has largest eigenvalue at most $1+s$ and trace two. The greatest weight a positive contraction of trace at most $5/3$ can collect is bounded by the top eigenvalue plus two thirds of the second. Consequently
$$
 2(1-\delta)\le\operatorname{tr}(E(\rho+\eta))
 \le 1+s+\tfrac23(1-s).
$$

## A spectral test for uninterrupted evolution

Now require all snapshots within a purchase to be on one finite-dimensional unitary orbit with $U_{t+s}=U_t U_s$, without readout disturbance. Let $g$ be 170’s positive interval from 20 to 21. For each integer $n$ from 1 through $m$, the replay finds two stops with different recorded payees separated by exactly $ng$. It prints the credit pairs. This uses further stops in the same books.

| Purchases | Repeated delays | $m$ |
|---|---|---:|
| Ten buyers, A, B, C | Short waits | 30 |
| Eleven buyers, A, C | Short waits | 22 |
| Eleven buyers, B | Also repeat labels with two subsequent payers | 18 |

Write $U_t$ for the evolution in the clock’s own units. For each pair the supports at its two times are orthogonal. Transport back by the earlier time. Every unit vector $\psi$ in the initial support satisfies $\langle\psi,U_g^n\psi\rangle=0$ for $1\le n\le m$. Thus $\psi,U_g\psi,\ldots,U_g^m\psi$ are mutually orthogonal. Since powers of $U_g$ span at most one direction per eigenphase on this vector, the clock needs at least $m+1$ **distinct eigenphases**. Repeating three reference eigenvalues with higher multiplicities cannot provide them. A readout with three outcomes may still act on many distinct spectral levels.

For a faithful finite modular reference $\sigma$ with $U_t=\sigma^{it}$ and $g$ in modular units, this also gives
$$
 g\log(\lambda_{\max}/\lambda_{\min})\ \ge\ \frac{2\pi m}{m+1},
$$
where the two eigenvalues are those of $\sigma$. To prove it, consider the phase distribution of $U_g$ on $\psi$. Its first $m$ Fourier moments vanish, even after any rotation. For $a_j=\sin((j+1)\pi/(m+1))$, $0\le j<m$, set $p(z)=\sum_j a_j z^j$. The average of $\cos\theta$ with weights $|p(e^{i\theta})|^2$ on that distribution is
$$
\frac{\sum_{j=0}^{m-2}a_ja_{j+1}}{\sum_{j=0}^{m-1}a_j^2}
=\cos(\pi/(m+1)).
$$
The moments remove all nonconstant terms and the sine addition formula gives the last equality. Every possible centre therefore has a phase within $\pi/(m+1)$. The complementary arc to the interval of phases $g\log\lambda$ can have length at most $2\pi/(m+1)$, as claimed.

## What remains open

A stationary reference can generate a flow while the prepared clock moves. Preparing the reference itself gives constant statistics. A [mixture of preparations with certain marks](../../../../../../../../../experiments/interval_clock/reference/BOUND.md) also fixes the hand effects under its modular flow. A clock moving these marks would need at least one readout effect that fails to commute with its reference.

The books do not select such a reference. For example, use the [integer dates](ELEVEN.md#what-the-timing-assumption-buys) checked by the replay. On a sufficiently large cycle assign each purchase a disjoint run of slots, start it at its own offset and label the visited slots by the recorded payees. A unit shift $S$ reproduces those marks at the assigned integer dates. Take any Hermitian logarithm $H$ with $e^{iH}=S$. The faithful reference $e^H/\operatorname{tr}(e^H)$ implements the shift up to a global phase at one modular unit. Changing the logarithm by whole turns on spectral subspaces changes intermediate evolution without changing the recorded marks. This construction supplies the initial offsets, hidden memory and readout. It illustrates nonuniqueness.

A separate oscillator that never couples to the recorded comparisons can likewise have arbitrary frequency. A useful test would independently time 27 to 30 and 33 to 35 at 170, then compare the two 215 preparations under the same controlled delay with no intervening payments driving the readout. The observed grant sequence is a driven experiment. A distinction surviving isolation would establish memory beyond the known payee. Establishing coherent control of those alternatives would need a further experiment sensitive to relative phase.

Run `python3 -IBS hand.py` here. The replay checks the signed records, the equalities and control, the integer assignment and the lag witnesses. The dimension and spectral implications above depend on the stated clock assumptions.
