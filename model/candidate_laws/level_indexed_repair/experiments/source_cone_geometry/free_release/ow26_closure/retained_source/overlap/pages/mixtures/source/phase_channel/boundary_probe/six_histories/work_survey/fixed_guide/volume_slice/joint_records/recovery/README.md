# How much of the held joint source can one observer recover?

Observer 7 reads the left bit and observer 5 the right. Give a single observer the **entire compact journal through Z’s receipt 17**. On the wide collar every such journal falls into one of the first three classes below. How well could a stochastic recovery rule, allowed even to change the observed bit, reproduce the two four-outcome distributions with a single rule for both preparations?

| Available reading | Smallest worst-case error in total variation | Relative entropy lost by appending the late reference’s conditional distribution |
|---|---:|---:|
| Left bit, five journals | 1/11 | 0.117657645 nats |
| Right bit, five journals | 1/12 | 0.127858699 nats |
| Constant, 120 active journals | 19/144 | 0.184491711 nats |
| Both bits, delivered to Z | 0 | 0 |

The two laws are the **empirical conditional frequencies** of the same held grants 49–72 on the wide driver. Among date-11 specimens, the early peer grant gave $P=(2,3,1,3)/9$ and the late peer grant gave $Q=(1,2,3,2)/8$, ordered by bits 00, 01, 10, 11. Each column comes from signed source tickets. The common comparison instrument at Z actually distinguished all four histories on matched specimens. A common work tetrahedron accompanies them at each fixed survey guide. The finite cohorts supply these probabilities; population probabilities and a physical reference ensemble remain open. [Source preparations, instruments and controls](../README.md)

**Sharp lower and upper bounds.** For a local reading $X$, minimize $\max\{\mathrm{TV}(P,T P_X),\mathrm{TV}(Q,T Q_X)\}$ over all stochastic channels $T$ to the four output symbols, using half the sum of absolute differences for TV. Write $J_\lambda(p,q)=\sum_i(p_i-\lambda q_i)_+$. This is the largest weighted discrimination score of a test and cannot increase through a channel. If both reconstruction errors are at most $e$, then

$$
(1+\lambda)e\ \ge\ J_\lambda(P,Q)-J_\lambda(P_X,Q_X).
$$

Using $\lambda=32/45,2/3,1$ gives the first three bounds. The [replay](read.py) exhibits a rational stochastic matrix in each case attaining the bound separately on **both** empirical laws. Pooling uses the identity channel. With $Q$ fixed as reference, the conditional append $P_X(i)Q(j\mid i)$ instead reproduces $Q$ exactly. Its relative-entropy error for $P$ is $D(P\Vert Q)-D(P_X\Vert Q_X)$ by the chain rule.

**Signed modular reading.** In the diagonal algebra of the two recorded bits define $K_Q(i,j)=-\ln[Q_{ij}/(Q_{i\cdot}Q_{\cdot j})]$. The four ratios inside this logarithm are $2/3,4/3,6/5,4/5$. The early-minus-late change in its mean is exactly

$$
\langle K_Q\rangle_P-\langle K_Q\rangle_Q =
\frac{1}{72}\ln\!\frac{3^{32}}{2^{12}5^{13}}=+0.082154641792\text{ nats}.
$$

These are dimensionless record-level recovery errors and a reference-dependent modular interaction on the four observed outcomes. The [overlap-source theorem and physical premises](../../README.md) needs a recovery calibration for a specified physical region, its modular remainder and its ordinary gravitational coupling. A positive recovery error in this experiment supplies no lower bound on anomalous stress.

An [earlier common reference](../reference/README.md) gives opposite signed contrasts in two later windows and a held comparison for an independent response.

Run `python3 -ISB read.py`. It decodes both held distributions, verifies the available journal classes and Z’s paid returns, then checks the exact upper and lower certificates.
