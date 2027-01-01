# Two individually reversible detectors disagree on order

**2a and 2b · Bounded Level 202, seed 1486.** On the [same funded ring](../README.md) observers 8 and 3 obtain two different click records. With the stationary preparation and an independent half chance of a grant at 23, the two records have the same probability for every binary word. Sample each every 80 intakes and each separately passes both reflection tests. The pair fails time reversal, even allowing a fixed offset between the two lists.

[Fresh books](joint.json.gz) · [Laboratory forecast](follow.py) · [Readers and exact tests](check.py)

## Two local experiments

* **X at 8.** Count the [original click](../README.md) when 3 pays 8 and 8’s first issue after that intake goes back to 3.
* **Y at 3.** Count a click when **both 8 and 10 pay 3** in one intake and 3’s first issue after it goes back to 8. This asks a different question from [3’s reconstruction of X](../PEER.md).

Use each receipt from 19 at 8 to mark an intake. Match each issue to 3 with its receipt by directed ordinal. Attach Y to the mark of that issue. A mark with no payment to 3 gets zero. This comparison uses the completed records. The reply at 3 follows the issue, so there is no inference of simultaneity. Omit the last mark at 8 since its reply may still be pending.

## Predictions and follow-up

The [dial](../scan/README.md) just before mark $t$ reads $D_t$. Grant decision $g_t$ adds $29+g_t$ modulo 40. Starting with all 729 choices of opening doors, the checker tries both grant decisions until the reachable set closes. From mark three,

$$
X_t=1 \iff D_t=30,\ g_{t-1}=1,\qquad
Y_t=1 \iff D_t=29,\ g_t=1.
$$

The rule for Y has 33 and 18 exceptions among reachable transitions at marks one and two. The detector reads no grant decision. The laboratory uses them to forecast the replies.

We froze the lists and Y bits before 128 new releases at the unmodified opening with ordinary receipt priority. Each starts with 12,000 extra units at 19 and runs for 4,400 marks. All **562,816 Y readings** from marks 3 through 4,399 match the forecast. We also reproduced 1,687,296 readings on the earlier 384 lists under both priorities, recovering 3’s book from the [seven-book digests](../../records.json.gz) by replay.

Use the same starting marks 66 through 4,319 for both gaps. Count any click of the first detector as a start. Count a hit when the second clicks at the stated gap. Intermediate readings are unrestricted.

| Grant chance | Order | Starts | Hits at 4 | Hits at 80 |
|---|---|---:|---:|---:|
| 1/2 | X then Y | 3,417 | 450 | 129 |
| 1/2 | Y then X | 3,394 | 0 | 151 |
| 1/4 | X then Y | 1,707 | 17 | 0 |
| 1/4 | Y then X | 1,679 | 0 | 0 |

At four marks the forward forecasts are $1/8$ and $3/256$. The reverse order is impossible at this separation. At 80 the half-chance forecasts are 0.04337945 and 0.04502677. The observed fractions are $0.03775\pm0.00318$ and $0.04449\pm0.00381$ with one standard error across whole lists. The predicted difference of 0.00165 is smaller than the estimated paired error of 0.00490. The exact argument below establishes the asymmetry under independent grants.

## Why the two records differ

Let $B_n(k)$ be the probability of $k$ grants modulo 40 in $n$ independent trials of chance $p$. Given the first click, the same detector returns with the same law for X and for Y. For X the last decision in the intervening block must be one. For Y the first is already one and the decision just after the block must be one. Both give $p B_{n-1}(11n-1)$. This reasoning holds after any prior clicks at that detector. With the [uniform starting phase](../README.md#a-transfer-for-every-binary-word), both have mean $p/40$. Products of successive conditional returns determine all click intersections, hence every binary word. The positive transfer at stride 80 for $p=1/2$ follows for both separately.

For different detectors and $n\ge2$, the conditional probabilities are

$$
P(Y_{t+n}=1\mid X_t=1)=p B_n(11n-1),\qquad
P(X_{t+n}=1\mid Y_t=1)=p B_{n-2}(11n-1).
$$

In the first order the final grant is outside the block. In the second, both the first and last grants inside it must be one. At 80 the exact probabilities above are unequal. Reversal with unchanged detector names therefore fails. Even interchanging the names under reflection fails edge positivity at this alignment. Apply the reflection to $X-Y$ across a single sample interval. Its reflected product has expectation $(0.04337945+0.04502677-2(0.04446394))/80$ to the digits shown, strictly negative by exact counting.

### Shifting one record

Keep the detector names fixed. Shift Y by any integer $d$ in units of 8’s marks. For $p=1/2$ compare the two orders at $n=80k$ using forward gap $n+d$ and reverse gap $n-d$, both greater than two. The Fourier expansion of the wrapped binomial has a constant and nineteen terms proportional to $c^{80k}$ with $c=\cos(\pi j/40)$, $j=1,\ldots,19$. Pair conjugate terms of $(1+e^{2\pi i j/40})/2$. With $\theta=\pi j/40$, the two coefficients apart from the common factor $1/40$ are

$$
c^d\cos((21d-2)\theta),\qquad c^{-d-2}\cos(21d\theta).
$$

The nineteen powers are distinct. Equality for nineteen consecutive $k$ forces equal coefficients by Vandermonde inversion. At $j=10$ the cosines become $\sin(21d\pi/4)$ and $\cos(21d\pi/4)$. For even $d$ exactly one vanishes. For odd $d$ equality of absolute values requires $d=-1$, which gives opposite signs. Thus no integer offset works on sufficiently funded windows. For $-80\le d\le80$ the checker also compares the exact counts at gaps $160,240,\ldots,1600$.

## Can a different local reading supply a new decay rate?

Fix the stationary drive with independent fair grants and one opening class. Across the 709 recurring configurations, 1,124 ordered pairs of different configurations have the same class and dial. Apply either grant decision, keeping it the same on both sides. The numbers of remaining distinct ordered pairs after one through six decisions are 560, 272, 90, 24, 10 and **zero**. This equality holds on every common six-decision continuation.

Consider any fixed function of the seven workers’ signed payments in a window of $L$ consecutive marks within this recurring regime. Allow joint counts, products and order tests. Exclude earlier retained history, absolute clock labels and new interventions. Condition on the first window ending. If the next window starts more than six marks later, its conditional mean depends on the earlier configuration only through the dial. After six steps equal dial values have merged. The intervening steps act on the dial by adding 29 or 30 with equal chances.

For a detector on the second window, average its reading over the preceding six decisions and its own window given the dial just before those six decisions. The result is a function of the dial alone. From the end of the first window the intervening $80k-L-6$ independent decisions propagate this function by the forty-cycle walk. Thus at separation $80k>L+6$ between the two starts, every stationary two-point function is a sum of powers $\lambda_j^k$ with $\lambda_j=\cos^{80}(\pi j/40)$ for $0\le j\le19$. The alternating mode has vanished. The two conjugate modes at each nonconstant rate give coefficient matrices of rank at most two. This is a finite restriction on any proposed positive transfer $T$. Let $Q(x)=\prod_{j=0}^{19}(x-\lambda_j)$ and choose $80r>L+6$. For each reading $f$, the moments from lag $r$ through $r+40$ give $\langle f,T^r Q(T)^2 f\rangle=0$. Positivity then restricts its spectral weight to these rates and zero. Forty-one such lags suffice when the funded preparation covers the windows.

This rules out a new positive decay rate outside the dial spectrum in that family. Another detector can still distinguish records or give a second component at the same rate. Elapsed time, an independent energy measurement and a quantum field interpretation remain open.

Run `python3 -IBS check.py` for the new books and finite tests. Add `--archive` for the original lists. Use `python3 -IB follow.py` with the simulation dependencies to repeat the native releases.
