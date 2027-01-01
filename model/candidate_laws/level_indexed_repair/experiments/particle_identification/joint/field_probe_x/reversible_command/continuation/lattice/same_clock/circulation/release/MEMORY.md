# How long can a trip detector look like equilibrium diffusion?

**2a and 2b · [Single release and numbered trips](README.md).** A counts entrances from P. A, B and C match the numbered payments on each trip. Allow any fixed real statistic of the current trip and several preceding ones. On the stationary 21-trip tour the following bounds are sharp for its **scalar autocovariances alone**.

| Trips used, including current | Latest lag needed to rule out a self-adjoint transfer | A detector matching independent readings through |
|---|---:|---:|
| 1 | 8 | lag 7 |
| 2 | 9 | lag 8 |
| 3 or more | 10 | lag 9 |

The [binary test](README.md#a-test-of-every-trip-question) still applies if the reader retains the distribution and can ask for a threshold or a particular value. Here only one real number per trip contributes to the correlations. No later regrouping of its values is needed.

## A signal that almost passes

Number C’s two collector doors 1 and 2 in the order following its door to B. On every tour each collector door is used once. **Door 2 follows door 1 by eight A entrances.** Compare the indicator of door 1 now with that of door 2 zero, one or two trips ago. Subtract the second from the first.

For a delay $d=0,1,2$ the two pulses have opposite signs and are separated by $8+d$ trips in a tour of 21. The normalized autocovariance vanishes up to lag $7+d$, then equals **−1/2**. Independent draws with the same one-trip distribution pass every earlier scalar comparison. The extra delay is chosen in the reader. Inferring the same wait or frequency for a travelling excitation would require an independent observation.

## Certificates for all real readings

Let $C_k$ denote the centred covariance over 21 starts and require $C_0>0$. For a polynomial $p$ write $L(p)=\sum_k p_k C_k$. An equilibrium model with a fixed time-even observable $f$ and self-adjoint contraction $K$ gives $L(p)=\langle f,p(K)f\rangle$ after centring. A polynomial nonnegative on $[-1,1]$ must give a nonnegative result. Hidden variables and negative one-step eigenvalues are allowed.

**One trip.** For $p=x^2(1+x)^2+x^4(2+x)+x^6(3+x)+x^8$ the measured form obeys $L(p)<-C_0/18$.

**Two trips.** In ascending powers use coefficients $(2,14,37,45,35,26,31,24,24,19)$. Here $p>1/8$ but $L(p)<-C_0/6$. For the negative half of the interval, substitute $x=-(j+(j+1)t)/(8(1+t))$ for $j=0,\ldots,7$ and $t\ge0$. Each coefficient of $(1+t)^9(8p-1)$ is positive.

These two polynomials were selected on the trip cycles. The [integer replay](memory.py) verifies the inequalities uniformly. The one-trip alphabet has seven words and the two-trip alphabet eleven. Subtract the value on the last word. On the remaining indicator basis, with counts $n_a$ and lagged pair counts $n_{ab}(k)$, twice the symmetric covariance matrix times 441 has entries

$$
21(n_{ab}(k)+n_{ba}(k))-2n_a n_b.
$$

All leading minors of the matrices for $-18L(p)-C_0$ or $-6L(p)-C_0$ respectively are positive. This covers every real linear combination.

**Any fixed memory on the repeating tour.** A centred periodic reading gives $C_0+2\sum_{k=1}^{10} C_k=0$ by summing all 21 shifts. Yet $1+2\sum_{k=1}^{10} x^k$ is strictly positive on $[-1,1]$. At $x=-r$ for $0\le r\le1$ its value is $(1-r+2r^{11})/(1+r)$. Thus lag 10 always suffices, including for a detector retaining the entire phase.

All three tests force negative covariance at some positive lag. Adding independent zero-mean noise at each reading preserves that covariance in expectation. An equilibrium reversible diffusion sampled at arbitrary durations independent of the process gives nonnegative covariance, by averaging $\langle f,e^{-tH}f\rangle\ge0$ over the total duration $t$ at each lag. The durations can be correlated with one another.

Run `python3 -IBS memory.py`. The certificates and both collector marks were checked for all 108 door orders and on twelve archived releases, with origins at trips 48–68 and no wrap in any book. The longer-memory statement assumes every input to the detector is on the repeating tour. Earlier opening records, a detector that drifts between cycles and time reversal involving an additional direction are outside this comparison. No A entrance is assigned a physical duration.
