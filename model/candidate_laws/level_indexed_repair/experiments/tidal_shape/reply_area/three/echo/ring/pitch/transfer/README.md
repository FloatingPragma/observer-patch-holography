# Can a different grouping of 8’s payments reveal a decay rate?

**2a · Observer 8.** A short record admits an exact fit by two positive decay rates. The next correlation rules out *every* positive mixture of rates for that reading. A return in the [same books](../free.json.gz) explains why changing the detector or averaging over starting points cannot recover such a rate on these cycles.

[Preparation and clock](../README.md) · [Exact replay](check.py)

[Replay the prediction and later reading](https://ldc.floatingpragma.ai/?view=openwave&experiment=positive-transfer)

[Follow-up with fresh grants at 23](list/README.md) tests what changes when payments break the repetition.

## A forecast on later receipts

Use the two bounded Level 202 settings at seed 1486 without opening overrides. Give them equal weight. On 8’s intake clock let $D$ be left receipts minus right receipts. Sum two consecutive readings, $Y_t=D_t+D_{t+1}$, and advance six intakes per sample. Average $Y_tY_{t+6j}$ over every starting mark in one repeat of each setting to obtain $C_j$. The mean is zero. The starting points are equally weighted by design.

* Marks 65–134 give $(C_0,C_1,C_2,C_3)=(1121/2040,239/680,95/408,27/170)$.
* Every positive transfer fitting these four numbers requires $C_4\ge4157371/37507440$, about 0.111.
* Marks 609–888 repeat the first four values and give **$C_4=67/816$**, about 0.082. At lags 17 and 20 the readings rise to $191/510$ and $227/680$, both above $C_3$.

This is a follow-up chosen after inspecting the cycles. The later products use disjoint entries without wrapping. Both receipt priorities agree. The two late rises hold on all 16 pairs across Level 2 and bounded Level 202.

**Why the short fit works.** Write $H_{ij}=C_{i+j}$ and $K_{ij}=C_{i+j+1}$ for $i,j=0,1$. The replay checks that $H,K,H-K$ are positive definite. In the inner product with matrix $H$, the operator $H^{-1}K$ is self-adjoint with eigenvalues strictly between zero and one. It sends the first basis vector to the second, so its first four moments on the first vector are exactly the measured values. In any positive fit the Gram matrix of $v,Tv,T^2v$ must be positive semidefinite. Its last diagonal must be at least $(C_2,C_3)H^{-1}(C_2,C_3)^T$, giving the forecast.

## Why it applies beyond this detector

From marks 65 through 960, **the ordered receipts and following issues at 8** repeat every 40 or 51 marks, respectively, in all 32 releases. Any fixed function of a finite window of these records inherits that repetition wherever both windows fit. This includes nonlinear combinations, averaging and blocking. At integer stride $b$, periods in samples are $m=40/\gcd(40,b)$ and $n=51/\gcd(51,b)$, possibly reducible. They are coprime.

For a scalar or vector reading $F$ with a uniform starting phase, mix the two **correlations** in any fixed proportions. At the original stride $C_{40}-C_{11}$ equals half the weighted mean squared change of $F$ over 11 marks on the 40-cycle. The 51-cycle cancels because its shift by 40 equals a shift by $-11$ and autocorrelation is even. Exchange the cycles for $C_{51}-C_{11}$. Coprimality makes at least one rise strict whenever a positively weighted reading varies within a cycle. At stride six the same argument uses 20, 17 and 3.

**Even for distinct reflected and forward readings**, any fixed pairing averaged with lag-independent weights satisfies

$$C_1-C_{1+m}-C_{1+n}+C_{1+m+n}=0.$$

Each preparation cancels by its own period. In a positive spectral representation $C_j=\int x^j\,d\mu(x)$ with $x\ge0$, the left side integrates $x(1-x^m)(1-x^n)$. This is strictly positive except at zero and one. Only a contact at lag zero and a constant can remain. The argument uses no equal-time reading and allows a different operator at the reflected end whenever the proposed pairing promises nonnegative spectral weights.

This conclusion needs the indicated lags within the repeating record. It covers neither fresh choices between samples nor arbitrary accumulating memory, lag-dependent selection or signed spectral weights. It tests positive transfer on this funded intake clock. Real-time oscillations remain possible. No physical energy follows.

Run `python3 -IBS check.py` from this directory.
