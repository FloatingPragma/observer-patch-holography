# Can 10 check the source using only changes in its signed book?

**2a and 2b · OW-26 source calibration.** Observer 10 can identify a rare event after every grant label has been erased. A bound on the energy needed to reproduce the **real pair differences** then needs neither a thermal preparation nor imaginary correlations. It still needs a limit on the size and range of the apparatus. A source in its ground state passes every pair test below if the size limit is dropped.

[Signed books](cycles.json.gz) · [Acquisition](acquire.py) · [Replay](real_cost.py) · [Four crossings and release prediction](SOURCE_WINDOWS.md)

## What 10 and 40 can check

Use bounded Level 202 opening 1486, shift, route and command zero, thresholds 113 and 118, both intake priorities. Give 10 and 3 one unit each after clearance, forty times. At 10 mark a payment to 3 when the immediately preceding signed entry is a receipt from 3. The two entries must be adjacent. This says nothing about which unit paid for the return.

On **either** priority the hits are payments **7 and 46**, signed entries **10 and 68**. Command one gives none. The [other funding schedules](ANYTIME.md) that preserve the signed words can change the first payment after a grant. They cannot change this test. Funding can still control the pace.

Use one counter. Across both recorded turns, for each gap from 1 to $n-1$ exactly two of the first n starts give different bits. Counting each start once gives half the mean squared change $1/n$. This is a choice of weights. It supplies no probability of a random start. Matching transfers through 23 by directed ordinal gives the following counts inside 40's [receipt intervals](SOURCE_WINDOWS.md#four-measured-intervals).

| Counter at 10 | n | 1 to 4 | 4 to 7 | 7 to 10 | 10 to 12 |
|---|---:|---:|---:|---:|---:|
| Payments | 39 | 20 | 17 | 20 | 11 |
| Signed entries | 58 | 29 | 25 | 29 | 16 |

## The comparison still needed

On matched copies test one Hermitian reading A of spectral width at most one. Use one autonomous generator $H\ge0$ with ground zero, with at most d **distinct energies** including the timing, memory, funding and control used. Their multiplicities can be arbitrary. For preparation $\rho$ let $E=\operatorname{Tr}\rho H$ and $A_i=e^{iHt_i/\hbar}Ae^{-iHt_i/\hbar}$. At the m physical dates in each window require
$$
D_{ij}=\tfrac12\operatorname{Tr}\rho(A_i-A_j)^2,\qquad
|nD_{ij}-1|\le\delta\quad(i\ne j).
$$
Use a common undisturbed preparation and reproducible dates for the pairs. No equal gaps are required. The laboratory must establish that the sampled differences describe these same windows. Counting entries alone supplies neither dates nor this operator comparison.

For a sharp binary test with the Lüders update, **twice D is the chance of a mismatch**. On each copy make just the chosen pair of measurements. For the earlier projector P and later Q, the mismatch operator is $P(I-Q)P+(I-P)Q(I-P)=(P-Q)^2$. This equality even allows incompatible questions. A general scalar fit below does not certify that instrument.

## Prediction

Let $\tau$ be the span of the m dates, $r=(m-2d+1)_+$ and $\kappa=0.73$. Then
$$
\frac{E\tau}{\hbar}\ge
b_m=\frac{4\left(r-\delta\sqrt{r(m-r)(m-1)}\right)_+}
{2\lfloor m/2\rfloor\,n\kappa}.
$$

**Proof.** Shift A by its spectral midpoint, leaving D unchanged and $\|A\|\le1/2$. Set the origin at a median date, transporting $\rho$ by the same free evolution. This preserves E even for a nonstationary preparation. Write
$$
V_i=A_i\sqrt\rho,\qquad U_i=e^{iHt_i/\hbar} A\sqrt\rho .
$$
Take the real Hilbert–Schmidt inner product. Across dates the U columns use only the constant and the sine and cosine at each nonzero level frequency. Choose a real orthogonal projector L of rank r annihilating those date vectors. In particular $L\mathbf1=0$. With K the real Gram matrix of V, the identity $D_{ij}=(K_{ii}+K_{jj})/2-K_{ij}$ gives
$$
\operatorname{tr}(LK)=-\operatorname{tr}(LD)
\ \ge\ \frac{r-\delta\sqrt{r(m-r)(m-1)}}n .
$$
Indeed the off-diagonal squares of L sum to at most $r-r^2/m$. Apply Cauchy–Schwarz to the off-diagonal errors.

Projecting kills U, so the same trace is at most
$$
\sum_i\|V_i-U_i\|_{\rm HS}^2
\le \tfrac14\sum_i\|(e^{-iHt_i/\hbar}-I)\sqrt\rho\|_{\rm HS}^2
\le \frac{\kappa E}{2\hbar}\sum_i |t_i|.
$$
Use $1-\cos x\le\kappa|x|$. On the first turn the interior minimum of $\kappa x-1+\cos x$ occurs at $\pi-\arcsin\kappa>2.32$ and is positive since $2.32\kappa-1>\sqrt{1-\kappa^2}$. Later turns add $2\pi\kappa$. Pairing the earliest and latest dates inward gives $\sum_i|t_i|\le\lfloor m/2\rfloor\tau$, proving the claim.

## What would 19 measure?

Keep the [independent gravity premises](SOURCE_WINDOWS.md#from-40s-readings-to-a-release-at-19) on the unperturbed source. In light-speed units let T run from 40's first to twelfth receipt, X be the radial crossing duration, and g the local inward acceleration at release measured by 19. Require the same stationary comparison to 40's units, no shortcuts, the optical pilot and spherical balance, and energy coverage by the weighed source with fraction $\eta>0$. Then $T\ge8X+\sum\tau$ and $gX^2\ge2\eta G_{\rm N}E/3$. Maximizing $X^2(T-8X)$ gives
$$
\frac{gT^3}{\eta G_{\rm N}\hbar}\ge288\sum b_m.
$$

| Counter | Assumed d at most | Strict lower bound, exact | Strict lower bound, 0.3% relative error |
|---|---:|---:|---:|
| Payments | 7 | 38.44 | 37.71 |
| Payments | 10 | 4.04 | 3.81 |
| Signed entries | 9 | 32.39 | 31.75 |

These are alternative predictions. No bound uses a release reading as input. The [scorecard](../../SCORECARD.md) still needs the physical comparison, independent size and range limits, and the gravity premises for OW-26. The book establishes the event and the ordered enclosures.

## Why size matters

**Small scalar examples.** For equally spaced dates with step $\Delta$, use energies in units $2\pi\hbar/(n\Delta)$ and the maximally mixed preparation. For n = 39 take levels $(0,1,2,4,13,18,33)$. For n = 58 take $(0,1,2,3,7,21,33,37,50)$. Each set covers every nonzero residue by differences. For one edge per residue up to sign, assign symmetric entries of A with squared magnitude $d/n^2$, halved for the self-opposite residue. Other entries vanish. The correlation has weight $1/n^2$ at each nonzero residue, hence $D_{ij}=1/n$ for distinct positions. The squared width is at most $4\operatorname{tr}A^2=4d(n-1)/n^2<1$.

These counts of distinct energies are minimal for the full exact n-position scalar table. Subtracting row and column means from $-D$ and adding its grand mean gives the centered Gram matrix $(I-\mathbf1\mathbf1^*/n)/n$ of rank $n-1$. After removing the constant, each unordered pair of energies contributes at most two real date vectors, so $d(d-1)\ge n-1$. A minimum gives **no upper bound** on the actual apparatus. These examples fit moments alone.

**Zero energy control.** Instead take levels $0,\ldots,n-1$ in the same units and prepare the ground state. Project onto the uniform ray. Its n translates form an orthonormal basis and each has hit probability $1/n$. Every distinct pair therefore has mismatch probability $2/n$ while the unmeasured source has $E=0$. A first measurement can supply energy. This control passes even the binary pair comparison in isolation.

Run `python3 -IBS real_cost.py` here to check the archive, residue sets and rational bounds.
