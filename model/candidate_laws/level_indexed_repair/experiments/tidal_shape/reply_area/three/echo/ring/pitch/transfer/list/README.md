# Can 8 distinguish a record from its reversal?

**2a · Observer 8, bounded Level 202.** Yes, statistically. Adding fresh payments breaks the [previous repetition argument](../README.md). At one choice of sampling interval the first five exact stationary correlations pass the positive transfer tests. Pairs of outcomes occur at unequal rates in the two orders when the door names are held fixed. Longer correlations exclude positive transfer even for this single signed reading.

[Plan](PLAN.md) · [List generator](panel.py) · [Native books](records.json.gz) · [Acquisition](run.py) · [Reader](check.py) · [Exact follow-up](stationary.py)

[Replay the two grant frequencies](https://ldc.floatingpragma.ai/?view=openwave&experiment=fresh-returns)

## Withheld lists

Take the [seven workers](../../README.md) at opening 1486. Before each service of 23 the laboratory gives it one additional unit with probability $1/q$ according to a list withheld from 8. The laboratory supplies the lists and the timing of its grants. Observer 8 needs only the ordered receipts in its own book. Each mark at 8 contains one receipt from 19. Write $D$ for receipts from 21 minus those from 3, $Y_t=D_t+D_{t+1}$, and $C_k$ for the mean of $Y_tY_{t+k}$ over all starts from mark 65 that fit. Reflection reverses intake order and keeps the door names.

The fixed panel has 384 pseudorandom lists. Each of eight openings and two chances has 16 lists of 1,100 marks. Opening 0 is unmodified and also has 64 fresh lists of 4,400 marks per chance. Both receipt priorities give identical readings, and reversing service traversal preserves each book. These controls add no statistical trials. The digest of the fixed lists is `bfc1fdd88ce1abf08f52d77a7371ababb8d0719359eca3ac8dc4e17b16ab3824`.

| Chance | Short $C_{40}$ range | Short $C_{80}$ range | Long $C_{40}$ | Long $C_{80}$ |
|---|---:|---:|---:|---:|
| 1/2 | −0.241 to −0.093 | +0.038 to +0.136 | −0.1472 ± 0.0029 | +0.0533 ± 0.0036 |
| 1/4 | −0.021 to +0.009 | −0.163 to −0.060 | −0.0138 ± 0.0028 | −0.0798 ± 0.0032 |

All eight sign changes at 80 were predicted. The weakest half-chance positive mean is only 2.30 standard errors above zero. Errors here use the variation across lists. The quarter-chance reading at 40 is small but measurably negative in the long panel. Its finite ensemble mean is −0.00812.

At stride 80 take $H_{ij}=C_{80(i+j)}$ and $K_{ij}=C_{80(i+j+1)}$ starting at zero. At half chance, the measured two by two $H,K,H-K$ all pass in 5/8 short panels. The determinant of $K$ is negative in openings 0, 2 and 4 and in the long panel. Adding the three by three $H$ leaves 3/8 short panels. Estimated signs of nearly singular matrices are unreliable.

## Two follow-ups after reading the books

**Order.** Let $A_k$ be the frequency of $(0,-1)$ minus that of $(-1,0)$ in $(Y_t,Y_{t+k})$. Reversal symmetry requires zero. At half chance the long books give $A_1=-0.03946\pm0.00041$. The exact expectation for that finite window is −0.03908 under independent grants. At lag 80 the observed difference is only $+0.00091\pm0.00046$. Exact averaging gives +0.000450. Even if we make the preparation stationary, the difference at 80 remains nonzero for all eight openings at both chances.

**Longer tests.** For an exactly stationary preparation draw a uniform number of initial unassisted marks from 64 through 103, then run six independent grant decisions before measuring. This samples the original 40-cycle uniformly and reaches invariant weights in at most six updates. The fixed-opening trials above use no such random prefix. At half chance the exact stationary $H,K,H-K$ pass through lag three in all eight classes. The three by three $H$ and the shifted difference also pass through lag four. Nevertheless a leading determinant is strictly negative in each class.

| Opening | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Matrix and size | K12 | K13 | K15 | K14 | K15 | K13 | K13 | H10 |
| Last sample lag used | 23 | 25 | 29 | 27 | 29 | 25 | 25 | 18 |

For any nonnegative mixture of nonnegative rates, both matrices are Gram matrices of powers of the transfer eigenvalue, with an extra factor of that eigenvalue for $K$. These exact negatives rule out that interpretation. No finite sample precision is assumed for those determinants.

**Why finite counting suffices.** At each service each neighbour can pay a worker at most once. Worker 23 has two neighbours and at most one grant. Apart from 19, everyone clears all excess each turn. Worker 8 pays 19 at least once per three marks, so $3N-\lfloor(N-1)/3\rfloor$ initial units suffice at 19 for $N$ marks. The deposits cover both windows and the longer determinant tests with 12,000. Thus six door positions and the three pending excess counts determine the next reading and both grant successors. Weight these successors by $q-1,1$ and divide by $q$ per step. The exact replay checks stationarity, computes separate finite-window means and evaluates determinant signs with integer elimination. In the code, multiplying each entry by a common positive factor and scaling row $i$ and column $i$ by $q^{80i}$ clears the denominators without changing a determinant sign. The result concerns this funded reading and reflection. Decaying oscillations and driven transport remain possible. It yields no physical mass or clock rate.

Run `python3 -IBS check.py` for the readings and independent replay of all seven books, `python3 -IBS stationary.py` for exact averaging and `python3 -IB run.py` with simulation dependencies to repeat all native acquisitions. The archive stores 8's books and a digest over all seven workers for each panel.

[A different detector](click/README.md) does pass the positive transfer tests at stride 80 and gives a readable phase.
