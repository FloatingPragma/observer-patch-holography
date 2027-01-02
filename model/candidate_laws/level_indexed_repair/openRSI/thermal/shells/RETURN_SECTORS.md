# Can the same free clock show the receipt sector on both grants?

**2a and 2b · OW-26/27 · bounded Level 202 opening 1486.** A free three-level copy of the [native dial](../../../SPEC.md#observer-notebooks-and-agreement) at each of 19 and 40 is incompatible with the exact square-root ratios on two purchases of each of two grants. This uses only the matched outer intervals. It allows arbitrary windings and assigns no price to a payment. Under an extra repetition test, even **311 occupied energies** at each station are insufficient. The native dial itself advances on a receipt.

[Seven histories](seven.json.gz) · [Exact replay](return_sectors.py) · [A separate test with assigned prices](FREE_SECTOR.md) · [Period comparison](WHOLE_HOLD.md)

## One return at each station

Use rows 1 and 4 of the [seven purchases](SEVEN_PLAN.md) separately at either priority. Keep command, route and shift zero, thresholds 113 and 118. From first clearance repeat the chosen grant without resetting. Observer 19 receives 198 payments per purchase on both rows. Observer 40 receives 150 then 144 respectively. Each receipt advances the sector by one modulo three. Both stations end each purchase in the same sector as at first clearance.

Take the interval from the last receipt of purchase one to the last of purchase two, or through purchase $K+1$ for the same K on both rows. Write $T_{u,j}$ for its proper duration at station u on row j. Require only the following double ratio, as when a fixed gain multiplies the square root of the receipt ratio on matched blocks.

```math
Z=\frac{T_{19,4}T_{40,1}}{T_{19,1}T_{40,4}}
  =\sqrt{150/144}=\sqrt{25/24}.
```

Use independent copies stopped at the receipts. Require one autonomous three-dimensional clock at each station, with a time-independent Hamiltonian fixed there across trials. A fixed detector at the stops must identify each sector with certainty, without arrival information. A receipt triggers a stop only. No readout or reset occurs along the sampled orbit. The stations need not share frequencies, offsets or absolute units.

**Proof.** In one trial the three certain answers occupy three orthogonal rays. The orbit visits all three, so it has nonzero components at three distinct energies. On return to the same sector the ray must return. Each energy difference times T is then an integer multiple of $2\pi\hbar$. The ratio $T_{u,4}/T_{u,1}$ is rational by using the same nonzero difference on both rows. This holds even with different initial phases and detector orientations between rows. Hence Z is rational, a contradiction. Only the two end stops and one intervening visit to each other sector are needed for the sharp test.

**Which endpoints?** These are local intervals. The two last receipts need not be simultaneous. If the comparison instead concerns the laboratory clearance cuts, let $d_1,d_2$ be the local elapsed times from each selected terminal receipt to its corresponding cut. The cut duration is $T+d_2-d_1$. Equal local lags at the two boundaries suffice. Another sufficient test is to stop fresh copies at both cuts and require the same sector there as well as visits to both other sectors in between. This gives the rationality argument directly for the cut duration, including on a single purchase from clearance to clearance. Merely carrying the most recent sector forward to the cut in a notebook cannot supply this test. Unknown differential waits can vary the cut duration without changing either sharp return at the receipts.

## A control with a finite tolerance on the duration ratio

Now require the sector at every receipt, still with sharp answers. Count revolutions of the **orbit ray**, one per least positive return period. There is a least period since the two nonzero energy gaps relative to the lowest have a common return. Every third receipt gives another return to the original ray. The number of revolutions over the four intervals is therefore at least $66K,66K,50K,48K$ respectively in the order 19 row 1, 19 row 4, 40 row 1, 40 row 4.

Let h count the total excess revolutions over those four minima. For $h\le18K$,

```math
Z\ge\frac{50K}{48K+h}.
```

Indeed the two local return periods cancel. The smallest possible numerator uses the two minima. The largest possible denominator puts all the excess on the smaller of its two factors until they coincide. For $K=103$ even $Z\le1.001\sqrt{25/24}$ requires **at least 97 extra revolutions**. Without any extras the prediction is $25/24$. A bound on missed returns needs a separate test of the free orbit, such as resolving its occupied energy differences. The receipt count alone gives no upper bound on h. This control permits error on Z, not on the certainty of the stops.

## Two local bounds suffice even with imperfect sector readings

Use just $K=1$. Let $D_u$ be the energy width of the three-level clock, fixed across the two rows at its station. Write $Y_{u,j}=D_u T_{u,j}/(2\pi\hbar)$, measured in turns of the **widest energy difference**. These turns can differ from returns of the whole ray. Suppose every sector reading has error probability at most $10^{-6}$, simultaneously on fresh copies. If independent local comparisons give

```math
Y_{19,1}\le132.5,\qquad Y_{40,4}\le96.5,
```

then **$Z\gt 1.023$**, excluding even a relative allowance of 0.1 percent above the square-root prediction. The two limits are illustrative, half a turn above the respective values for a three-level Fourier clock advancing one sector per equal gap. A direct check needs the local frequency and a bound on its accumulated turns, including possible wraps. No absolute unit is shared.

**Derivation.** Write $e=10^{-6}$. Pick one visit to each sector. For each of the three measurement effects choose a top eigenprojector $P_j$ of rank one. The top eigenvalues are at least $1-e$, so the sum of all remaining eigenvalues is at most $3e$ by the total trace. At visit j the density matrix $\rho_j$ therefore has weight at least $1-r$ on $P_j$, with $r=e/(1-3e)$. It differs from $P_j$ in trace norm by at most $2\sqrt r$. Indeed project a purification onto that ray and normalize. Its overlap with the original purification is at least $\sqrt{1-r}$, giving this bound for the two pure projectors and hence their reductions.

Moreover $\sum P_j\le I/(1-e)$, so $\sum P_j-I$ is traceless with trace norm at most $4e/(1-e)$ by summing positive eigenvalues. The average of the three visited states thus differs from $I/3$ in trace norm by at most $2\sqrt r+4e/[3(1-e)]$.

For any one gap between adjacent receipts let V be its free evolution. Its expectation is identical anywhere on the orbit by commutation. Since the two answers differ, its modulus is at most $2\sqrt e$ by splitting the overlap of purifications into one detector effect and its complement and using Cauchy–Schwarz. Comparing the average state with $I/3$ now gives

```math
|\operatorname{tr} V|\le6\sqrt e+6\sqrt r+4e/(1-e)<0.013 .
```

If y is the advance in turns of the widest difference over this gap, the two extreme eigenphases sum to a vector of length $2|\cos(\pi y)|$. Thus $\big|2|\cos(\pi y)|-1\big|\lt 0.013$. For $y\le1/2$ the expectation also has modulus at least $\cos(\pi y)$ by the containing arc, a contradiction. From $1/2$ to $2/3$ the derivative of $-2\cos(\pi y)$ exceeds 5. Consequently every gap costs at least $s=2/3-0.003$ turns. The other two intervals include 198 and 150 gaps. Since the local widths cancel,

```math
Z=\frac{Y_{19,4}Y_{40,1}}{Y_{19,1}Y_{40,4}}\ge
\frac{198\cdot150\cdot s^2}{132.5\cdot96.5}>1.023.
```

## Many levels and unknown starting phase

For this stronger test add a stationary assumption. Within each row the chosen receipt positions recur at exactly the same local period P over all $n=104$ purchases. The initial offset can differ for each position. Require the double ratio above for the periods. For the sector alone use the last three receipts of each purchase. Alternatively ask also for the bit indicating an increase of the peer mark since the preceding receipt. The following six positions in each purchase give all six answers on every row under both priorities.

| Station | Sector 0, bit 0 or 1 | Sector 1, bit 0 or 1 | Sector 2, bit 0 or 1 |
|---|---|---|---|
| 19 | 21, 3 | 4, 22 | 2, 71 |
| 40 | 3, 24 | 4, 43 | 2, 5 |

The sector column subtracts the starting sector. Compare **one fixed detector per station across rows**. Use the same input there up to arbitrary free evolution before sampling. Distinct certain labels must give orthogonal vectors. Separate fixed tests on fresh copies for the two components suffice. Purify a mixed input with an idle reference.

**Claim.** At one of the two stations the orbit needs at least $mn$ distinct occupied energies, for $m=3$ or $6$ labels respectively. Thus the bounds are **312** and **624**.

At least one station has irrational $P_4/P_1$. Fix that station. For a row let k be the number of distinct phases $z_E=\exp(-i E P/\hbar)$ on the occupied energies. For any one label, the n repeated stops span dimension $\min(n,k)$. Indeed grouping the initial vector at that stop by common phase gives k nonzero orthogonal vectors. The successive stops multiply them by $1,z_E,\ldots,z_E^{n-1}$, giving a Vandermonde matrix. The m spans on this row are mutually orthogonal. If $k\ge n$ on either row this proves the claim.

Otherwise each single-label span contains every one of its grouped vectors. Choose labels with different answers on rows 1 and 4 and one occupied energy E. The two groups containing E intersect **only at E**. Another common energy would make both periods integer multiples of the same inverse frequency, contrary to irrationality. The grouped vectors then have inner product of modulus equal to the positive weight of E, even with unrelated starting phases due to free evolution. This contradicts orthogonality across rows. The same argument works with different inputs if at some common energy their projected vectors have nonzero inner product. An orthogonal preparation label selecting a different clock can defeat this test.

## Can the binary test be supplied by the rest of the book?

Compare row 4 with row 6 at 19, or row 4 with row 7 at 40. Both endpoint signed books match in full. At the other endpoint even the raw marks agree. At the selected station exactly one mark changes per purchase, receipt 9 at 19 or 7 at 40. The three marks around it change from $(x,x,x+3)$ to $(x,x+3,x+3)$. Hide that middle mark in every purchase and even both complete endpoint records leave a fair choice between the trials unpredictable beyond one half. Retaining the middle mark resolves the choice. This test concerns signed postings, cuts and peer marks at the two endpoints. Other observers, a prior grant label or an independent timer can provide more information.

## Limits of an exact exclusion

Periods recurring at the selected receipts are an extra premise beyond matching whole blocks. A [known assignment](WHOLE_HOLD.md#a-consistent-rate-comparison) respects the marks and gives repeating dates under the square-root comparison. The records do not establish these proper intervals or the autonomous detector.

The large level bound has **no uniform extension to uncertain ratios** with unlimited frequencies. Given any finite strict order fit with repeating local dates and labels, use an m-level cyclic shift every small time step with one basis ray per answer. A time-independent generator exists by choosing eigenphases. Round each local period to a multiple of m steps. In the first period move each chosen date to a nearby step congruent to its label, then repeat. With a sufficiently fine step all strict comparisons survive and the period ratios change arbitrarily little. This control does not preserve an exact irrational double ratio. A noisy physical exclusion needs independent bounds on clock frequencies or missed returns and the readout errors.

Run **python3 -IBS return_sectors.py** to check the labels, the erased-mark comparisons and the turn budget.
