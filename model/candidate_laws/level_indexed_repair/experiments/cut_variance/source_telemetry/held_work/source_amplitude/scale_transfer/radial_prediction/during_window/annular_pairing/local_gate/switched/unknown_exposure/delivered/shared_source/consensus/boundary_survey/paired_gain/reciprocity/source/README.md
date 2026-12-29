# What can the rim infer about paid interior sources?

Observer 95 distinguishes payments launched at 4 from payments launched at 43 using only its own count and the known total dose. The contact graph selects 95 before any counts enter the test. The registered real-interval test separates the sources at 21 launches for every starting door orientation. Integer count intervals already separate them at 19. On mixed runs, 95 detects that **both** candidate sources contributed. With the [other observers’ local door remainders](phase/README.md), both amounts can be read exactly even when both sources withhold their books.

| Known dose, one of the two sources active | Predicted count at 95 from 4 | Observed from 4 | Predicted from 43 | Observed from 43 |
|---|---:|---:|---:|---:|
| 21 | 0–2 | 0 or 1 | 3–5 | 4 |
| 48 | 0–3 | 1 or 2 | 8–10 | 9 |
| 96 | 2–4 | 3 | 18–20 | 18 or 19 |

Each row uses both timing arms and all sixteen placements of bounded Level 202 opening 1500. The three doses are nested prefixes at each setting. The launches at 4 and 43 fund additional probes after the science report. The supplied apparatus includes a known contact cut, paid launch dose, passive catchers, ordinary rotating doors, and the restriction to the two candidate homes. [Held source counts, exact bounds and rank checks](readings.json) · [Earlier paid first-exit surveys](../../README.md)

**Hidden split, tested on one bank.** On each annular placement 10 and 11, fund 48 units at each home. Try the two sources in blocks and again alternating the launches on a fresh continuation. Every one of the four surveys delivers 96 units, and 95 counts 11 local receipts between its funding marks. The theorem below uses just those two numbers to put the dose launched at 43 between **39 and 58**. Both pure-source explanations are thereby excluded on the specified support. The remaining uncertainty includes the actual 48. All forty catcher totals agree between orders at each placement. The ordered local words at 45 and 47 distinguish the two orders. [New source preparations](PLAN.md) · [Paid terminal books](books.json.gz)

### Why a finite count has a guaranteed error

Give 95 boundary value one, every other catcher zero, and every interior home the mean of its three neighbours. Call these values $h$. Along any paid trajectory, changes of $h$ telescope from the starting home to the purchased exit. At each interior home a complete turn through its three doors has zero sum. One remaining issue contributes at most the largest absolute neighbour difference there. Two contribute the negative of the missing third, with the same bound. Therefore for any fresh doses $s_x$, count $Z$ at 95, and any initial door phases,

$$
\left|Z-\sum_x s_xh_x\right|\le D,\qquad D=\sum_{x\text{ inside}}\max_{v\sim x}|h_v-h_x|.
$$

This uses one continuous history, so the error is bounded once for the whole mixed series. Integer matrices on the enrolled graph give $h_4=0.03263837909$, $h_{43}=0.19432291908$ and $D=1.62646444481$. Among the forty individual receivers and the enrolled positive-difference aperture, 95 minimizes the first integer dose with $N(h_{43}-h_4)>2D$. It is 21 for 95. For a known total $N$ split between these homes, insert $Np_4+s_{43}(p_{43}-p_4)$ in the inequality, with $p=h$, and round the ends inward to whole units. These are bounds on actual counts. No event probability or ensemble sampling error was fitted.

### What an unrestricted source can hide

Let $L=3I-\mathrm{Adj}$ on the 145 interior homes and $B_{hg}=1$ when home $h$ contacts gate $g$. The ideal first-exit count profile for a load $s$ is $Ks$ with $K=B^TL^{-1}$. The harmonic calculation above gives its exact rational coefficients. It describes the limiting response after normalization and gives exact counts on suitably scaled full-turn preparations, by the [integer exposure theorem](../README.md). Ordinary short exposures generally retain a residual. Adding the forty measured exit counts gives the total launched amount exactly at *every* completed open exposure.

| Prior about the source | What the exact transfer profile identifies |
|---|---|
| Arbitrary load on the 145 homes | 35 independent linear readings; nullity 110. Among linear readings depending only on totals in contact shells, only the total dose and its multiples are determined. |
| Equal load at each home within a shell about 0 | Seven independent totals. Each of shells 3 through 8 is determined, as is the pooled dose in shells 0–2. Splitting that pool among its three shells is unidentifiable. |
| Only 4 and 43 may supply units | Two independent source amounts in the ideal response. Finite observer counts provide the intervals tested above. |

**Exact rank.** Every inside home connects to the boundary, so $L$ is invertible. The reader verifies all 40 harmonic equations at every home with integers and finds rank 35 for $B$ by rational elimination. Hence the site map has rank 35. A recoverable linear functional of arbitrary site loads has weights $L^{-1}By$ for some boundary vector $y$. Such weights are harmonic at every inside home without a boundary contact. If their values depend only on unweighted graph shell, averaging at the centre forces the first-shell value to equal the central one. Inductively a home with an outward neighbour in shell $k+1$ forces its value to agree with the common value through shell $k$. The reader checks these hypotheses through shell 8. Thus a shell indicator alone cannot be recovered over unrestricted loads, even allowing arbitrary nonnegative integer preparations by scaling and splitting a rational kernel vector.

For uniform-per-shell loads the shell sizes are $(1,3,6,10,15,20,25,30,35)$. Form one column of gate counts per shell by summing the site columns. The first and second shell columns equal three and six times the central column. The central column and the six outer columns have full rank seven even on only receivers **45, 47, 91, 93, 153, 155 and 203**. This proves the second row without estimating radial coefficients from the observed counts. Some side information, including the assignment of physical radius, would still be needed to interpret these contact shells geometrically.

**Small indistinguishable loads.** Three arrivals prepared at 0 and one at each of 3, 5 and 7 give identical complete terminal word streams at all forty catchers on both tested placements. Six at 0 and one at each of 8, 10, 12, 14, 16 and 18 also agree. These equalities of the observed streams are direct results on the two enrolled starts. For the three-unit example, sending three issues from the centre rotates it back to its original door and delivers one to each neighbour. The quantities here count donated and received work units. Linking them to gravitating energy, a galaxy's radial distribution, motion or lensing would require a separate measured implication.

[Checked residual and dose inequalities](SourceBounds.lean)

Run `python3 -ISB read.py` for rational elimination, harmonic residual bounds, the archived single-source series and the new mixtures. Run `python3 -IB acquire.py` with the simulator dependencies to remount the twelve preparations.
