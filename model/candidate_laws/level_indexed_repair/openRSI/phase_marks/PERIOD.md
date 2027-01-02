# What U's longer record costs a passive quantum detector

**2a · OW-03 and OW-30 calibration.** U records whether C paid in the intake containing the named payment. The [short fit](../../experiments/collective_current/phase_transport/half_rate/independent_time/JOB_LADDER.md) has eight levels, a working blank and one grant of extra mean energy on every paid preparation. The later P receipts give a different test. Using P alone, on each bounded Level 202 mounting the exact minimum dimension rises to **18**, or **19** with the energy difference. The minimum on each complete Level 5 mounting is **10** under either condition.

The key prediction is at **P16 on occupied opening 54**. Every minimum P-only model through P15 predicts 0. U records 1 on all four Level 202 mountings. The [exterior P comparison](../../experiments/collective_current/phase_transport/half_rate/independent_time/OUTER_PAYERS.md#time-the-signal-from-outside) still repeats there. A model allowing a larger space can pass. The clock and passive detector assumptions below matter.

## What was compared

Use the [original releases](../../experiments/collective_current/phase_transport/half_rate/independent_time/caught_signal.json.gz), six openings, each occupied and vacant, at six mountings. Keep every arm. At each mounting require one autonomous unitary evolution and one binary effect, allowing a different preparation on each arm. Take the specified bits to be certain at their sample times. Reading on untouched copies suffices. A sequential realization must reproduce those same marginals. All degrees of freedom used to keep time or select a response are counted. No input naming the opening or sample number arrives at the detector. This is a hypothesis about an effective description.

Start at P5. Assign the same proper interval T whenever the signed exterior P path repeats with its full contact groups and two earlier local turns. Stop at the first interval where this comparison fails or is unavailable. Count the start of that interval as the last reading. This uses repeatability as a premise. It makes no identification of service order with elapsed time.

| U's arm | Opening | Level 202, last P | Level 5, last P |
|---|---|---:|---:|
| Occupied A | 1, 12 | 21 | 12 |
| Occupied B | 54, 71, 84 | 21 | 12 |
| Occupied quiet | 3 | 21 | 12 |
| Working blank | 1, 12, 3 | 15 | 9 |
| Working blank | 54, 71, 84 | 16 | 10 |

The [replay](period.py) checks 48 Level 202 arms and 24 Level 5 arms. For the P readings alone, quiet and blank give only ones. The two active words through the last matching comparison are

| Level | A | B |
|---|---|---|
| 202 | `10101010111111111` | `01010101111111111` |
| 5 | `10111111` | `01011111` |

If the price is imposed, require the occupied preparations to have mean excitation energy one grant higher than the blank. Use the common grant $\pi\alpha/T$ with action unit $\alpha$ as in the [short energy test](ENERGY.md). This leaves the absolute mean of the working blank free. The model taking that grant for the **entire** energy has a different bound.

## A finite word fixes three minima

Let $\Delta$ be the interval actually used, T for P alone. Let p be the least positive integer such that $w_{j+p}=w_j$ whenever both indices lie in the record. The length itself is permitted. A single word under passive sampling has the following sharp minima.

| Quantity | Minimum |
|---|---:|
| Dimension | $p$ |
| Mean energy above ground | $\pi(1-1/p)\alpha/\Delta$ |
| Width of the occupied energy spectrum | $2\pi(1-1/p)\alpha/\Delta$ |

For every $1\le d<p$ there is a pair of opposite bits separated by d steps. The corresponding preparations have orthogonal supports, since a fixed effect gives opposite certain answers. Undo the common earlier time. The first p translates are therefore pairwise orthogonal. In particular for $x=(H-E_0)\Delta/\alpha$ in the initial spectral probability measure, $\langle e^{idx}\rangle=0$ for these d. This works also for mixed preparations. No return of the physical preparation at p is assumed.

Here is a finite proof of the mean bound, related to the [Margolus–Levitin clock bound](https://arxiv.org/abs/quant-ph/9710043). The case $p=1$ is immediate. Interpolate the function $x$ by a real trigonometric polynomial h of degree at most $p-1$ at $x_j=2\pi j/p$, $0\le j<p$. Also set $h'(x_j)=1$ at all **nonzero** nodes. These $2p-1$ conditions are independent. A homogeneous solution would have at least $2p-1$ zeros with multiplicity in one period, exceeding the degree bound of $2p-2$ obtained by multiplying by $e^{i(p-1)x}$.

Write $D=x-h(x)$. Its derivative has the $p-1$ prescribed zeros and by Rolle's theorem another $p-1$ between successive nodes. Its mean is one, so it is nonzero as a polynomial and these exhaust its zeros, all simple. There is no additional zero of D after the last node through $2\pi$, or between nodes, by Rolle's theorem again. Since $D(2\pi)=2\pi$ and the interior nodes are double zeros, $D\ge0$ throughout. Further turns only add $2\pi$. The vanishing moments give
$$
 \langle x\rangle\ge\langle h\rangle
 =\frac1p\sum_{j=0}^{p-1}h(x_j)=\pi(1-1/p).
$$
Reflect about the upper spectral edge and apply the same argument to the distance below it. Adding the two bounds gives the width, taking the lower edge of the occupied support as origin.

**Attainment.** Use the p equally spaced phases $x_j$ with uniform weight. Evolution by one step shifts an orthonormal Fourier basis cyclically. Set the detector diagonal in that basis with the first p bits as labels. This attains all three minima. Equality in the mean requires precisely those phases with no additional turns and the moments force uniform weights.

**Errors.** With failure probability at most e at each specified mark, let $\rho_i$ denote the first p translates. For every pair use the effect M at a distinguishing shift, conjugated back to that pair. Insert $M+(I-M)$ between their positive square roots. The Hilbert–Schmidt norm of each term is at most $\sqrt e$ by factoring through the square root of the effect or its complement. Hence $\operatorname{tr}(\rho_i\rho_j)\le4e$. Apply the trace-rank inequality to their sum to get
$$
 d\ge\frac{p}{1+4e(p-1)} .
$$
B through P15 has $p=11$, so $e<3/320$ still excludes eight dimensions, independently of S dates. Through P21 B has $p=17$. Its exact mean cost is at least $16\pi\alpha/(17T)$ and its spectral width at least twice that.

## Exact common dimensions and the reserved payment

Index each word from zero at P5. Write $A_i$ for the translate of A by i steps. Two translates, even from different preparations, have orthogonal supports if some common shift gives opposite recorded bits. The shift can be negative by unitarity. No physical reversal of a record is required.

| Data used | No energy condition | One-grant difference |
|---|---:|---:|
| 202 through P15 | 12 | 13 |
| Add P16 on occupied 54 | 13 | 14 |
| 202 through each last matching P | 18 | 19 |
| 5 through each last matching P | 10 | 10 |

**Why P16 matters.** First stop all Level 202 arms at P15. The eleven translates $B_0,\ldots,B_{10}$ require eleven dimensions. Quiet and blank at shift 4 are orthogonal to all of them. Indeed B has zeros at 0, 2, 4 and 6. For each translated B choose a zero whose corresponding quiet index is in the window. The same assertion holds at shift 5. If the two quiet means differ their supports together require at least two dimensions since trace-one operators supported on the same ray coincide.

At either minimum every B support has dimension one. The quiet span at shifts 4 and 5 exhausts the same orthogonal complement. One step maps it onto itself, leaving the eleven-dimensional active space invariant. Then $B_{11}$ must be orthogonal to $B_1,\ldots,B_{10}$ within that space. It lies on $B_0$, predicting **0 at P16**. We recorded the P16 predictions for opening 54 before extending this readout of the existing archive. This was a retrospective check, with the earlier loss of periodicity already known.

**Observed.** U records **1** on all four Level 202 mountings. The exterior P comparison still matches. Appending this bit raises the least period of B to 12. At the last matching P cut the least period is 17. The quiet comparisons work again using shifts 5 and 10 respectively, with the longer blank on 54 for the final cut. The replay verifies every separation.

**Upper bounds on Level 202.** At each cut extend A with ones to length 11, 12 or 17. Play it on one cycle. Starting one step later gives B. Add a stationary level reading 1 for quiet and blank. With a work difference use two stationary levels instead, at 0 for blank and $\pi\alpha/T$ for quiet. Raise each energy of the active length-p cycle by $\pi\alpha/(pT)$ to give it the same mean as quiet.

**Why Level 5 is different.** Use $A_1,\ldots,A_7,B_0,B_1$ and quiet at shift 6. These ten supports are pairwise orthogonal. Take the nine-cycle `101111110` for A, beginning B at shift 8. Add a ray Q reading 1 at every full step. The shorter blank window needs at most six ones. A work difference is possible in these same ten dimensions.

In units of $\pi\alpha/T$ put energies $2+2j/9$ on Fourier modes $j=1,\dots,8$. On Q and the uniform Fourier mode use the matrix with all four entries 3. Its eigenvalues 0 and 6 make a full step the identity there. Q can evolve between readings. The cycle advances by one. Every phase vector and Q have mean 3. For blank use $(Q-|2\rangle)/\sqrt2$ with $|2\rangle$ the cycle vector at index 2. The cross matrix element is $3/\sqrt9=1$, giving mean 2. The detector gives 1 on the six available steps.

## What adding half steps would change

Assume additionally that S always falls exactly halfway through a period. Compare through P15 and S15 on Level 202. The active words are
$$
 A=1100110011001100101010,\qquad B=0011001100110010101010 .
$$
The quiet and blank words repeat 10. The 24 translates $A_0,\ldots,A_{21},B_{20},B_{21}$ are mutually distinguishable. Quiet at shifts 8 and 9 is distinguishable from them and from the other shift, with blank sharing each quiet word. This gives **26 dimensions**, or **28** with the work difference. The active cycle A followed by 10 has length 24 and gives B starting at shift 2. A two-phase quiet cycle gives the remaining words.

At either minimum the quiet spaces at 8 and 9 fill the same complement as those at 9 and 10, so it is invariant. Compare $B_{22}$ with the active translates by shifting back to earlier bits on both records. Only $A_0$ can overlap. Thus $B_{22}$ lies on $A_0$ and $B_{23}$ on $A_1$. This predicts **1 at P16** and also **1 at S16**.

The next bit S16 came with the same archival check. U records **0**. Only the first prediction was reserved in advance. Including both bits forces **28 or 30** dimensions under midpoint sampling. Use $A_0,\ldots,A_{21},B_{20},\ldots,B_{23}$ and quiet shifts 10 and 11. A followed by 1010, with B again beginning at shift 2, attains the active cost of 26.

If applied to the complete Level 5 records through S11 on paid arms and through S10 on the longer blank, the same **additional** timing assumption gives 17 or 19 dimensions. The words are A = `11001010101010` and B = `00110010101010`. Use $A_0,\ldots,A_{12},B_0,B_1$ and quiet shifts 9 and 10. The active cycle A followed by 0 gives B from shift 13.

For any of these half-step constructions choose blank energies 0 and 2 and paid quiet energies 1 and 3 in units of $\pi\alpha/T$ when the work difference is required. On the length-p active cycle choose $(2+4j)/p$ for $0\le j<p$. Its mean is 2. Thus **any finite occupied word** can fit a one-grant difference above a periodic working blank by allocating its own cycle if needed. A common detector can be the direct sum over those cycles. The bill alone gives no upper bound on dimension. At the sample times the cycles also admit classical descriptions.

**Clock control.** On the larger [direct archive](../../experiments/collective_current/phase_transport/half_rate/independent_time/passive.json.gz), occupied 54 agrees with the actual captured release on every retained worker book at each Level 202 mounting. Using the additional books, the [sixteen-passage comparison from P to S](../../experiments/collective_current/phase_transport/half_rate/independent_time/EXTERIOR_CHANGE.md#time-two-marks-from-outside) matches from 5 through 11. It no longer supplies that match at 12. Even matching would not determine a midpoint without a duration calibration. The S16 result constrains the combined timing and detector assumptions. The P16 exclusion used no S timing at all.

**Scope for [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/).** Like the [reversible memory test](../../openwave/clock_response/paired/DIMENSION.md), this bounds the dimension needed by a specified observer task. The present test uses one binary question on a finite clock sequence. It establishes no cosmological horizon, area law or unitary coupling to exterior degrees of freedom.

Run **python3 -IBS period.py**. These are minimum costs for reproducing the specified observer readings under passive sampling. They leave the microscopic origin of the signal and outcome probabilities open.
