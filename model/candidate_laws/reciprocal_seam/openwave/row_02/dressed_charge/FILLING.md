# Can the alternating charge band be filled?

**At the central contact of an eight-site arm, two lowers finish on the same side with probability 0.403928 at unit exchange gain.** Two independent copies of the one-lower operator with the same exclusion and end costs predict 0.261977. At half gain the order reverses. Filling the whole lower band also fails a stationary return test. These are tests of a particular independent-carrier interpretation. They allow interacting matter and leave the one-lower reading intact.

[Source and enrolled contacts](alternating_source.py) · [Calculation](band_filling.py) · [Independent checks](test_band_filling.py)

## One source, different numbers of mobile lowers

Use the [Level 4 replica](alternating_source.py) of `20261203-electric-seams-v1`, seed 2026120113. Its manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal and enrollment identify the strict write at **2661–2663**. Keep the $U,L$ output, probability $1/2$ over both collars. Initial fields, additional stocks, path and branch shutters, clocks, pulses and coherent readouts are supplied. All probabilities below are forecasts.

Use even lengths $m=8,12,16$ and number sites, cuts and ranks **from zero**. At the start every inner even site $i=2,4,\ldots,m-2$ has a branch with $L$ followed by two colours. Swap the first branch stock with the path's $U$ at selected sites and close those gates. Each such switch sends a lower onto the path and raises that branch's net support by three thirds. The [replay](band_filling.py) applies the native swaps and checks every electric reading. The total inventories stay fixed.

Keep all internal path swaps on at [simultaneous release](RELEASE.md), gain $J$, with c4 electric cost $F^2/36$ for each tree link in thirds. The common side costs within each preparation drop out of its return probability. Use the neutral calibration of $1/3$ per comparison on 2661's continuing clock. For positions $x_0<\cdots<x_{n-1}$ of the mobile lowers put
$$
b_j=1+(j\bmod2),\quad B_j=b_j+3a_j,\quad
k_j=\#\{r:x_r\le j\},\qquad F_j=B_j-3k_j,
$$
where $a_j$ counts switched branches through site $j$. $F_j$ is read towards $j+1$. The reverse reading has the opposite sign.

## A collision from a sharp launch

At $m=8$ switch site 4 only. Route the initial lower from 1 through 2 to 3 by two full swaps. Isolate the pulses from the dwell. The sharp preparation makes pulse phases immaterial. Release for **15 comparisons**. At owners 3736 and 3760 read cut 3 in both directions. The reading towards 3760 is $-1$ for one lower on each side, $2$ for both on the right and $-4$ for both on the left. Retain all three outcomes.

| $J$ | Either same-side outcome | Add $J$ at contact | Independent with end costs |
|---:|---:|---:|---:|
| 1 | 0.403928 | 0.209287 | 0.261977 |
| 1/2 | 0.246004 | 0.269851 | 0.304474 |

The middle control cancels only the attractive diagonal of adjacent lowers. It preserves the electric readings, exchanges, charge symmetry and routing. The last column uses two copies of the staggered hopping operator below, with the original end corrections and no interaction. All forbid double occupancy. The same-side probability depends on electric work and contact work. This comparison selects no particle statistics. Across six independent panels of 65,536 sharp launches each, a simultaneous 99% Hoeffding allowance for the six frequencies is $\sqrt{\log(1200)/(2\cdot65536)}<0.008$. An independent repeat outside these allowances would challenge the corresponding forecast.

The 28-word calculation propagates the sharp input with a degree-112 Taylor polynomial in $-5iH$, retaining integer numerators with denominator $72^{112}112!$. The remainder in vector norm is at most $q=(5\max_i\sum_j|H_{ij}|)^{113}/113!$ by the scalar integral remainder on the real spectrum. The replay verifies $(2+q)q<10^{-12}$ for the probability error before display rounding. The [tests](test_band_filling.py) independently enumerate swaps and propagate the free comparison by two one-body columns.

## Why the first band does not repeat

For a single lower with $a_j=0$, moving onto the left of cut $j$ adds $h_j=1/4-b_j/6$ in electric units. Thus $\sum_{j\ge x}h_j=(1+(-1)^x)/24$. For several lowers the exact contribution per cut relative to $B_j^2/36$ is
$$
h_j k_j-\tfrac12 a_j k_j+\tfrac14 k_j(k_j-1).
$$
The last two terms sum over ordered lowers as $\tfrac12\sum_r\sum_{j\ge x_r}(r-a_j)$. If extra positive returns are supplied entirely at the far end, the second lower pays one extra unit for every two sites away from that end. In the switched device the rank correction vanishes wherever $a_j=r$. Two lowers can therefore move on opposite intervals of the same arm. They encounter a different electric slope when both occupy one side. This statement concerns hardware cuts.

Write $T$ for the open path adjacency and use the proposed Dirichlet one-body operator
$$
A=J I+\operatorname{diag}((-1)^i/24)-JT/2 .
$$
Let $A^{[n]}$ act additively on ordered positions, blocking hops onto an occupied site. The exchange term $\tfrac J2(I-S)$ per bond has exactly these off-diagonals. Its diagonal counts unlike bonds, giving $nJ-JN_{\rm adjacent}-JN_{\rm end}/2$, where the counts are adjacent lower pairs and occupied endpoints. Consequently $H-A^{[n]}$ is diagonal with entries
$$
D=\sum_j B_j^2/36+n/24
 +\tfrac12\sum_r\sum_{j\ge x_r}(r-a_j)
 -J N_{\rm adjacent}-\tfrac J2 N_{\rm end}.
$$
The same identity works for arbitrary prescribed cut backgrounds with $a_j=(B_j-b_j)/3$.

**No static background makes the independent filled band stationary.** Take $n=m/2$, even $m\ge8$, $J>0$. The proposed filling uses the $n$ lowest modes of $A$. Pairing the sine modes at $k$ and $m+1-k$ gives energies $J\pm\sqrt{1/24^2+J^2\cos^2(\pi k/(m+1))}$ for $1\le k\le n$. Their lower-mode determinant on the occupied rows is the lowest vector of $A^{[n]}$. Adjacent hops preserve order, so the determinant introduces no extra hopping sign. A large scalar minus $A^{[n]}$ is irreducible and nonnegative. The lowest vector therefore has no zero entries.

For this vector to remain an eigenvector, $D$ must be constant. Move one lower from 2 to 3 with 1 and 4 empty. Compare two configurations, first with site 0 empty, then occupied, placing the other spectators at 5 or farther. Both moves preserve the end and adjacency counts. The increments of $D$ differ by exactly $1/2$ because the moving rank changes by one. This contradicts constancy for every $B_j$. Any one-body boundary or on-site correction contributes identically to the two moves, so the same contradiction applies to any such modified free filling with strictly positive amplitudes.

## Reading the loss of stationarity

Switch every inner even branch. This gives $a_j=\lfloor j/2\rfloor$. On the resulting half-filled word supply a coherent preparation of the determinant, including the electric readings required at each word. Release for **three comparisons**, undo the preparation and count exact returns of the complete sharp word. The ideal return is $|\langle w,e^{-iH}w\rangle|^2$ for the prepared unit vector $w$. The changed diagonal $H-D$ gives one. These pulses are a proposed instrument. The sharp journal alone cannot prepare $w$.

| Sites | Switched, $J=1$ | Switched, $J=1/2$ | Terminal, $J=1$ | Terminal, $J=1/2$ |
|---:|---:|---:|---:|---:|
| 8 | 0.831317 | 0.931356 | 0.859094 | 0.953030 |
| 12 | 0.728741 | 0.884999 | 0.773341 | 0.915434 |
| 16 | 0.636221 | 0.842573 | 0.690032 | 0.874367 |

The separate [terminal control](MEDIUM.md) uses observer 10's A arm in setting $10$ with $U$ blanks and a supplied identical determinant. Its branches give $B_j=1,3,4,6,\ldots$, one extra third at every odd cut relative to the switched source. Use 10's own neutral calibration. These are numerical forecasts from sparse propagation. The diagonal identities are checked with integers for every word. The stationary exclusion follows from the rank argument independently of numerical resolution.

## Reopening one colour

Leave the first colour at 2669 free to swap with site 0 at 2661 during release. Keep all other supports parked. This test applies even with just the original single lower. Put $S$ for the dressed swap, $g=J/2$, and $H_0$ for the generator with that material link closed. Retain its electric energy throughout. Apart from a scalar the released generator is $H_0-gS$. The parked subspace is invariant under $H_0$, while $S$ takes it entirely into the subspace with 2669 no longer holding the colour.

Only one incident arm swap contributes to the commutator with $S$, with norm at most $J$. On this tree the electric change is confined to the opened link. Its squared reading is one of $0,1,9$. Hence $\|[H_0,S]\|\le J+1/4$. For an actual swap involving the single colour the difference is at most $8/36$. Use the conservative bound $1/4$ throughout, since the colour can move away before the link acts again.

In the interaction picture $\|S(s)-S\|\le (J+1/4)s$. Integrating the difference of the two unitary evolutions bounds the error relative to $\exp(igtS)$ by $g(J+1/4)t^2/2$. At $t=1/3$ put $x=g/3$. The probability at 2669 of finding a weak stock instead of the colour is at least
$$
\left(x-x^3/6-g(J+1/4)/18\right)^2.
$$
The parentheses are positive at both gains. The bounds exceed **0.01720** at unit gain and **0.00530** at half gain, against exactly zero when closed. The tests also propagate all 70 parked basis inputs on the eight-site half-filled arm, following the released colour through the full 630-word space. The least singular value of the departure map checks the bound for all their superpositions.

Changing stocks solely within a parked branch preserves its total support and can leave the path readings unchanged. Opening its connection to the path permits leakage even from a sharp one-lower preparation. This rules out carrying the pinned-sector calculation through that release unchanged. It leaves the dispersion of a different dressed carrier open.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.band_filling
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_band_filling.py
```
