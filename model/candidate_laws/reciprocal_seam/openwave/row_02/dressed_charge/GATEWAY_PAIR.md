# Can the negative charge stay at its birth gateway?

**Yes, on a tuned two-cell apparatus.** All five negative inputs have weight $3/16$ in a stationary line reached directly from the birth port. The neutral clock reads 2.99984 to 3.00019 exchange units for one retained excitation and 5.99982 to 6.00019 for two separated ones. Equal contact strengths give zero indefinitely confined weight from the same input. A change of the apparatus halves both readings.

[Calculation and counters](gateway_pair.py) · [Exact subspaces and integer error bounds](test_gateway_pair.py) · [Earlier one-cell exclusion](../compact_selection/README.md) · [Source readings](../catalogue_balance/README.md)

## Two observers instead of one

The earlier one-cell test required a mode with zero amplitude at every gateway, including the forming port. Here A and its actual partner H ask whether a lower can remain in their **union** after opening the seam between them. The other four mouths still have to be quiet. The question changes the region and the apparatus. It leaves the one-cell exclusion intact.

Use `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [Collider appointments](../catalogue_balance/route.json) specify five sharp lower outcomes among fourteen disjoint sources. The public port blocks use the [observer directory](https://ldc.floatingpragma.ai/LSS/data/observer-directory/index.json), SHA-256 `3ab5fb46dfc9789fe5cb77fadcd2ad258faf16f4cf510b4e75f7800f4ae9600e`. The verifier checks the run, index, five block digests, two rows, slots and forming mouths for each source.

| Footprint | A and port | H and port | A to H change $f$ in thirds |
| --- | --- | --- | ---: |
| 79044080123329 | 1360041109 at 2 | 1360041142 at 1 | −3 |
| 79044661207247 | 1553735749 at 0 | 1553735757 at 3 | −3 |
| 79044661257994 | 1553752664 at 0 | 1553752688 at 3 | 0 |
| 79044831427069 | 1610475689 at 8 | 1610475734 at 10 | −3 |
| 79044831447604 | 1610482534 at 2 | 1610482540 at 1 | 0 |

Start the replica after the sharp selection with the lower at A's forming port and upper at H's. Fill the other ports with uppers as in the [weak background comparison](../COMPACT_LEPTON_TAG.md). The single lower is distinguished by charge and load. A sharp negative birth has probability one half in a fresh strict comparison. All counts below condition on that input. The original catalogue contains no such background, dwell sequence or energy measurement.

Use all thirty internal exchanges per cell. They move the lower within an owner and leave the external readings unchanged. Across the shared seam use the [signed exchange](../../electric.py). A lower at H gives $f+3$ and the inverse restores $f$. Associate each placement with that sharp field word and park the face step. Distinct placements can interfere through swaps that also translate the field. No intermediate field copy is made. The load contrast vanishes everywhere. The controlled evolution, rejection tests and clock comparison are supplied instruments.

## An exact resonance and its cost

Let $L$ be the internal graph Laplacian on twelve ports and $a,h$ the two forming-port vectors. Write $J_A,J_H$ for the factors multiplying the charged internal exchanges, relative to the [neutral exposure](RELEASE.md#source-and-clock). With the forming exchange at unit gain the active generator is

$$
H=\operatorname{diag}(J_A L/2,J_H L/2+\delta I)+(a-h)(a-h)^T/2,
\qquad \delta=((f+3)^2-f^2)/36.
$$

All five A layouts have mouths $\{0,2,8\}$ and all H layouts $\{1,3,10\}$. In each cell put amplitude 3 at the forming port and its antipode, zero at both other mouths and their antipodes, and −1 at the remaining six ports. These entries are even under the antipodal map and sum to zero. Each port has one neighbour from every other antipodal pair, so $Lw=6w$ within each cell. The two forming entries agree and the shared exchange costs zero. The full word has squared norm 48. Any additional signed swap with an exterior upper at a remaining mouth fixes the word.

Choose $J_H=J_A-\delta/3$. The full energy is $3J_A$. The two choices of $f$ require opposite adjustments of $1/12$. This is a deliberately supplied compensation derived from the sharp field price. The probability $9/48$ of reaching this direction from the forming port does not require an inward swap.

For an independent completeness check, stack the four exit rows of $I,H,H^2,\ldots$ until rank stops growing. The kernel is then the largest invariant subspace with no exit amplitude. The test works in integer units of $1/48$ and projects the sharp input onto the whole kernel. At resonance it has dimension five and the projection is $w/16$. At equal gain and with the adjustment reversed it has dimension four and the projection vanishes. This holds for both signs of the field price and $J_A=1,1/2$. Cyclically permuting the three antipodal pairs that carry the mouths, with the corresponding cell symmetry, relates the five apertures. The code checks the mode on each separately.

## Capture and release

The detector never prepares $w$ directly. Advance the pair for one third of a neutral exchange exposure, then test the four outside mouths for a lower. Keep the joint no result and repeat $2^{20}$ times. The gates to the exterior are parked during selection. This is a long supplied record programme. Its exposure is independent of the service rank. The simulated counters retain the numbers rejected before success.

Let $F$ be this no-result step. The invariant kernel reduces $F$ and $F$ acts unitarily on it. The [fixed-point check](test_gateway_pair.py) encloses the squared Frobenius norm of $F^{2^{17}}$ minus the invariant dimension below $0.013^2$. The remaining operator norm after eight blocks is below $0.013^8$. On each retained word the orthogonal amplitude relative to the selected projection is below $0.013^8/\sqrt{3/16}$. At equal and reversed settings the entire success probability is below $0.013^{16}$. The theorem concerns the stated repeated detector. The selected eigenvector then stays confined after the tests cease and the four exit exchanges are opened onto uppers with parked faces.

The check uses degree 48 for the exponential, absolute row sum at most 3 for the exponent and fixed-point scale $S=2^{96}$. The norm of the Taylor tail is at most $21\cdot3^{49}/49!<1/S$. Each complex matrix rounding costs less than $34/S$ in operator norm. Horner propagation multiplies this bound by at most $e^3<21$. At error $d$ each subsequent squaring gives error at most $2d+d^2+34/S$ by contractivity. The squared Frobenius error is at most $24d(2+d)$.

## Two energy readers and an interaction control

Choose one of the thirty internal edges uniformly in A or in H. Let $p_A,p_H$ be the odd swap frequencies on these banks and $p_b$ the odd frequency across the shared seam. Read $p_f$ from the fraction of changes $f+3$ on another bank. The sum

$$
30J_Ap_A+30J_Hp_H+p_b+\delta p_f
$$

is an energy in neutral exchange units above the all-upper contact record at the chosen opening. The ideal frequencies are $1/20,1/20,0,1/2$. Reversing the relative sign of the chambers raises $p_b$ to $3/8$. The all-upper background gives zero odd flags and no change. On independent copies compare one further dwell against parking in both quadratures. The argument of the return with reversed imaginary sign, multiplied by three, measures the active energy with the supplied phase convention. The positive lines tested lie below $3\pi$ and require no phase unwrapping. Apply one common controller to two disjoint preparations and draw fresh joint quadratures. The two dwell operators factor because the active contacts and sharp field words are separate and the exterior and face dynamics stay parked.

| $J_A$ | Five local sums | Five clock readings | Ten joint clocks | Five close pair means |
| --- | ---: | ---: | ---: | ---: |
| 1 | 2.99882–3.00112 | 2.99984–3.00019 | 5.99982–6.00019 | 5.79751–5.82425 |
| 1/2 | 1.49933–1.50063 | 1.49983–1.50015 | 2.99983–3.00018 | 2.94449–2.97003 |

The last comparison prepares two lowers on one support. Supply amplitudes $w_iw_j$ on distinct unordered ports and normalize. This is a separate input, with both charges referenced to A. The squared norm is 984. For a swap of $i,j$ the numerator of its odd rate is $\tfrac12\sum_{k\ne i,j}(w_i-w_j)^2w_k^2$. The sum before the half is 5616 per chamber. The bridge still costs zero. For $n$ lowers at H the electric price is $[(f+3n)^2-f^2]/36$. Read the occupancy bins independently of the odd rates. At unit gain the predicted means are $955/164$ and $951/164$ for openings zero and −3. These are initial expectations. The close input need not remain stationary.

Use $2^{34}$ retained simulated trials per setting with seed 79044661257999. For at most 200 reported binary frequencies the simultaneous 99% radius is $r=\sqrt{\log(40000)/(2\cdot2^{34})}+10^{-9}$. This includes a numerical allowance and the selection tail. The local sum uses the sum of absolute weights times $r$. The clock radius is $3\arcsin(2\sqrt2r/0.999)$ after checking visibility. The table gives outer bounds across each group. They describe counting on the declared copies. No uncertainty for realizing the control apparatus in a laboratory is included.

**What was weighed?** The sum is an excitation energy of a negative substitution on an occupied background. The active versus parked phase tests the same switching cost. A common energy per conserved weak load cancels. The charge, background and controller differ from an isolated particle above an independently priced empty receiver. Changing the contact gain changes the line. Both [the supplier balance](../catalogue_balance/SUPPLIER.md) and a species test beyond this lower weak reading remain relevant. No electron energy is used as input or inferred in laboratory units.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.gateway_pair" --verify-public
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_gateway_pair.py
~~~

Omit `--verify-public` to use the embedded port rows and the checked local catalogue.
