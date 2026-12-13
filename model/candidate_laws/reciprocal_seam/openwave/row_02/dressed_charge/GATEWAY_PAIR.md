# Can the negative charge stay at its birth gateway?

**Yes, on a tuned two-cell apparatus after a sharp charge reading.** All five sharp negative inputs have weight $3/16$ in a stationary line reached directly from the birth port. The coherent strict pair before a placement reading has zero weight. The neutral clock reads 2.99984 to 3.00019 exchange units for one retained excitation and 5.99982 to 6.00019 for two separated ones. Equal contact strengths give zero indefinitely confined weight from the same input. A change of the apparatus halves both readings.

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

Use all thirty internal exchanges per cell. They move the lower within an owner and leave the external readings unchanged. Across the shared seam use the [signed exchange](../../../electric.py). A lower at H gives $f+3$ and the inverse restores $f$. Associate each placement with that sharp field word and park the face step. Distinct placements can interfere through swaps that also translate the field. No intermediate field copy is made. The load contrast vanishes everywhere. The controlled evolution, rejection tests and clock comparison are supplied instruments.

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

## Are there other confined lines?

A confined eigenvector visible at the birth must have equal nonzero amplitudes $a_0,h_0$ at the two shared ports. To see this, write $M$ for the adjacency inside a cell and $t=5-2(E-V)/J$, where $V$ is zero in A and $\delta$ in H. In A the equation is

$$
(M-tI)u=(a_0-h_0)e_a/J_A
$$

and similarly in H with the opposite source. If the two amplitudes differ, neither $t$ can be an adjacency eigenvalue. Every eigenprojector has nonzero diagonal at its source, so the equation would be inconsistent there. At either outside mouth the resolvent column of the source is $-2t/[(t-5)(t+1)(t^2-5)]$. Vanishing at both therefore requires $t=0$ in each cell. The diagonal resolvent is then $-2/5$. Subtracting the two source readings gives $1=-2(1/J_A+1/J_H)/5$, impossible for positive gains.

The shared exchange thus vanishes on the accessible line. The constant mode cannot vanish at the exits. The remaining possibilities are exactly

$$
E=J_A r_i=J_H r_j+\delta,\qquad
r=\left((5-\sqrt5)/2,\ 3,\ (5+\sqrt5)/2\right).
$$

For each cell let $P$ be the eigenprojector at the chosen line, restricted to its three mouths with the source first. A vector in that eigenspace with prescribed mouth readings $(1,0,0)$ has minimum squared norm $(P^{-1})_{11}$, by orthogonal projection onto the three projected port vectors. The reciprocals in order are $(1-1/\sqrt5)/8,\ 3/8,\ (1+1/\sqrt5)/8$. These are positive, so each matching pair exists. The projection weight at A is the reciprocal of the **sum** of the two minimum squared norms. The [symbolic checks](test_gateway_pair.py) use the actual cell adjacency.

For each tested $J_A$ and each field sign, the nine possible positive settings $J_H=(J_A r_i-\delta)/r_j$ are distinct. Only the middle-to-middle match has a rational gain. At the selected settings no other confined energy is accessible at the birth. With a continuously tunable apparatus the lowest line can instead be reached, for example by selecting $J_H=J_A-\delta/r_1$ with $r_1=(5-\sqrt5)/2$. The unique observed frequency on one setting does not establish a lepton family.

## Does the untreated strict birth feed the line?

**No.** On fresh copies of the [same five appointments](../pattern_anchor/README.md) keep both weak placements coherent, including the registered electric translations and both collar outcomes. In the dressed basis each collar gives opposite amplitudes at the two shared ports. Every confined eigenvector found above has equal amplitudes there. Their inner product vanishes. This exclusion applies to all positive internal gains, including the tuned apparatus. It concerns a launch from the two forming ports with the faces parked.

The [calculation](gateway_pair.py) runs each native strict output through the full filter. At the tuned setting the probabilities for a lasting capture follow from the two entries of $w/\sqrt{48}$. A single relative sign reverses the cancellation, giving $3/8$. Copying the placement and keeping both outcomes gives $3/16$. Conditioning on the lower at A alone gives the same $3/16$ per retained input. These preparations have different implications for a spontaneous formation.

On separate copies let the coherent pair experience one free field step before a terminal projection onto the same dressed shape. A relative phase scan varies the projection probability between $3(1-V)/16$ and $3(1+V)/16$. Indeed the gateway amplitudes each have squared overlap $3/16$ with the tested shape and their interference is reduced by the [field visibility](../pattern_anchor/pattern.py). On the lead the lower endpoint lies between 0.00218 and 0.00316. On footprint 79044831427069 with 36 and 18 corners it lies between 0.00050 and 0.00185. The latter bound uses only the first spectral moment. This test compares the charge shape after the wait. Extending the stationary energy calculation to a coherently evolving field would need an additional proof.

## What happens when the field advances?

This is a new release test on the lead A 1553752664 and H 1553752688. Keep the two chamber shapes and replace the sharp background by the [c4 and c5 comparison](SUPPLIER_ECHO.md) with a common vacuum centre before the controlled translation. The H half has one extra crossing on AH. Park matter, leave no copy of the charge position and let the field advance once. Compare the two fields after accounting for the translation on H. Using the [three measured rims](../../row_01/single_listener/record.json) with only the first kick gives $q_1=2$ and $4q_1-q_2=14/9$. The first residual has magnitude $2/3$ on the central seam and $1/3$ on ten others. The normalized spectral moments are $2/9$ and $14/81$ and the squared kick is 9. The same two-moment bounds therefore give $0.98319<V<0.98838$ for the overlap modulus.

Each shared mouth carries probability $3/16$. At the best scalar rephasing the signed bridge swap gives odd probability $3(1-V)/16$, between 0.00218 and 0.00316. A phase adjustment alone cannot restore the null. The calculation changes the field preparation and enables a step. It does not assign that loss to the original sharp counter runs.

There is an active recovery on the declared subspace. Use coordinates where the mandatory H write is included in the H basis. Let $A_*,H_*$ be the normalized halves of $w$ and let $f,g$ include arbitrary fields and references. The joint vector is $(A_*f+H_*g)/\sqrt2$. Swap all twelve pairs of matched coefficients between the chambers. The [compiled word](gateway_pair.py) uses 84 neighbouring full swaps on this lead with the field step parked. For each transposition walk to the destination and retrace all edges except the last. The [test](test_gateway_pair.py) verifies the signed change at each crossing for all 24 initial positions.

Compare that involution coherently with holding, recording both outcomes. The two unnormalized outputs factor as $(A_*\pm H_*)(f\pm g)/(2\sqrt2)$. At best phase the odd probability is $(1-V)/2$, between 0.00581 and 0.00841. On the odd flag alone pulse the internal H exchange through integrated gain $\pi/3$ with the other actions parked. Its eigenvalue 3 reverses the relative sign. Either flag restores the charged shape, including against arbitrary quantum references. The field and the controller retain the outcome. This procedure consumes an additional controlled comparison and conditional work. It gives no passive stability theorem for a freely moving charge.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.gateway_pair" --verify-public
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_gateway_pair.py
~~~

Omit `--verify-public` to use the embedded port rows and the checked local catalogue.
