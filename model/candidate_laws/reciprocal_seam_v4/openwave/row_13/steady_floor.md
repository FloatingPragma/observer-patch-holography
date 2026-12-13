# Four collective motions below the independent split price

**Exactly four of the 6,300 signed sweep lines cost less than the cheapest independent pair of colour determinants.** The most expensive of the four costs less than **3.905**. The cheapest independent pair costs **4.10503**. A second comparison keeps every contact on. Every preparation entirely in the two-determinant space then has conserved **mean** above **4.42**, including coherent combinations of placements and cuts. Thus a release supported in the four lines can never evolve freely into a complete split of this kind.

[Stationary readings](steady_floor.json) · [Full spectrum calculation](steady_floor.py) · [Controls and shortest delay](test_steady_floor.py) · [Independent fragments](steady_bridge.md) · [Signals in all four lines](low_four.md)

## What the observers measure

Use the [ten occupied holders](steady_pair.md#what-the-holders-do) from 1557806147 to 1557806862 on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive gives contacts and priorities. The releases and detector settings are supplied simulations. Keep every write, zero exterior and parked faces. Match four continuing counts including waits from just before A. No global clock is used.

On fresh copies count each squared electric cut in thirds divided by 108 before each visit. Add π/2 times the odd frequency of each active exchange measured on separate copies. Use the [binary meter](steady_pair.md#what-the-holders-do) with full scale 32. Denote the sum pulled back to sweep start by D. For a sweep line whose reports repeat in distribution at every sweep boundary, calibrate this price **on the evolving copies**. Denote the resulting stationary comparison by F. The [duration argument](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) gives

    F = Σ_λ P_λ D P_λ,     U = Σ_λ λ P_λ.

Here U is the registered sweep and P groups equal phases. This F commutes with U. Every conserved comparison agreeing on all stationary preparations has these same diagonal blocks by polarization and zero between distinct phases by commutation. Equivalently, averaging the **mean** over successive sweeps cancels distinct-phase terms by the finite geometric sum in the limit. A finite observation on the four lines is given below. At other offsets carry F forward by conjugation with the actual prefix. Its expectation then agrees at every count.

## Two distinct separation tests

**Remove a single exchange and retain its electric wait.** Each side contains three positives in an alternating colour tensor, one lower and its share of two uppers. On the three possible neutral divisions the [independent minima](steady_bridge.md) are 4.284052, 4.105034 and 4.284052. The stationary comparison adds on the two halves. Indeed every finite average of their sum is a sum of separate averages, even with product phase degeneracies or entanglement. The smallest pair price lies between 4.105031 and 4.105036 including the two calibration allowances.

**Leave all nine exchanges on.** Enumerate the 1,260 charge arrangements and the five-dimensional signed colour orbit. The first five stationary prices in increasing order are

| Order | Duration per four counts | Below the cheapest independent division |
|---|---:|---|
| 1 | 3.006056 | Yes |
| 2 | 3.068161 | Yes |
| 3 | 3.852474 | Yes |
| 4 | 3.904695 | Yes |
| 5 | 4.115637 | No |

At a chosen clock offset, let S project onto the alternating determinant on the first three positive ranks and another on the last three. This includes **all 1,260 layouts**, of which 720 allow a fixed neutral cut. For each of the first eight stationary lines vᵢ at that offset measure sᵢ = ‖S vᵢ‖². Each is a terminal yes probability. For any unit y with Sy = y, Cauchy gives |⟨vᵢ,y⟩|² ≤ sᵢ. Every remaining line costs above 4.55. Thus, writing fᵢ for the eight prices,

    ⟨y,F y⟩ ≥ 4.55 − Σ_{i=1}^8 (4.55−fᵢ) sᵢ > 4.42.

The checks subtract .0001 per fᵢ and add .000005 per sᵢ. This bound holds at all four offsets and on mixtures. It compares means under a **single joined evolution**. A low reading can still occur on an individual split trial. Conversely the [direct projection test](low_four.md) gives probability below .0262 for both determinants at any chosen count on any input in the four lines. No measurement during flight is assumed.

The first comparison changes the apparatus. [Opening a different link can reverse a price ordering](steady_bridge.md). F has no demonstrated equality to the energy required to open a link. In particular the [phase experiment](../row_15/relative_clock.md) excludes identifying the sum of local prices with the measured beat. The result is a conserved separation bound on this finite signed sector, with no claim about every dissociation channel or the masses of separate bodies.

## A shortest finite delay protocol on the four lines

Start with any coherent input or mixture in the four lines. Pick a delay n independently of the input. After n free sweeps take the ordinary D measurement. Keep every attempt. To reproduce F in the mean for every such input, it suffices that the mean of (λᵢ/λⱼ)ⁿ vanish for every distinct pair. All six off-diagonal entries of D have magnitude above .020 here. Thus this cancellation is also necessary for a universal reading of D with a nonnegative classical delay distribution and no other controls.

Take n from the pairs (j,29−j) at j = 0,2,3,4,10,12,14. Split each pair's weight equally. The approximate pair weights are .221170, .025237, .165437, .070411, .061865, .262865, .193015. To use the billionth units in the receipt divide by their sum. To obtain exact theoretical weights let θ list the six phase differences in lexicographic order of pairs and solve

    Σ wⱼ = 1,     Σ wⱼ cos[(j−14.5) θₖ] = 0   for k = 1,…,6.

The matrix has smallest singular value above .01 and every weight exceeds .025. Allow 4 × 10⁻⁹ radians per difference including the stored angles. The resulting matrix error is below 5 × 10⁻⁷ by the cosine derivative. The inverse bound keeps the exact weights positive. The rounded protocol leaves less than 3 × 10⁻⁷ in any phase average at this calibration. The [test](test_steady_floor.py) reads D on a separate coherent combination and checks the average against the stationary value.

No distribution supported in a span of 28 sweeps suffices. Shift the support to integers −14 through 14. At **every** such integer t the dot product of cos(tθ) with

    (.9871, .0114, .3975, −.2787, −.0938, −1)

exceeds .0234 including the angle allowance. Its mean is positive for any distribution, whereas cancelling all six terms would give zero. The shortest maximum delay starting at zero is therefore **29 sweeps**. The actual meter takes up to one further sweep. The [shorter thirteen-setting experiment](low_four.md) recovers two signs only. Delay averaging on these four lines makes no assertion about a general input on the full guide.

## Counting the lines and numerical scope

Use the [reflection bases](steady_pair.md#selecting-and-checking-the-two-lines) to generate trial columns in batches. For a candidate sweep phase z, the real projection Re z + .271 Im z has a second solution z′ = conjugate(z)(1+.271i)/(1−.271i). On the low columns apply U−z′I and renormalize to reduce sensitivity to that projection. This is a numerical refinement. Test the physical sweep directly after all changes of basis. No result assumes that two numerical phases coincide. The preliminary cutoff 4.5 only selects columns for closer calculation.

For each unit trial column xᵢ use zᵢ on the unit circle and let ρᵢ equal the norm of Uxᵢ−zᵢxᵢ plus 1.1 × 10⁻¹⁰. Assume assembled sweep, duration, changes of basis and finite evaluation accurate to the stated allowance, with at most 10⁻⁸ additional absolute error on a price. The smallest chord between trial phases exceeds 1.6 × 10⁻⁷. Each ρᵢ is below .005 times its own nearest chord gᵢ. Unitarity puts a true eigenvalue in each disk by expansion in the spectral basis. The disks are disjoint and exhaust all 6,300 dimensions. Every other exact eigenvalue is at least .995gᵢ from zᵢ. Projecting the residual away from the selected line then bounds the normalized column error up to phase by √2 ρᵢ/(.995gᵢ).

The sum of the visit norms is at most 4×172/108 + 9π/2 < 21. The price error from column displacement is below 65ρᵢ/gᵢ. For the first eight, gᵢ > .00009 and measured residual below 10⁻¹¹ give column error below .000002, sufficient for the price and projection allowances above. Every other computed price exceeds 4.55 after the residual allowance. The four low columns are also propagated by independent native gates. These are conditional numerical enclosures, with exact conservation referring to the true lines. The finite theorem does not propagate an approximate eigenvalue to arbitrary times.

## Formal scope

[SteadyFloor.lean](SteadyFloor.lean) checks the scalar implications `split_floor`, `low_weight`, `conserved_exclusion` and `span_28_impossible` in namespace `ReciprocalSeam.SteadyFloor`. Use the eight price lower bounds and projection upper bounds from the receipt at any offset, in billionths, with the allowances above. Scale products by 10¹⁸. The price of the remaining spectral weight is at least 4.55 per unit weight. For the delay result, give the six cosine columns at the integer delays to the separating functional with coefficients scaled by 10,000. Its lower bound is 234. The formal part assumes the spectral resolution, overlap, conservation and cosine inequalities. The finite matrix calculations and operator argument remain separate.

~~~sh
lean +leanprover/lean4:v4.29.1 model/candidate_laws/reciprocal_seam_v4/openwave/row_13/SteadyFloor.lean
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.steady_floor"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_floor" "$p.test_steady_bridge" "$p.test_low_four"
~~~
