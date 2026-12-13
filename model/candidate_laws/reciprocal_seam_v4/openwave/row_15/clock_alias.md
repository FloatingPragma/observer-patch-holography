# What can the holders miss by waiting a whole sweep?

**Two releases can agree on both quadratures of the conserved return while costing less than 2.7424 and more than 13.312 radians on the first sweep.** Comparing just one visit against a bypass distinguishes them. A later control also breaks the early price advantage over independent fragments, with both return quadratures unchanged.

[Calculation](clock_alias.py) · [Frequencies](clock_alias.json) · [Checks](test_clock_alias.py) · [Conserved comparison](../row_13/whole_release.md) · [Isolated calibration](count_energy.md)

## Same guide and holder clocks

Use the [twelve holders](../row_13/protected_split.md) from 1557806156 to 1557806862. These simulated follow-ups use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep zero exterior, parked faces, the original four continuing records per sweep, all electric writes and the same mobile stock. Use a fresh release per comparison.

* Use [C](../row_13/filtered_split.md#why-add-one-more-pass), the low preparation after four extra passes.
* For control H start from the six original signed launches after coherent selection of the uniform neutral order, with probability 1/6. Combine delays j = 0,…,10 of the whole sweep U, with amplitudes proportional to sin(π(j+1)/12) normalized to sum to one and phases 1.82j. Call the columns Y and release H = Y(Y†Y)⁻¹ᐟ². Eleven coherent arms with a matched receiver realize Y. A supplied input contraction √.112 (Y†Y)⁻¹ᐟ² gives common success .112 after neutral selection.

The preparation and phases were chosen in exploration. Free motion is the same in both experiments.

## A comparison within the sweep

Write vⱼ for the output after j visits. The sweep plus rate is (1 + Re z)/2 with z = exp(1.82 i) ⟨v₀|v₄⟩. A reference phase change gives (1 + Im z)/2. On new releases choose j uniformly from 0,1,2,3 and compare just one more visit against the matched bypass. The adjacent plus frequency is the mean of

    (1 + Re[exp(.455 i) ⟨vⱼ|vⱼ₊₁⟩])/2.

Another instrument recombines the four prefixes and reports ‖Σⱼ exp(.455 i j) vⱼ/4‖². Coherent comparisons require erasure of the arm marks with a stable reference. The [visit cost](../row_13/protected_split.md#what-the-holders-compare) uses electric and odd-sign frequencies read separately, with the binary detector scaled by 32.

| First sweep | C | H |
|---|---:|---:|
| Whole sweep plus | > .9807 | > .9824 |
| Adjacent plus | > .866 | < .427 |
| Four prefixes, aligned port | > .783 | < .155 |
| Visit cost in radians | < 2.7424 | > 13.312 |

All bounds hold for arbitrary combinations in the indicated six columns. Use the 36 calibrated inputs and the same integer leading minors as in the [original preparation](../row_13/protected_split.md). Allow absolute error 10⁻⁶ per binary probability, including setup and rounding.

Take column 4 of H and a mixture of columns 1, 2 and 6 of C with probabilities approximately .445830, .145261 and .408909. In the plane of the two sweep probabilities the first point is strictly inside the triangle of the other three. Each oriented edge determinant retains its sign under the stated errors, allowing the exact weights to move. Thus some mixture has **identical readings at every reference phase** for the single-sweep question. Periodicity preserves this agreement at later stops. The shorter comparisons and [two consecutive ports](../row_13/double_port.md) distinguish the families even in this case.

## What happens to the price later?

The first twenty sweeps on C cost less than 2.7424 each. Continue column 6 undisturbed until local count 556. Read the four visit means of sweep 140 on fresh copies. Their sum is **2.882985** and remains above 2.8828 after the four error allowances. Both sweep quadratures agree with their release values.

For comparison choose an attainable independent preparation on seven-seat and five-seat fragments using the [same four visits](../row_13/protected_split.md#calibration-independent-of-the-low-preparation). Each carries a colour determinant and a lower. Give the longer side one upper and two vacancies. On the shorter side relabel its single neutral vacancy as an upper to keep two of each overall. This leaves the isolated operators unchanged. The two Rayleigh quotients give a sum below **2.841** including their errors. Optimality of those vectors is unnecessary. Together with the independent lower bound 2.84 this proves that the early inequality against the independent minimum fails later. Sweep 140 was selected after exploration. A [longer comparison](../row_13/late_cost.md) keeps both halves moving throughout and detects the reversal even in the cumulative means.

This separates the conserved return, the cost at a stop and the energy needed for a binding claim. A calibrated rest reference and a conserved energy with the required transfer law remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.clock_alias"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clock_alias"
~~~
