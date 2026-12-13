# Is the charge structure visible at every age?

**Yes, with an important qualification.** On the [two low-cost lines](../row_13/steady_pair.md) every input can give both the neutral and the positive reading at every count. Within the neutral outcomes a central positive mean and a negative intermediate shell persist. The two outermost seats together are **positive**. A description with a uniformly negative exterior would miss this reversal.

[Charge records](steady_charge.json) · [Calculation](steady_charge.py) · [Sign and error checks](test_steady_charge.py) · [Prediction from one end](../row_15/one_receiver.md)

## An electric measurement on the same releases

Use exactly the ten occupied holders 1557806147 through 1557806862 with their four continuing counts per sweep, parked faces, fixed exterior and retained electric writes. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contacts. Launches and terminal measurements are simulated. Test fresh copies at any chosen count.

1. Holder 1557806862 reports an upper (N), a lower (P) or a miss. The first nine then carry total charge zero, one, or an unselected charge, respectively, in units of the declared e.
2. Require two positives in each successive group of three among those nine. On each pair test the even colour exchange sign. Require all three signs together. These tests commute with the charge questions. An alternating three-colour determinant on each side gives zero passes before reassembly. Keep the position of the minority weak label, upper for N and lower for P.
3. The centre is holder 1557804352, seat 4 in zero-based order. Read the difference of prefix fluxes at the two edges of the interval from 4−r to 4+r and divide by three. Use the left exterior zero at r = 4. This gives enclosed charge Qᵣ. Give misses zero weight, recording the pass rate separately. Subtract neighbouring enclosed readings to measure a shell. The path distance is in links.

| Terminal comparison | N | P |
|---|---:|---:|
| Probability per released trial | >.0105 | >.0141 |
| Each specified minority placement, per release | >.0007 | >.0007 |
| Mean Q₀ among passes | >.008 | >.11 |
| Mean Q₂ among passes | <−.40 | >.03 |
| Mean Q₃ among passes | <−.34 | >.03 |
| Total on the nine | 0 | 1 |

For N, the two seats at distance two give mean Q₂−Q₁ below −.32. At distance four the mean exceeds .34. For P all five enclosed means exceed .03. A uniform reference over the 81 eligible N layouts gives zero at every seat with exactly the same total and three passing groups. Each layout fixes which sites have positive, upper and lower labels. Preserve the common even colour vector. Varying those layout weights matters.

## Why the result persists and what remains ambiguous

Each complete sweep preserves the [two-dimensional subspace](../row_13/steady_pair.md#why-the-bounds-have-no-last-sweep). The four within-sweep stops therefore suffice. Advance the whole subspace to each stop. Test the two columns and their normalized equal sums with relative phases 1 and i. The receipt gives frequencies and mean electric scores per release in billionths. Electric scores are in thirds before division by three.

Reconstruct the two-by-two pass matrix A and the five zero-on-miss charge matrices Cᵣ by the [four input comparisons](../row_13/steady_pair.md#why-the-bounds-have-no-last-sweep). A lower bound b on a conditional mean follows by testing Cᵣ−bA positive on the entire subspace. Test the reversed difference for an upper bound. This works for arbitrary coherent inputs and mixtures, with no assumption of fixed weights at later counts. Each terminal charge has magnitude at most two. Allow 3 × 10⁻⁶ per unit effect including calibration. Row sums give matrix errors below 12 × 10⁻⁶ on A and 24 × 10⁻⁶ per charge matrix. The checks retain 36 × 10⁻⁶ margin on the enclosed comparisons and 60 × 10⁻⁶ on the shells.

The nine and the excluded end are prescribed by the reader. Every minority placement of **both** labels has nonzero probability for **every** input. Even a perfectly sharp choice of one sweep line fails to select a definite charge for the nine. This gives a persistent *conditional profile* and excludes this identification of the two lines with two charge species. It leaves a common rest comparison and identification by another observer protocol open. These signs are specific to this preparation. The earlier [twelve-holder trial](low_profile.md) uses vacancies and different stopping conditions.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.steady_charge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_charge"
~~~
