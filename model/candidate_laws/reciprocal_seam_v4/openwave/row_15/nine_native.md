# What does the tenth holder see when exchange resumes?

**At the first restored contact every coherent preparation in the two selected singlet lines returns a charge of −1/3 on the first nine with probability above .390.** Both lines are sharp in the charge of the nine while the last exchange is parked. A definite charge of that fixed subset fails under the original full contact schedule.

[Full replay](nine_native.py) · [Terminal readings](nine_native.json) · [Checks](test_nine_native.py) · [Source preparations](nine_meter.py)

Use the [same ten holders](../row_13/steady_pair.md#what-the-holders-do) from 1557806147 to 1557806862 on the Level 202 radius 7,904 guide. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring. These are simulated new preparations with zero background. Count the four aligned records A through D including waits. Index from zero. The selected N and P trials park just the exchange on edge 8 and keep its electric cost. On separate copies restore it at C and ask holder 1557806862 for its charge. The other nine agree on the negative of this answer by total charge conservation. All attempts count.

| Prepared line | Duration per parked sweep | Angle q, multiplier exp(−iq) | Nine returns −1/3 | Nine returns 0 | Nine returns +1 |
|---|---:|---:|---:|---:|---:|
| N | 3.153180 | 2.152652 | .390204 | .574996 | .034800 |
| P | 2.963475 | 2.165413 | .456424 | .041505 | .502071 |

## A prediction from two preceding readings

Let Q be the charge of the first nine in thirds before C, either 0 or 3. At holder 1557806850 let X be its own charge in thirds. Its mean μ and the adjacent cut mean square ⟨E₇²⟩ on fresh copies give

    ν = ⟨X²⟩ = ⟨E₇²⟩ − Q² + 2Qμ,
    Pr(X=1) = (ν+3μ)/4,     Pr(X=−3) = (ν−μ)/12.

The remainder has X = 0. Indeed E₇ = Q−X. At exchange E₈ changes from Q to −X. For each X different from the companion's −Q the new nine charge −X appears in thirds with probability

    Pr(X) [g sin(w)/w]²,    w² = g² + [(X²−Q²)/216]²,    g = π/4.

Each swapped output has a unique preimage under the [contact](../../SPEC.md#the-local-comparison). Within a sharp Q launch the alternative stay cannot feed that changed output. The simultaneous other contacts commute with the comparison. At Q = 0 and 3 the probabilities of changing charge are .425004 and .497929. In the common −1/3 output, holder 1557806850 retains the old companion, upper or lower. The two contributions are orthogonal. The probability is therefore a convex combination for **any** input in this two-line span, even one entangled with a reference. Other outputs can interfere. At absolute error ε on μ/3 and the cut square, ν costs at most 19ε and the −1/3 prediction at most 7ε with exact settings. At ε = 10⁻⁵ the lower bound survives.

## Independent check

Use the actual [Sector](../../dynamics.py) on all 113,400 ten-holder words. Verify every oriented write against the prefix charges. Lift the selected columns by mapping the two alternating triples onto literal colour permutations and checking the intertwining of all five adjacent transpositions in the 90 orders. Also test both symmetric columns. For each matching exponentiate the sparse full generator on the four inputs. The replay compares local profiles, electric squares and odd frequencies at all four parked offsets. Its restored comparison changes only the next visit on a fresh copy, always continuing the parked trajectory for the following offset. The sweep return residual is below 10⁻¹⁰.

For the lower outcome at the last holder let a and b be the two unnormalized outputs after the restored C. Align the relative phase to make their inner product positive. At n preceding parked sweeps the four frequencies have mean (‖a‖²+‖b‖²)/2 plus

    |⟨a,b⟩| Re[z exp(−in(q_P−q_N))],     z = 1, −1, i, −i.

These agree with the direct zero-background propagation in the source receipt. Divide the integers by 10⁹. Each four-column list orders N, P, symmetric N, symmetric P. Restored rows order the three terminal charges as in the table.

The check verifies the readings of the supplied columns. Selection and spectral minimality use the [separate analysis](nine_meter.py). Neither persistence under parking nor these duration and phase differences identify two absolute rest masses. The negative result concerns the charge of a fixed subset after reconnection. It leaves other ways of following a moving excitation open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.nine_native"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_native"
~~~
