# Can the holders remember which nine they released?

**At every complete sweep through 64 counts, four terminal addresses let the observers guess whether the initial nine was neutral or positive with probability above 51.69% in one trial.** The same decision rule works for either answer and for arbitrary unknown amplitudes of the three minority locations. Even after discarding both neutral addresses, the two negative reports alone give above 50.15%. These are small advantages over guessing. The four-address guarantee fails at the two later checks.

[Decision tables and predicted readings](identity.json) · [Calculation](identity.py) · [Integer checks and direct control](test_identity.py) · [Earlier ensemble reconstruction](reader.md) · [Charge shells](../row_14/centre.md) · [Breakup comparison](escape.md)

## What each observer reports

Repeat [the same signed release](escape.md#one-launch-and-one-release) on the twelve holders from 1557806156 through 1557806862, including the moving tenth member and two exterior vacancies. Count from release on each holder's continuing record including waits. One complete sweep uses four aligned counts. The receipt lists the holders and visits. Release `20261203-electric-seams-v1`, Level 202, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the route and priorities. Everything after launch here is a simulated follow-up on fresh copies with the same fixed exterior and parked faces.

The source chooses one of the two labels and keeps it private. In N the first nine carry zero charge and the tenth an upper U. In P the first nine carry +1 e and the tenth a lower L. Both launches include exactly two U and two L overall. Retain the signed placements and colour preparation of the breakup test. Allow any complex unit vector over the three choices of minority triple in either class, including a different choice for each label and stop. Mixtures are allowed too. This does not vary the within-triple amplitudes or the occupied interval.

At a terminal comparison each holder reports whether its outward charge is −1 e (L) and whether it is occupied with zero charge (U). Share just the four holder indices. The pair reader asks only the first question. Neither reader names a colour or decides which U to omit. The source discloses the label after the answer. Do not take intermediate readings.

The observers use the same tables regardless of the stop. Sort both pairs in increasing order. Enumerate L pairs from the twelve indices lexicographically. For each L pair enumerate U pairs in the ten remaining indices in the same order. This gives 66 × 45 = 2,970 entries. The pair reader uses just the 66 L entries. For the signed integer w at the addressed entry guess the first alternative with probability (1000+w)/2000 and the second otherwise. Use an independent draw. Every trial gives an answer.

## Which questions survive?

The two additional questions allow a test of the relative phase without any comparison between different energies. Write N(x) and P(x) for the two preparations with the same minority amplitudes x. For a real sign use [N(x) ± P(x)]/√2. For a quarter turn use [N(x) ± iP(x)]/√2. The question announces a basis, leaving the sign and x private. Use the corresponding table, with plus first. These inputs require coherent preparation with specified phases. All alternatives have identical total inventory. The terminal reports require no reference arm or phase convention across stops.

| Reader and alternatives | Counts covered, every four | Uniform lower bound | Worst at 68 | Worst at 72 |
|---|---|---:|---:|---:|
| Four addresses, N or P | 4–64 | .5169 | .49834 | .49390 |
| Two L addresses, N or P | 4–64 | .5015 | .50019 | .49884 |
| Four addresses, real sign | 12–64 | .5046 | .49752 | .49734 |
| Four addresses, quarter turn | 12–64 | .5044 | .49703 | .49827 |

The first two early stops also fail the two sign tests, as the receipt shows. The separation over the calibrated stops is one-trial statistical memory. For repeated independent launches of the same class, with errors already accounted for and success at least .516, a majority of 9,001 answers has error below 1% by exp(−2 × 9001 × .016²). This is a sufficient number of launches, with no acquisition claimed.

Copy the class to an unread record at preparation. This retains the classical label statistics. For either sign question the two inputs with the same x now give the identical equal mixture of N(x) and P(x). Equal-prior success is exactly one half for every readout. The test repeats this control on a complex minority input. The advantage for both signs is evidence of an accessible phase difference. It supplies no decoder that restores an arbitrary quantum input from classical addresses.

## Do the profile and breakup measurements erase the answer?

**Terminal comparisons can coexist.** Position, U and L reports, signed apertures, the two central vacancies and the electric price condition use the same sharp records. Within each such record the extra colour determinant test acts only on the unresolved colour order. It commutes with the address reader. Adding its pass and fail outcomes recovers the same address probabilities. The test verifies this directly at count 20 on both alternatives of every question. Deciding which U to use for a [neutral profile](../row_14/centre.md) leaves the answer intact if the addresses are retained. The pair reader still works if both U addresses are forgotten. No corresponding claim is made for a detector inserted **during** the release or for a sample restricted to successful breakups.

**Keeping just one binary flag can lose the distinction.** The following ranges include all pure minority choices, with the extrema computed on each class separately.

| Flag | Count | N | P |
|---|---:|---:|---:|
| Both colour signs, price minimum and gap | 20 | .000051–.000320 | .000074–.000483 |
| Two central vacancies | 20 | .08100–.09103 | .06746–.11080 |
| Final occupied holder reads U | 64 | .19698–.21117 | .18526–.20109 |
| Final occupied holder reads L | 64 | .14742–.31724 | .26726–.50728 |

Each interval overlaps its partner. Every intermediate probability is attained by varying the preparation in the two extreme eigendirections. Thus one flag in isolation can have exactly the same distribution for the two classes, even on repeated copies. This need not apply to a joint set of flags or to a narrower class such as the zero-sum plane.

## Why a finite calibration suffices

The detector tables are supplied and optimized for this task. Their design used simulated outcomes on the indicated complete sweeps through 64, excluding 68 and 72. For the four-address tables the search mixes over stops, the two alternatives and their three-dimensional inputs. It minimizes a smoothed sum of absolute differences between the two weighted output distributions. For each address the proposed response interpolates between the two guesses, saturating at ±1. The pair search applies linear inequalities on trial inputs and adds the worst eigenvectors. Round each signed response to thousandths, then freeze it. The code includes both searches in `read(redesign=True)`. No optimality or convergence premise enters the result. The later failures limit the tested horizon and do not establish an intrinsic lifetime.

For each fixed table, let M be the effect of guessing the first alternative. The receipt gives the predicted probability in billionths on the six individual launches, then the fifteen lexicographic pairs with equal weights and relative phases 1 and i. These are the [same 36 preparations](reader.md#the-comparison). Subtract the mean diagonal from the first pair reading and subtract the second reading from the mean diagonal to recover the real and imaginary parts of each off-diagonal entry.

Write V₁,V₂ for the two six-by-three isometries of the question. On any minority input the two success effects are V₁† M V₁ and V₂† (I−M) V₂. Check all three leading principal minors after subtracting the claimed bound times the identity. Integer arithmetic on the rounded bank suffices because the common normalization in the signed questions cancels after multiplying through by two. At each stop a simultaneous absolute error ε on the 36 answer probabilities changes either success effect by at most (1+10√2)ε < 16ε. For example ε = .00005 still leaves the four-address class guarantee above .516. Those tolerances concern complete answer probabilities including detector calibration and rounding. They are not certified errors of the propagation or laboratory precision.

The [two-address calibration at count 12](reader.json) independently predicts the corresponding answers. The new detector compares a hidden input in a single trial. It neither tracks three individual quarks nor identifies a bound proton and neutron below a measured breakup threshold.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.identity" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_identity"
~~~

Omit `--mounted` for the deposited route. Replay reads only the frozen detector tables from the new receipt before computing the predictions.
