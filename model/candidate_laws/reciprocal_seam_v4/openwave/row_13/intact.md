# When can a terminal report exclude an earlier split?

**On a successful count-12 report the holders can exclude even one vacancy separating two neutral charged fragments at any earlier completed count, without any measurement during flight.** Their final report also resolves three different pairs of colour names on an eight-holder charged interval at the lowest active price. No coherent rearrangement through that split can produce this report in the available time. At later counts the same inference weakens.

[Calculation](intact.py) · [Predicted records](intact.json) · [Independent checks](test_intact.py) · [The recollision control](fragment.md)

## One terminal measurement

Repeat the [signed release](escape.md#one-launch-and-one-release) from 1557806156 to 1557806862. Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and priorities. These are simulated follow-ups on the specified six launch columns with fixed exterior, parked faces and both openings live. Match each holder's continuing counts from release, including waits. Start fresh copies for each stop and incompatible measurement.

At the end of a sweep ask holders 5 and 6, 1557804864 and 1557804352, for +1/3 e each. Require zero on their common cut and a sum of squared cut readings of 12 in thirds. Order all six positive reports along the path. Read their ordinary colour names. Count a success if ranks 1,2 agree, 3,4 agree and 5,6 agree. These three names must be different since each occurs twice.

| Stop | Successes per million, lower bound | Earlier separation excluded on success |
|---:|---:|---|
| 12 | .033 | Even one vacancy between neutral charged fragments |
| 16 | .183 | Both vacancies between such fragments, even with uppers between them |
| 20 | .190 | Both vacancies adjacent between such fragments |

All bounds count misses and cover every coherent superposition and mixture of the six launch columns. They concern this preparation and schedule. The initial three colour pairs are odd under exchange, so the equal-name signal is absent at release.

### Why the terminal geometry suffices

On each side of the middle cut the charge must balance. Each contains at least one C and therefore exactly three C and one L, with C and L reading +1 and −3 in thirds. The [minimum electric sum](escape.md#the-price-that-the-observers-can-certify) requires CLCC or CCLC on each side in charged order. Uppers and vacancies can occur only at zero prefix. Since 5 and 6 are charged, the eight charged readings must occupy exactly sites 2 through 9. The remaining four seats hold two U and two vacancies in six possible orders. This leaves 4 × 6 = 24 patterns.

An earlier vacancy separating two neutral charged groups needs at least four occupied sites on either side. For ordered vacancy positions a < b this requires 4 ≤ a ≤ 6 or 5 ≤ b ≤ 7. For both vacancies between the groups require a ≥ 4 and b ≤ 7. This occupancy test allows more possibilities than the charge test. It imposes no intervening price or colour condition.

Start with vacancies 0 and 11. At each matched count allow a stay or an exchange on every live contact in the [given order](escape.md#one-launch-and-one-release). Keep both vacancy positions and three bits saying whether the necessary separations above have ever been possible on that path, also checking adjacency. Retain the paths ending with both vacancies outside 2 through 9. The first returns allowing the three types of separation occur at **14, 18 and 22** respectively. These support bounds concern completed counts only. They place no restriction on fractional interpolations inside a contact or on interventions that subdivide a visit. The tests also intersect independent forward and backward sets at each count.

Every two-word amplitude is a sum over those stays and exchanges. A term passing through an excluded separation and ending on an accepted pattern is identically zero. This argument tolerates interference, arbitrary launch phases and arbitrary weights on the excluded paths. It assigns no observed trajectory. A split between charged pieces, a separation without a vacant holder, or a change of partners inside a group can escape this test. The early exclusion follows from finite reach. It does not establish attractive binding.

## What the three pairs contribute

The actual [six-colour span](octet.md#where-the-three-bits-come-from) has one direction T even on all three disjoint rank pairs. This gives a stronger terminal test by coherent exchange signs. Let B contain the ten unnormalized products of colour determinants on all 90 orders of two of each name. The projector onto the span is BBᵀ/72. All six rows for words of the form iijjkk are identical. Projecting one such word into the span gives squared norm 4/72. Their summed effect is therefore **one third of the projection onto T**. The integer check constructs T and the three-swap check verifies the intersection. This converts the 36 two-sign and quarter-turn source probes of the coherent test into the ordinary-name rates above.

The central exchange is even on either successful reading. Thus the fourth matching has price 12/108 = **1/9** in phase units, attaining its lower bound. This is an instantaneous comparison. The fixed two-cut charge over 3–8 is −2/3 e on every pass. Those two cuts alone cannot identify the launch here.

**Same price, failed colour test.** On any of the 24 patterns take the two determinant triples D and let S exchange the colours at sites 5 and 6. The normalized sum of D and SD has the same electric readings and the same minimum active price. The two outer rank pairs are odd. The ordinary-name test and T both give zero. Even an arbitrary number of visits acting only on the meeting pair keeps the colour tensor in the span of D and SD. This excludes the [single-encounter explanation](fragment.md#which-part-of-the-signal-was-recreated) on these reports. More interactions can change the outer pairs.

At count 12 the coherent test has minimum success above .10 per million. Its successful map F from six inputs to the 24 patterns has F†F > 10⁻⁷ I on the rounded frequency certificate. Keeping the patterns and writes coherent, the contraction √(10⁻⁷)(F†F)⁻¹F† could restore an arbitrary hidden launch with that unconditioned probability. This requires a calibrated complex map and more than separately recording the pattern. The three pair names themselves do not carry three private inputs or identify the original three triples.

## Longer waits with failures included

Use a separate comparison to ask about the entire interval. At **every** count stop on the first adjacent pair of vacancies separating two neutral charged fragments. Allow all three gap locations 4–5, 5–6 and 6–7, any electric cost and any colour relation. Ask only this one yes/no question, keeping the negative alternatives coherent. There are 880 accepted gap patterns before resolving colour. Monitoring changes the release.

At every full sweep from 48 through 72 the following bounds hold per launch.

* More than **.829** reach the stop with no such split recorded.
* More than **.137** both reach it and pass the [octet comparison](octet.md) with the six positive reports fitting in nine consecutive seats and their two middle positives adjacent.
* On surviving attempts score Q/e − .15, where Q is the charge over sites 3–8. On every earlier stop score zero. For any minority amplitudes the mean is below −.00069 for N and above .001 for P. At 76 the same threshold fails on some P inputs.

The first two claims allow superpositions across classes. The score uses all surviving records, without the extra octet or price selections. It checks the [two-cut distinction](../row_14/class_charge.md) under monitoring. Each activation preserves the norm before the split question. The sum of the first-hit probabilities plus the surviving norm squared is one, checked as a matrix on all six columns.

## A terminal test on the uninterrupted release

For each stopping count separately write U for the free map and W for the unnormalized map on the sequence of negative answers above. If P is the gap projector, expand each identity into P and I−P until the first P. This gives

    U − W = Σⱼ U(after j) P Uⱼ W(before j).

The right side adds **amplitudes** of every first split with all later contacts left free. On the uninterrupted release there is no measurement of j. Write F and G for U and W restricted at the terminal end to the same 24 patterns and T. Each is a 24 by 6 matrix.

At every full sweep from 48 through 76, set Z = [F, F−G]. On the deposited amplitudes,

    Z†Z > 10⁻⁶ diag(I₆,0₆) + 10⁻⁸ I₁₂.

Thus a contraction R exists with RF = .001 I₆ and R(F−G) = 0. On a vector Z(x,y) assign the output .001 x and set the map to zero on the orthogonal complement. The inequality proves that the norm cannot increase. On successful copies this terminal filter would restore any six-column input with probability **one per million original attempts**. It gives zero on the span of the registered sum of first-split amplitudes. In particular the filtered output agrees on U and W. This is stronger than a resemblance of charge profiles. It requires coherent access to the 24 alternatives, the terminal comparison and relative phase calibration between the two maps.

The filter cancels the **sum at the registered weights**. It need not cancel an individual term, an incoherent mixture of split times or a new source with different post-split dynamics. The early support exclusion does not have this qualification. Neither experiment determines the energy required for free escape, a permanent identity of the nine or an absolute rest mass.

## Precision and replay

The [36 means](escape.md#how-36-binary-frequencies-suffice) for the probabilities use trillionths, the charge score uses 10⁻¹⁰. Integer leading minors certify the bounds on the rounded banks. Recomputing the ideal survival, quiet compact and floor probabilities can round to adjacent trillionths on different platforms. Replay allows one such unit for these three banks. The integer certificates use the original deposited values. An absolute error ε per mean costs less than 16ε in a six-column comparison and less than 7ε within a class. At 12, for example, 10⁻⁹ per coherent pass mean would still leave probability above 8 × 10⁻⁸. The charge score signs allow 10⁻⁵ per mean.

The two real components of Z use 10⁻¹¹. Integer elimination on the real representation checks the inequality. Since ‖Z‖ < .02, an operator error δ perturbs the Gram matrix by at most (.04+δ)δ. At δ = 10⁻⁷ the required contraction still exists for the corrected map. A decoder fixed at the old calibration can leave output amplitude at most δ on the perturbed difference block for a unit input. These are sensitivity budgets. No propagation enclosure or attained apparatus accuracy is assumed.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.intact" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_intact"
~~~

Omit `--mounted` for the deposited chart.
