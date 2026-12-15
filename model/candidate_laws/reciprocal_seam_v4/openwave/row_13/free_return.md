# Can an unforced split have sharp ends?

**At any age, a specified long gap with both flanks occupied has probability below .993 on N and .995 on P.** The same ceilings apply to the longest possible gap even with both flanks unknown. Two checks a sweep apart on fresh copies average below .756 on either inventory. These tests use ordinary occupancy at the stop. They impose no phase, charge order, screening or colour shape on the fragments.

[Launch fringes](free_return.json) · [Calculation](free_return.py) · [Checks](test_free_return.py) · [Different phase test](free_sector.md) · [Screened control](charged_reach.md)

## 2a · Three different occupancy questions

Use the [same 457 holders](front_gap.json) on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Park 1557807087 and number the rest 0…455. Use the [extended N or P release](neutral_reach.md), either mobile pair before A on places 446…455, all electric writes, faces parked and the seven priority visits A…G including each observer's waits. These are simulated follow-ups. Supply matched preparations and continuing records. Allow every mixture and superposition in the specified input pair. Leave no record during flight.

1. **Fixed flanks.** Require two named occupied places at least eight links apart, with only vacancies strictly between them. For example ask 1557806331 and 1557804683 at 160 and 431 to confirm occupancy as the intervening 270 places report vacancies.
2. **Maximum gap.** Accept any 447 consecutive vacancies with nonempty groups on either side. The split of nine members may vary.
3. **Moving gap.** Accept any internal gap of at least 267 vacancies. Here a separate window bound below excludes perfect persistence. The first two numerical ceilings do **not** apply to this looser question.

The [controlled separation](charged_reach.md) guarantees a vacant interval with members on both sides for seven visits. It leaves their nearest occupied sites free to move. Free phases alone do not decide whether the third reading can be common at later times.

## 1 · What one sweep can retain

Let S denote the first or second question, and F a full seven visits starting at any offset. Then

    ‖S F S‖ ≤ b = 25/49.

Every link acts exactly once. In a successful return to fixed flanks nothing can enter the gap. Any entrant would have to leave by the other side because its entry link is spent. A crossing takes more than seven visits. Each flank must therefore be occupied at its gap contact. If it had emptied through its only other link it could not refill. Consequently both contacts must leave an occupied site beside a vacancy. This argument selects necessary amplitudes in a calculation, without recording histories.

At such a contact the [transfer probability exceeds 24/49](span_window.md#1--a-bound-that-allows-interference) for every allowed pair of electric cuts. The stay block has norm below 5/7. Inserting the two necessary stay blocks among contractions gives the claimed bound, retaining interference everywhere else. At maximum gap all nine members are packed against the two ends. Distinct counts of members on the left cannot mix within seven visits because none can cross the middle. The same bound holds on their direct sum.

The sum of the two projections S and F†SF has norm at most 1+b, by stacking their projection maps and bounding the off-diagonal overlap. Thus the average of two independent stop probabilities is below .756 on **any input**. If the first test instead records yes and leaves its whole accepted space coherent, its conditional repeat probability is below b² rounded up to .261. Pausing both gap contacts while retaining the electric waits removes the contraction. The direct small-chain check tests this control.

## 2a · A one-sweep comparison that survives at every age

On calibration copies only, coherently compare an idle reference with one complete sweep from A. Compensate the inactive branch and subtract the known phase of the extension's 446 initial electric squares, 7×446 k²/108 with incoming cut k=0 or −3. Write F₀ for the compensated sweep. Read the destructive port with probability (1−Re⟨F₀⟩)/2. These controls and the common reference are supplied. The later occupancy runs need neither.

The receipt lists the two input lines and their equal combinations with relative phase 1 or i, in trillionths. The first fresh vacancy at 445 meets the core once at C. Its outward link has already acted at B. The calculation explicitly keeps all eleven sites and checks the complex overlaps against replacing the opening by its stay amplitude, since no departure can return by G. The calculations agree within 10⁻¹¹.

The smallest reconstructed −Re⟨F₀⟩ exceeds .65399 on N and .63129 on P. Allow .0001 per hit including input, numerical and fringe errors. The four-probe reconstruction costs at most eight times that on the contrast. Use c=.65 or .63 respectively. For any later free stop with prefix U, the next compensated sweep is U F₀ U†. Thus the absolute overlap between the preparation at that stop and its next sweep exceeds c, without any stationarity assumption on that input.

For a pure input x at the chosen age write p=‖Sx‖². The angle between x and its normalized successful part is arccos √p. The same holds for their images under F. The two successful-part vectors before and after F make angle at least arccos b by the return bound. Using absolute inner products, the triangle inequality gives

    arccos b ≤ 2 arccos √p + arccos c,
    p ≤ (1 + bc + √((1−b²)(1−c²))) / 2.

The result extends by convexity. The [test](test_free_return.py) checks both ceilings by rational squaring, reserving .0001 for terminal probability error. The unmonitored generator is used throughout. A finite [switch bank](switch_receiver.md) changing the terminal vector by less than .000025 could fit within that allowance. Damping, timing drift and unscheduled interventions require separate bounds.

## 1 · No permanent long gap even if the flanks move

Every gap in the third question contains places 188…267 from 1557806115 through 1557806451. Over any 2,577 consecutive stops the mean failure probability is strictly above **10⁻¹⁴⁷** for ideal free visits. This bound excludes exact certainty. It is far below practical resolution.

Let E be the sum of the failure probabilities over the window. Each central site's occupancy at any stop is at most that stop's failure probability. For an active pair sum one endpoint's occupancy probabilities just before and after, and do likewise at the other endpoint. Each sum is at most six times the other. Indeed on the singly occupied block the smaller sum is at least 2/7 times that block's mass by the [two-projection bound](span_window.md). The two sums together are twice its mass. Empty and doubly occupied blocks obey the inequality too.

Start at the middle interval's left edge with the 368 visits to the link 187–188 over 368 sweeps. Their before and after stops are distinct. Their sum on 188 is at most E, giving at most 6E on 187. Between consecutive visits there is exactly one visit to 186–187. Its pre and post occupancies on 187 are the enclosing post and pre values, since no other link changes this holder. This gives at most 6²E on 186 summed over the 367 inner time intervals. Repeat outwards on both sides. At distance d ≤ 184 the retained visits still bracket the midpoint, and the midpoint occupancy is one of their endpoint values. The test checks all seven offsets.

At most eight members fit in the excluded outermost four sites per side. At the midpoint at least one member therefore remains in the covered positions. Summing their bounds gives

    1 ≤ (80 + 2 Σ_{d=1}^184 6ᵈ) E.

This covers all terminal shapes and phases. It leaves open long-lived screened separation at less than perfect reliability, unbounded escape on larger guides and the identification of the three constituent tags.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.free_return"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_free_return"
~~~
