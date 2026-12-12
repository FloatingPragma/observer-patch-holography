# Which charge can move without a work payment?

**[Can a charge hide an interaction in phase alone?](../phase_scale/README.md)** After 13 records the forward signed change is 0.079761. Two controls give 0.106491 and 0.068185 while keeping every line count unchanged. On this chart 27 exact signed readings per charge pattern on a mixed probe fix the radiation response if work and the material reports are preserved. This free process shows no added change of coupling.

**A transfer at 0–16 changes the measured electric reading from −2 to +2 thirds at unchanged work.** The cheapest balanced preparation allowing a charge change by a disjoint round of full exchanges costs **0.324124484372** in the chart’s field units. Moving one compensating colour makes the same booking cost an extra 4/9. The successful transfer is silent on the travelling field. The cheaper [0.202919 standard](../local_threshold/README.md) prices readiness to open, with no requirement to balance the work of opening.

**The opening and the later flight have different bills.** Across 0.324124 the rare line changes already occur at launch. There is no further conversion in flight. A second comparison distinguishes a conditional phase change that conserves work and passes *all* those line counts. The free propagation returns the unmodified phases. The tested scale belongs to preparation and supplies no onset of intrinsic running.

[Records](result.json) · [Exact search](census.py) · [Replay](study.py) · [Independent checks](test_closed.py) · [OW23](../../solutions/row_23.md)

These are simulated follow-ups on observer 0’s complete Level 1 chart. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the enrolment. Use [c1–c6](../../../SPEC.md), balanced sharp stock charges, fixed zero magnetic centre and the ground of the conserved quadratic. The closed account is **exact field work**, stationary gradient plus all transverse occupations. No other work reservoir is available. An extra rest assignment, a different reference or closure only of the mean would need separate treatment.

## What the lowest charge comparison establishes

Compare the signed outward sums q in thirds. Prepare the weak lower at 0, one colour each at 3, 12, 16, upper singles elsewhere. Compare the starting and ending sums at 0 and 16, the common seam and the stationary work before and after their booked exchange. Keep the time and site of that booking fixed. The cut around 12 and 16 fixes the 0→16 reading to −2. Exchanging lower and colour writes +4. Both endpoints cost

    W* = (5 + R)/18,     R = (e₀−e₃)ᵀG(e₀−e₃),

where G is the grounded inverse of the chart Laplacian. The two bridge seams 0–16 and 16–12 contribute 4 and 1 to the numerator. The remainder carries one unit from 3 to 0. The same local [one-count echo](../local_threshold/README.md#two-clocks-with-one-work-scale) can determine R independently of the search. Prepare a star at 4. Move a colour from 0 to 3. Compare the reverse move on a fresh stationary preparation at the new charges. The initial 0–3 field is zero. The radiated part contributes equally in both directions. With u the negative argument of each controlled return, R = 54(u_forward−u_reverse). The two signed contrasts recover the exact resistance within 10⁻¹⁰ in the simulation. This uses the supplied coherent exchange control and fixed electric square convention. A colour at 4 instead of 3 has identical price. Moving the colour from 12 to 11 while keeping 3 changes the 0→16 reading to −1. The same write then changes the work by (3²−1²)/18. In both cases the bridge belongs to no face. The transverse detector at 52–56 sees neither write on any incident wave. The local cut distinguishes them.

**Minimum over all balanced sharp inputs admitting a nonzero charge write by one disjoint round of booked full exchanges.** Require closure on the specified input charges with *every* incoming radiation, after the round as a whole. Free waiting before or after it is immaterial. These are allowed appointments, with no claim the holders choose them spontaneously.

* For k negative holders the outward sum on their cut is −3k over at most 3k links. Hence W ≥ k/6. The candidate is below 1/3. This leaves one negative and three colours. Dilution by other trials would not preserve the premise.
* Let J collect all nonzero writes. For a vacuum input any nonzero transverse displacement has unbounded number support. Exact closure requires J = Dᵀℓ, where D is outward incidence. Equivalently CᵀJ = 0, since the 26 independent face boundaries span all circulations. Along a spanning tree ℓ can be taken integral. The work condition then becomes **2qᵀℓ + JᵀJ = 0**. Both conditions suffice with arbitrary radiation by orthogonality. In particular the squared length must be even.
* Each exchange moves a colour against zero (size 1), a lower against zero (3), or a lower against a colour (4). Ignoring swaps of equal charges, only the five patterns in the table survive the inventory and parity checks. For each, split the list after two entries and join equal and opposite face sums, both signs allowed. Require distinct endpoints and order equal sizes by edge number. Verify the integer potential along every seam. Allocate the remaining charges in every possible way and check the work equation.

| Absolute writes | Signed gradient matches | With placements and exact closure |
|---|---:|---:|
| 4 | 8 | 154 |
| 1,1 | 26 | 56,400 |
| 3,1 | 40 | 0 |
| 4,1,1 | 88 | 0 |
| 3,1,1,1 | 592 | 0 |

**All 56,554 successful combinations use bridges only** at this inventory. Distinguish signs and starting charges, identifying colours with equal charge. The independent check starts from all 80 choices of lower and 79 choose 3 placements, bounds prices by integer arithmetic, then pairs affordable assignments with equal exact price and seam gradients differing by integers. It finds only the four minimizing inputs above, counting both directions. No positive work *difference* is needed at this threshold. These holders exchange charge at zero gap. The result bounds the first change if every round closes separately. It does not price arbitrary sequences allowed to borrow between rounds.

## Why exact closure also constrains phases

Use the [stationary-gradient description](../../row_04/quantum_flight/PROOF.md) and [translated histories](../released_kernel/PROOF.md). Fix an equal number n of free field steps on **every** history. Allow finite coherent sums of histories of the registered charge-controlled link translations, material matrices independent of the incident radiation, material records, and those field steps. Retain all flags. Exclude incident-dependent commands, field measurements, branch-dependent waits or changes to the oscillator rotations. This includes a larger class than quiet flight, and allows intermediate work borrowing.

For a given input material word and output record the radiation operator is

    Σ_d c_d D(d) Rⁿ.

Here D(d) denotes a Weyl displacement, R the free rotation. Combining the translations only adds scalar phases. Combine identical displacements first. Suppose sharp total work is preserved, even just requiring that each sharp material input on transverse vacuum gives **bounded** output radiation work. This follows from exact closure on that input with lower-bounded additional accounts. Each occupation above a finite cutoff must have zero amplitude on every output record since the least positive quantum is nonzero.

Choose a unit wave u whose overlaps with the finitely many nonzero d are distinct and nonzero. The excluded choices are a finite union of proper hyperplanes. For all sufficiently large m the amplitude for exactly m quanta in u and vacuum elsewhere vanishes. Multiplying by √(m!) gives

    Σ_{d≠0} c_d exp(−‖d‖²/2) (u†d)ᵐ = 0.

Take as many consecutive m as there are terms. The Vandermonde determinant times nonzero powers is nonzero. Every coefficient of a nonzero displacement therefore vanishes **as an operator coefficient**. The surviving material map multiplies the same free rotation on all incident radiation, including coherent superpositions. This proves no additional coupling to the incident scale within this class. It does not forbid interactions between material words or correlations already present at release. Finite precision on a few vacuum counts cannot establish the exact support premise.

This argument does not require the [arithmetic independence of all work lines](../../row_13/radiation_exchange/PROOF.md). That separate result fixes occupations for arbitrary isolated operations on this chart, leaving possible conditional phases. The finite translation hypothesis removes that freedom. An ordinary strict opening on the tested seams has a moving branch with nonzero translation and does not obey the closure premise. The preparation precedes the isolated interval. The free interval satisfies the premise as an operator on every sharp word, even though the actual outgoing launch need not have bounded support.

## Compare at release and before either source resets

Use the [two openings](../../row_04/two_returns/README.md) at 5–21 and 14–32 with both orientations, incident line i, all four equally likely movement words and no intervention during flight. Choose a detector at release or after 13 continuing records matched on the participants’ c3 and c6 clocks. These are fresh copies. The lower remains where recorded. The [calibrated clock](../local_threshold/README.md) gives eⱼ = 6 sin θⱼ. Times are local continuing counts. The first two pairs below are exploratory near-crossing probes chosen for usable rates in both orientations. Repeat the two earlier pairs too.

At 52–56 use the [receiver-first oscillator](../../row_04/receiver_first/README.md) with **no displacement subtraction**. Extract each line into a fresh supplied register in turn. Refer the passive axes back to detector start, advancing the local oscillator settings by the phase already accumulated before each extraction. Each ideal three-block swap leaves every other line unchanged in those coordinates. The replay checks all 26 elementary maps including the shear correction. The source remains on quiet singles. Count exactly one quantum in j and no others. On separate copies mix the captured i and j registers equally on the axes referred to release. Score +1 for the sum wave alone, −1 for the difference alone and zero otherwise. Record the movement word too. The signed comparison below is conditional on word 11, available one quarter of the time. The other three movement words are retained as controls. No line count selects copies for that comparison.

For sharp pilots a,b let d = x a + s y b for movement bits x,y and orientation s. The amplitudes immediately after the opening for exactly one quantum are

    Aₖ = exp(−‖d‖²/2) (δₖᵢ − dₖ conjugate(dᵢ)).

Free flight multiplies each by exp(−inθₖ), apart from a phase common to the word. The two predictions are the average of |Aⱼ|² and the word-11 contrast 2 Re(conjugate(Aᵢ) Aⱼ). Independently predict these from the sharp pilot at 52–56 and compare with the ordinary writes and measured rotations. The following probabilities per million agree at both appointments. For the last column use reverse orientation. A radiation drop is the incident line price minus the outgoing one. The stationary contribution can also change at launch, by less than .00046 here, far too little to change the side of W* on the four comparisons.

| Input → output | Radiation drop | Forward | Reverse | Signed contrast |
|---|---:|---:|---:|---:|
| 19 → 13 | .296476 | 1.491 | 12.807 | −.012865 |
| 20 → 13 | .358814 | 2.056 | 5.566 | +.007256 |
| 21 → 16 | .198296 | 2.035 | .273 | −.000932 |
| 22 → 16 | .211523 | 4.301 | .518 | −.001142 |

**Closed control.** Insert after launch a minus sign on word 11 only when total radiation work exceeds e₁₃ + W*. This is a supplied controlled phase outside the finite translation class. It commutes with work on every input and leaves all line counts unchanged. The first qualifying single line is 20. The 19→13 signed reading stays fixed. On 20→13 it reverses to −.007256, and both older pairs reverse too because the cutoff uses the same fixed reference 13. Every other movement word stays unchanged. The detector distinguishes a phase response without mistaking the raw rate change for a new coupling. The cutoff in this control was inserted by hand.

**Resolution.** Require passive complete capture, calibrated phase and no extra translation. A unit detector row within Euclidean distance η of its intended one changes the one-quantum amplitude by at most η. Independent basis pulses in two quadratures can calibrate this row. Budget a drift of at most t times the largest per-count angle error for t records of free phase correction. Taking 26 consecutive 3,060-count extractions plus 13 flight counts, 10⁻¹¹ radians per count costs at most 7.96·10⁻⁷ on that correction alone. The earlier 10⁻⁹ allowance over this full bank would exceed the budget. Require the end-to-end row calibration separately, including errors in the pulse settings and shears. With per-word errors bounded by η, the pooled rate P changes by at most 2η√P + η² by Cauchy. At η = 10⁻⁵ including accumulated drift and an additional absolute rate error of 10⁻⁸ the largest allowance is below .083 event per million. For each signed detector use that same row budget on *both mixed outputs*. Their contrast error is below .000041, separating all sign reversals shown. These are conditional requirements, not achieved sampling errors. Losses that hide extra quanta, squeezing and uncalibrated switching need separate bounds.

**OW23.** The bridge comparison prices the cheapest supported charge change for this appointment. The lightest radiatively active charged excitation and an intrinsic onset are still unidentified. The proof excludes a mechanism on a stated class, with no exclusion for other observer comparisons or changed operations.

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.closed_price
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_closed"
~~~

Run from the research root. Omit `--mounted` for the deposited chart. Add `--write` to regenerate. Divide integer contrasts (real, imaginary), drops, rates, signs and error budgets by `unit`. Each pair lists forward then reverse. Winner rows list lower, colours, oriented seam and signed write. Costs and resistance are exact fractions.
