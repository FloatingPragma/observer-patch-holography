# Can observers locate the same three signals twice?

**Three adjacent signals can move together again after observers record all their addresses.** On the [48-holder path](triple_walls.md), start at any of the 46 adjacent triples. At local counts 400 and 800 ask for all three positions. At each reading require adjacent positions again, with the leftmost address at least twelve places away from its last recorded address. The simulated joint probability is **0.5056% to 0.9520%** across starts. At each start it exceeds the independent propagation bound below by a factor greater than 35.9. Most trials fail this strict two-stop test.

[Calculation](sharp_history.py) · [All starts and failures](sharp_history.json) · [Controls](test_sharp_history.py) · [Choice of detector](DESIGN.md#two-position-records-on-one-release)

## The record and its disturbance

Use Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The same enrolled holders from 1335 to 214 have the same four matchings, parked exterior and aligned continuing records including waits. These trials are simulated follow-ups. Only the wiring and priorities come from the archive.

Put neutral uppers in three consecutive seats and leave the others vacant. Alternatively use the [balanced colour guide](polarized.md) with a common chart. Encode one private sign as the normalized sum or difference of 222 and 333 on the three marked seats against colour 1. Record membership in the marked subspace locally at both stops. At the end measure each marked colour in the sum and difference basis, then multiply the signs. The three-colour answer is symmetric under every exchange. It survives both address readings exactly, including distant and failed triples. Copying a colour at the first stop halves the probability of the correct private answer without changing the addresses. The private bit is supplied. This identifies a shared answer and permits a coherent relay that preserves it.

Write Mᵢⱼ for the chance of an adjacent triple starting at i after 400 counts from j. Nonadjacent outcomes take the missing column probability. Set Tᵢⱼ = Mᵢⱼ when |i−j| ≥ 12 and zero otherwise. The first recording resolves each address triple and leaves the symmetric private answer alone. Under the repeated calendar the second interval starts from exactly the address that was recorded. Hence the all-attempt joint rate is the column sum of T². This includes the disturbance at 400. One uninterrupted flight to 800 answers another question.

| Model or bound | First success, all starts | Both successes, uniform mean |
|---|---:|---:|
| Registered visits | .052403 to .123805 | .00693527 |
| Change only the two-marker contact phase | .000319 to .003597 | .00000167 |
| Independent fair whole swaps at every contact | .000208 to .001267 | .00000039 |
| Independent propagation upper bound | at most .018813 | at most .00007605 |

The phase control on the neutral guide multiplies each doubly occupied contact by −i. This is the determinant of the one-marker turn. The three-marker propagation is therefore its third exterior power, checked against direct visits. Both moving controls preserve the number of reports. A uniform mixture of all 17,296 address triples is invariant under any unrecorded unitary here and gives adjacency at the first stop with probability 46/17,296. The release experiment starts from known adjacent positions.

## What any product of single-marker paths could do

On fresh trials measure the one-marker transition probabilities p(a|b) over the same 400 counts. For each ordered final triple and ordered initial triple assume the amplitude vector for an assignment π of starts to ends has norm bounded by

    ∏ᵣ √p(aᵣ|b_π(r)).

Allow arbitrary phases and unobserved internal records. The squared sum of these six bounds is an upper bound on the joint position probability by the triangle inequality. It covers incoherent assignments too. Use this bound separately for every destination, then multiply the two nonnegative transition bounds as above. No conditioning on a surviving or uncollided subset is allowed. The one-marker limits must apply **after each first record** as well. A correlated lottery or a controller with memory could preserve the marginal calibration and evade this hypothesis.

Even raising each individual calibration probability by .001 gives a one-step upper bound below .021 and a two-step bound below .000241 at every launch. An additional .001 absolute error on the joint result leaves disjoint intervals. These tolerances describe the proposed instrument. The numerical calculation uses binary64. At 4,700 two-entry turns per interval a norm error of 10⁻¹⁴ per unitary turn would accumulate to less than 5 × 10⁻¹¹. The direct checks compare four starts with a separate enumeration of all triples and all three contact rules.

## An arbitrarily late third record

Following the two successful sharp readings, let the holders wait any further number of continuing counts and then compare their addresses. For **every** initial placement the probability per original launch of both successes followed by a span of at most six links exceeds **.000438**. The waiting time can depend on the two successful records. This bound does not require identifying a mode in a trial.

A separate instrument can ask just whether the span is small, preserving alternatives within each answer. For any sharp consecutive start, including either wall and any calendar offset, the chance of **100** yes answers to span at most ten exceeds **.00786**, for any specified successive waits. For starts at least three seats from each wall it exceeds **.1010**. This requires a supplied coherent binary measurement. Classically discarding precise address records would implement a different disturbance.

To prove both claims, take the [ten reflected waves](triple_walls.md#existence-of-the-ten-columns) at the starting calendar offset. Let w be the squared projection of the sharp input onto their span and let η be that projection normalized. At every offset the squared norm of the tail outside the aperture for any unit vector in this span is at most b. The receipt takes the worst of the four offsets, using the same positive matrix test and rounding allowances as the reflected-wave calculation. Subtract 10⁻⁶ from each starting projection norm and add 10⁻⁶ to the tail norm after allowing 10⁻⁸ on the squared tail. The exact free evolution of η has this tail bound indefinitely, with unchanged contacts and clocks.

After k yes projections let p be the norm squared of the unnormalized surviving branch. Unitary steps preserve its overlap with the unmeasured reference. Each projection loses at most √b times the norm removed at that measurement. The removed squared norms sum to 1−p. Cauchy's inequality gives

    √w ≤ √p + √(kb) √(1−p).
    For d = kb < w,   p ≥ [(w−d)/(√w + √(d(1+d−w)))]².

For the third sharp reading take k = 1 and the appropriate weight for the **last observed** position. The span event at this last stop can be refined into all local addresses since no further propagation enters that test. Sum the position-dependent bounds against T². The proof allows no claim of uninterrupted adjacency between observations, a strict prohibition on separation, a physical binding energy or a species assignment.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$p.sharp_history"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_sharp_history"
~~~
