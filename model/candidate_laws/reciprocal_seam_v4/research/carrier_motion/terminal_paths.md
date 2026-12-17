# Which histories can the two homes recover?

**2a · Terminal measurements.** On the [primary guide](native_echo.md), A alone and E alone can each predict the entire distribution of the 754 four-stop records. Each uses three frequencies of zero incident flux. The cut results stay at the monitoring stations. A particular run remains ambiguous.

**2b · Shared motion.** The calibrated [paired ruler](strand_motion.json) tests whether W, V and their difference all span three directions with the opening. The monitoring law alone constrains the probability of passing to [.158616, .158641] for every allowed launch. On the strict release 95 of the 109 passing paths can be certified as passing from terminal comparisons on matched batches. One needs a separate way of grouping those copies. The remaining 14 have indistinguishable failing alternatives.

[Interval calculation](terminal_paths.py) · [Receipt](terminal_paths.json) · [Independent checks](test_terminal_paths.py) · [Lean bounds](TerminalPaths.lean)

## Preparation and detector

The [opening](opening.json) is from `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. A through E are 1597171498, 1597171509, 1597171517, 1597171519 and 1597171516. The continuation is the stipulated [120-word follow-up](strand_motion.py) with zero exterior. Supply the five occupied sites, one copy of each label, with W (4,5) at BC, V (2,3) at AD, and spectator 1 at E. Repeat the same preparation, allowing arbitrary mixtures and coherences on those four orders.

Trigger one return by completing BC, AB together with CD, then DE, at the registered prices. At each return record the two placements using the coarse cut instrument, preserving coherence within each placement. A and E receive no flag and issue no feedback. Stop each fresh copy once to ask the local question. With charge thirds 1,1,1,0,−3 and zero exterior the single incident flux vanishes exactly for label 4. The script checks this prefix rule on all 120 words. Only the number of complete returns is needed. The [modular calibration](strand_clock.md) uses separate unmarked replicas and would require transfer to these triggers to quote velocities.

## Three frequencies and their limits

Each edge fires once. Its two prefix role counts before and after the return determine whether distinct roles crossed there. Replaying the crossings determines the entire sequence of role placements inside each return. Same-role encounters preserve both orders coherently. In left-to-right order coordinates an internal V encounter acts by a unitary on the colour order, with a price independent of that order. Other factors act only on the weak order and as scalars on colour order. Thus a history transfer factors as a colour unitary times a two-by-two weak matrix. Its probability and the local terminal weak question depend on only four Hermitian coordinates, including normalization. This argument holds through any finite number of these monitored returns. Unmarked returns would permit interference between different role histories.

Take the two diagonals and real and imaginary upper entry as row coordinates. Form \(H\) from identity and three terminal effects, summing over all unreported placements. If \(F\) lists the history effects, each end infers \(FH^{-1}(1,p_1,p_2,p_3)^t\) using only that end's measured frequencies. Four independent history rows have determinant magnitude above \(1.71\,10^{-19}\). With fewer than three fixed scalar outcome probabilities one can perturb the uniform weak order in opposite invisible traceless directions and change a history probability. The minimum concerns all preparations and the whole law.

| Home | Monitored returns | Calculated strict rates | Total variation error per unit rate error |
| --- | --- | --- | --- |
| A | 1, 2, 3 | .24557749, .22103447, .19434033 | < .002069 |
| E | 1, 2, 3 | .12720085, .15635413, .17186022 | < .02994 |
| A | 3, 4, 5 | .19434033, .18606007, .18531581 | < .07381 |
| E | 3, 4, 5 | .17186022, .18121747, .18425520 | < .01402 |

The last two banks complete all three recorded stops on every copy before any local test. The error factors apply to the 754 outputs. Take the largest half absolute sum of the score errors on the eight corners of the input error cube. This bounds every union since the errors sum to zero. With \(n\) independent trials per setting at both homes for one bank, the chance any of the six rates misses tolerance \(\epsilon\) is at most \(12\exp(-2n\epsilon^2)\). These are calculated local probabilities, with no new sampled trials.

For the 109-history event, the receipt gives the four affine coefficients per bank and the extreme eigenvalues over preparations. The strict prediction .15862903 agrees with the [separate simulated count](strand_motion.json) 2,660,986 of 16,777,216 within its .000491 allowance. This count has insufficient resolution to select the launch order. Writing the weak order at launch changes a local rate by over .04004 at A and .00221 at E. An independent mixed-launch test computes the direct 120-word monitored evolution, checks both inverses and removes the intermediate records as a control.

## One history, given a batch of replicas selected for the same record

Use the strict odd weak write with 2 at A and 3 at D. Supply an anonymous, fixed-size batch of fresh replicas accepted for equality to a hidden record. Hide rejections, timing, preparation labels and any sorting information beyond that equality. Let six additional returns pass **without** monitoring. Each end on its own batch asks the terminal trit “colour 1, colour 2, or other?” The two corresponding probabilities separate 532 classes at either home. At maximum coordinate error below \(1.12\,10^{-7}\) even the closest classes separate. The first draw and specified example of the [two-home survey](native_echo.json) are singletons at both ends. For just those records a coordinate error below .000085 suffices. This protocol can demand very large batches. Independent copies with unrelated histories do not constitute a matched batch.

**Why these classes are exact.** Keep the final placement, the number of V encounters modulo four (relative phase \(-i\) each), and the sequence of W encounters indexed by edge. Between W encounters accumulate the ratio of diagonal transfer factors for its two orders. For pre- and post-swap squared fluxes \(a,b\) a contact has phase \(\exp[-i(\pi/4+(a+b)/216)]\). The remaining stay factor depends only on \(a-b\) and the swap factor only on \(|a-b|\). Idle phases use \(2a/216\). Store signed exponent differences for these factors and the phase price. They are nonzero factors on these prices. Equal lists give proportional transfers, so all later comparisons on the released system have identical conditional probabilities. Distinct lists are separated by the interval trit test. The script checks the 532 representatives on a grid of \(10^{-12}\), allowing one grid unit per entry. Independent matrix exponentials check proportionality on all 754 paths.

There are 370 singletons with total weight .56931639 and 123, 19, 19, 1 classes of sizes two through five. Under the strict prior, summing the largest prior weight in each class gives limiting best guess .75194231. The 94 classes certifying a rank pass carry .14838031. Twelve classes mix passes and failures. For example, from BC/AD to BE/AC, the two intermediate records AC/BD then BD/AC fail, while AC/BE then AE/BD pass. The conditional terminal readings coincide for every detector. Restricting access to the released system is essential.

**One copy without sorting.** Even a joint terminal measurement has success probability below .30863. In each final placement block the conditional success probabilities are at most one and sum to at most four, because each is bounded by the trace of its decision effect on that block. Sum the four largest path weights per placement. The [Lean lemmas](TerminalPaths.lean) prove this weighted inequality and the equal-class bound. The finite counts and ranks are separate interval checks. These results preserve the supplied monitoring, launch support and ruler. They establish neither a particular path for an unmarked run nor propagation in a reconstructed space.

## Replay from the research repository

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m "$m.terminal_paths" | cmp - "$k/terminal_paths.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_terminal_paths.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/TerminalPaths.lean")
~~~
