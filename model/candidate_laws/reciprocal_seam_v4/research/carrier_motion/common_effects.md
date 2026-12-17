# One probability bound for every finite follow-up

**2a · What can A and E predict?** Observer A (1597171498) and observer E (1597171516) separately read their original colour after delays of 0 through 143 local cycles on fresh copies. Their [recorded counts](birth_beat_signs.json) bound the discrepancy for **every event of every common calibrated finite instrument tree on one release**, including choices made after earlier outcomes. This bounds total variation of a whole history law without multiplying by the number of branches.

| Which launch alternatives must agree with the records? | Maximum probability discrepancy |
| --- | ---: |
| Each must pass its own home's scan and its own release test only | .014461 |
| Each must also pass both endpoint support tests at release | .0003211 |
| Each is independently known to have neither exceptional mark at A or E at release | .00001945 |

These are internal OPH predictions for the [strict release](BIRTH.md), conditional on the calibration below. There is no comparison here with human laboratory data.

[Calculation](common_effects.py) · [Receipt](common_effects.json) · [Independent checks](test_common_effects.py) · [Endpoint basis](drift_signal.md)

## The finite implication

Use the same twenty ordered placements, exterior data and calibrated cycle \(U\) as [the unmarked comparison](drift_signal.py). With \(P\) the local colour test, a rate at delay \(n\) reads \((U^n)^*PU^n\). Use orthonormal real coordinates for Hermitian comparisons, with diagonal entries and \(\sqrt2\) times real and imaginary upper entries. The Euclidean norm is then the Frobenius norm.

A complete finite tree of calibrated completely positive instruments, including any active device memory and feed-forward, assigns an effect \(0\le B\le I\) to any union of leaves. Start with identity on the chosen leaves and zero on the others. Pull back through each outcome map and sum the branches. The result lies between zero and identity by completeness. For trace-one descriptions differing by \(X\), the event discrepancy is at most \(\|X\|_1/2\le\sqrt d\,\|X\|_F/2\) in dimension \(d\). This holds simultaneously for all events. Exact agreement of a spanning family gives exact agreement of every such comparison [by linearity](../../../../../Lean/Geometry/SourceTemporalObservation.lean). A classical record of transformed units or matched labels can be included by transporting all settings and events together.

The instrument and its active memory must have the same effective maps on the launch sector, with any extra ancillas in fixed preparations. The scans alone cannot establish that assumption. See the active memory control and finite protocol realization in [the construction paper](../../../../../paper/executable_observer_construction.tex). This bounds joint events on a single preparation. Conditioning on rare histories needs a probability denominator. Multiple fresh preparations, unknown update maps, mismatched physical durations and arbitrary extensions outside this sector require further comparisons.

## Independent support and joint support

**One home alone.** Its no-miss test leaves weight at most \(p=5.2\,10^{-12}\) outside its own twelve-word subspace at the stated sampling confidence. Write the 144 comparisons as columns \([M,L]\) for the supported block and the remaining coordinates. The omitted part of a density matrix has Frobenius norm at most \(\sqrt{2p}\), by positivity on the two diagonal blocks and their cross terms. Put \(R=M^{-1}\). The linear score \(Ry\) on the measured rates, padded by zeros, has trace one by the delay-zero row. Its distance from any compatible preparation is at most

\[
 \epsilon\left(\sum_i\left(\sum_j |R_{ij}|\right)^2\right)^{1/2}
 +(1+\|RL\|_F)\sqrt{2p}.
\]

At 192-bit interval precision the two gains are below 8816 and 423. Add both radii to the fitted separation \(<.00003088\) and apply the event bound with \(d=20\). The scores are linear estimators and need not themselves be positive. The bound compares all physical alternatives consistent with the stated observations.

**Both supports.** The two release projectors commute. When both support tests apply to each candidate, their intersection leaves weight outside at most \(2p\). The six ordered pairs on B,C,D span this intersection. Projecting and renormalizing costs at most \(t=\sqrt{2p}\) in event probability, by projecting a purification whose overlap with its normalized projection is at least \(\sqrt{1-2p}\). Take \(t=0\) when exact support is given. On the six-word block each home's first 36 rows are invertible. On all 144 the least singular values exceed .312 and .331 respectively, certified by positive interval pivots of \(M^\top M-s^2I\). Fit by least squares and project orthogonally onto the trace-one hyperplane. A single radius is

\[
 t+\frac{\sqrt6}2 \frac{12(\epsilon+t)}s.
\]

Add the two radii and the fitted event discrepancy below \(2.313\,10^{-7}\). The bilateral premise uses interchangeable preparations at the two endpoints or separate bilateral checks on each candidate. Independent unknown launch alternatives with only one support test each get the first line.

## What was checked

The [opening](opening.json) is Level 202 radius 3,000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The scans and [four-mark counts](birth_paths_signs.json) are simulated follow-ups. At preassigned tag 74 each rate has \(N=2^{48}\) binomial trials. With eleven-decimal rounding in the Collider generator `science/paired_space/birth_beat_signs.py` and the numerical allowance of the earlier comparison, take \(\epsilon=2.1\,10^{-7}\). The sampling failure bound for the 288 rates and two no-miss tests is \(576e^{-2N(2\,10^{-7})^2}+2e^{-N10^{-13}}<9.58\,10^{-8}\). The support allowance includes rounding and assumes the calibrated numerical propagation. The actual strict launch satisfies every rate within \(8.2\,10^{-8}\) in the interval check. Removing the launch coherence misses a rate by over .21 at each home.

**2b · Which histories agree?** The earlier matched tags give stops 0, 1, 2, 4 in local cycles. Project each first-mark diagonal onto the probability simplex and apply the calibrated marked transitions. Across all 160,000 possible ordered histories, including empty cells, both forecasts are within \(1.072\,10^{-6}\) total variation of the 3,204 occupied histories. The stock and electric reports decode the same copies. This empirical discrepancy is separate from the uniform inference bound. As an adaptive prediction, ask A after one cycle. Wait one more cycle on yes or two on no, then ask E. The two fitted four-branch scores differ by \(1.30\,10^{-8}\) or less in total variation. No counts for that adaptive program were used or collected. Cycle matching supplies no universal clock or conversion to optical time.

From RER run

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.common_effects
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_common_effects.py"
~~~
