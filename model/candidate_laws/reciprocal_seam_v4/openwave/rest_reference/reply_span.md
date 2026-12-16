# What would it take to reproduce every reply?

**Three schedules at 1370899719 determine every later adaptive charge experiment on this calibrated three-holder release.** A second test compares a different realization from a sharp launch. It needs a bound on the number of independent predictions the other realization can retain. Matching every unprobed charge snapshot alone fails.

[Simulated records](reply_span.json) · [Replay](reply_span.py) · [Interval checks](test_reply_span.py)

## 2a · The comparison to make

Specify the same preparations, local appointments, available choices, joint outputs, failures and accessible history in each description. For every allowed **fixed** list of choices require the same probabilities of entire output words. Choices include waiting without a measurement. Assume causal operation, so the current response cannot depend on whether later choices were prearranged or selected from earlier replies.

This is necessary and sufficient for agreement on every finite classical feedback experiment with that menu. Each leaf of a deterministic decision tree has exactly the probability of its word with those choices fixed. Sum the disjoint leaves for an event. For private randomness average over independent complete tapes, retaining any visible choices. Fixed lists are themselves allowed programs. Conditional probabilities agree on common positive-probability histories. A coherent controller, correlated setting labels or additional clocks require their own menu. Approximate agreement on individual lists need not give the same tolerance for a feedback tree.

For rational finite tapes [pushQ_comp and visible_condition_push](../../../../../Lean/InformationProjection/NativePathReference.lean) check coarse recording and visible conditioning. The [finite probe theorem](../../../../../Lean/EventAlgebra/FiniteProbeInstrumentSelection.lean) checks a different premise, the sure-event return map given trusted pure probes. Here the first test supplies the instrument. The second tests repeated records directly.

## A control that snapshots miss

Use seats 2,3,4 of [entry 1235](spatial_inputs.json), holders 1370901768, 1370899716, 1370899719. Level 202 r13952, seed 2026120202, shot 0, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. This is a calculated follow-up with no spatial extension. Park the remaining contacts. One lower and two vacancies have initial link readings f, −3−f when the lower is on the left. Include all electric writes. A sweep F=BA visits 23 then 34, two continuing records at each holder including waits. Supply matched releases, repetitions, detector and copy preparation.

At 4 ask whether the lower is present. Keep coherence between the two possibilities after a miss. On fresh copies compare the following two stationary mixtures in position order. With P the seat-4 projector, put

    z = tr(PF) − tr(F)/3,
    H = Hermitian part of i conjugate(z) F / |z|,
    X = H − I tr(H)/3,     ρ± = I/3 ± X/2.

The [interval check](test_reply_span.py) verifies absolute row sums of X below ½, hence positivity. These preparations commute with F. By construction X₄₄=0. Reflection exchanges A and B and sends F to its transpose because both gates are symmetric. The opposite end therefore has the same diagonal, and the trace fixes the middle. After A the product F becomes AB, again its transpose. Thus **all three position rates are ⅓ at every unprobed write**. Electric readings follow the position. Any first complete position measurement resets to the same ensemble with the same label probabilities.

Instead, ask only 4 at release. Stop on a hit. After a miss ask again at the indicated write. Report the joint miss-then-hit probability per launch.

| f | Write 2, either | Write 4, plus | Write 4, minus |
|---:|---:|---:|---:|
| −1 | .16665548 | .31708018 | .25472002 |
| 0 | .16656603 | .30399895 | .24263158 |

The first miss commutes through A. The next B can only transfer from 3 into 4, giving the same adjacent result. The later difference exceeds .061. An absolute error of .03 per joint probability still separates it. Resolving the two miss alternatives and forgetting which occurred erases the difference.

## Fixed law and calibrated instrument

Use three deterministic schedules, in **writes** from release, (4), (2,4,6), (0,2,4,6). Retain first-hit frequencies at every listed appointment and all failures. Pull back the eight hit effects to release, inserting I−P for each preceding miss. Together with normalization their rows in orthonormal Hermitian coordinates have determinant magnitude above .00014 on each field. They determine the preparation for every later test on this sector. For differences bounded by ε per rate, the inverse sends the eight-coordinate cube with zero normalization difference into a Hilbert–Schmidt ball of radius 39ε, checked on its vertices. Thus every later event on one launch differs by at most √3·39ε/2 < 34ε by trace distance, even with feedback.

These costs are sharp by write six for deterministic schedules using this binary detector. A hit resets the guide completely, so only the first-hit probabilities along the all-miss path supply independent numbers. The odd writes add nothing since A commutes with P. Before six there are at most three effective appointments, hence 2³−1=7 nonempty prefixes across all policies. Even at six, two distinct policies supply at most 4+3=7 distinct prefixes. Eight are necessary since arbitrary full-support preparations have eight real directions and each prefix probability is linear. A randomized program that records its setting can combine schedules.

## Different apparatus, sharp launch

Now launch the lower sharply at 4. Each letter advances one sweep. Write w for no question, y or n for a question with the specified answer. Let p(u) count all attempts yielding u under its prescribed schedule. Assume the infinite table p(uv) for arbitrary prefixes u and suffixes v has rank at most nine in each realization. This follows for a fixed three-site quantum instrument with no other memory by factoring through unnormalized Hermitian matrices. It is an independent premise for a candidate reproducing these records.

Use the empty word first on both lists, followed by

    prefixes   ww www w wnn wn nwn wwn nw
    suffixes   wwy wy wny wnny y ny nny nnny

Measure H=(p(uv)) and Hₐ=(p(uav)) for a=w,y,n. These require at most eight sweeps. The checked determinant exceeds 2.9 × 10⁻⁷. Hence rank nine is necessary. **Equality of the four tables suffices for every adaptive continuation** of this sharp launch with this menu. Indeed the sampled prefix rows span all rows. For x(u)=(p(uv)) on the listed suffixes the coefficients are x(u)H⁻¹. Applying the same combination at suffixes av gives x(ua)=x(u)H⁻¹Hₐ. Start at the first row of H and read column one. For example the held word w₅ n n w₃ n n n w y, subscripts denoting repetitions, gives .09186880 and .04624869 on the two settings. The other held words and direct comparisons are in the receipt.

[ReplySpan.lean](ReplySpan.lean) checks the exact implication. Its dimension premise is a factorization p(uv)=l(u)·r(v) with nine real coordinates per side, potentially different in each realization. The theorem `complete` recovers arbitrary blocks from their rows and columns on H. The theorem `all_scripts` propagates equality by prepending one letter at a time. The detector, causal interpretation, numerical determinant and error analysis are separate from this algebra.

For finite errors let K=‖H⁻¹‖ from row sup norm to row 1-norm. Checking the sign cube gives K<500. Entrywise error ε<1/500 implies invertibility and K′≤500/(1−500ε). One conservative event bound through L sweeps is 500ε(1+3LK′). To see it, write Tₐ=H⁻¹Hₐ. Any future event's column f obeys ‖f‖₁≤K since Hf lists joint event probabilities. In replacing one step after a prefix of probability p′, the coefficient norm ‖x′H′⁻¹‖₁≤p′K′. Use

    H′(T′ₐ−Tₐ) = ΔHₐ − ΔH Tₐ.

For up to two answers, the first term costs at most 2εK against their future columns. The sum of Tₐ times those columns is itself an event column, costing another εK. Sum over prefixes, then steps, and add εK for the initial row. This bound covers unconditional events. Rare conditional branches require their own denominator allowance.

Without a rank or continuation bound, an extra counter could switch behaviour just past any finite panel. The comparison covers this named home, sweep clock and instruments. Reproducing other observers' clocks, correlations or experimental data needs the corresponding joint records.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.reply_span"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reply_span"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/rest_reference/ReplySpan.lean)
~~~
