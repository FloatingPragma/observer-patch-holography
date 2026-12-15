# What does an earlier return measure?

**V can detect G's entropy variation from the first nine writes. Skipping one check can give either sign for the change of mean duration.** Keeping all checks gives an exact sum rule. Every holder then contributes equally to the accumulated vacancy time. Even allowing arbitrary fixed one-site and pair readings at each stage, their integrated means cannot supply the required area change.

[Predictions](return_clock.json) · [Calculation](return_clock.py) · [Interval and colour checks](test_return_clock.py) · [Independent entropy comparison](local_ceiling.md)

## 2a · One return, three ways to watch

Use [G's two parity answers](blank_capacity.md) from the [nine-holder trial](nested_screen.md). On a fresh copy transfer only the local three-colour input to the four-holder path I–G–H–V. This supplied apparatus isolates the end from its former exterior. V starts vacant. All three internal electric readings start at zero, the exterior fixed. These are simulated follow-ups on Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The priorities 9, 11, 35 come from [G](seven_registration.json) and the [terminal link](../row_27/aperture_delay.json).

Repeat GI, GH, HV. V counts its own continuing writes including waits from release. After each HV visit ask whether V is vacant. Stop at the first yes, including a stay. Keep coherence within a no. On separate copies omit the question at just one stated write, or measure there and continue regardless of the answer. Neither operation removes a visit or a tick. Retain every trial.

| Mean writes at V | Selected | Blank | Remaining | Slope per unit of G's switch frequency |
|---|---:|---:|---:|---:|
| Every question | 12 | 12 | 12 | 0 |
| Omit at 3 | 24.439711 | 24.384529 | 24.274167 | +.993260 |
| Measure and ignore at 3 | 18.000045 | 18.000045 | 18.000045 | 0 |
| Omit at 6 | 13.964802 | 13.992340 | 14.047416 | −.495682 |
| Measure and ignore at 6 | 13.499989 | 13.499989 | 13.499989 | 0 |

With every question, the first two hit rates agree across all three groups. A **first yes at nine** has probability .03126182, .02779097 and .02084925 respectively. Errors below .005 on each outer rate resolve the sign. The [matched family](matched_sources.md) has switch excess z relative to the blank. This event has slope .06247542303 per z and predicts the logical entropy slope by multiplying by `−(3 ln 3 / 10) / .06247542303`. This conversion uses the proved class comparison on this family. It gives no conversion to proper area. At the opposite high and low settings without the parity questions the predicted difference in this rate is only .00005784. The BFA-only change predicts zero.

## 2b · A sum rule for any fixed local survey

Order the three occupied slots from I towards V, omitting the hole. Let ρ be the prepared triple in this order. On this family it is a mixture uniform on the symmetric, mixed and alternating sectors with weights
\[
 (10/27-2z/3,\quad16/27+4z/3,\quad1/27-2z/3).
\]
In particular each one-site and two-site reduction is independent of z. Use the direct sum D of four copies of ρ, one for each hole position. This is an accounting identity for expected visit counts. Its trace is four.

Every elementary contact preserves D. Two occupied neighbours exchange by a function of their swap, which commutes with ρ. A move past the vacancy preserves the order of all occupied slots and mixes two identical copies. The electric cost depends only on the vacancy position. Write U for a complete sweep, P for the vacancy at V and Q for a miss. Then
\[
 D=PDP+(QU)D(QU)^\dagger,\qquad
 \sum_{k\ge0}(QU)^k PDP\,[(QU)^k]^\dagger=D .
\]
There is no permanent miss. A unit-modulus eigenvector of QU would have to be an eigenvector of U with no component at V. The nonzero transfer at HV then forces zero amplitude at H just before and just after HV. By the eigenvector relation H was also empty of vacancy amplitude at the start. Working backwards through GH and GI removes G and I in turn. In finite dimension the remainder therefore tends to zero.

The sum describes trials still running **before** each sweep. Its trace gives four sweeps or twelve writes. Any prefix of the sweep also preserves D. Thus at each of the three stages every vacancy position contributes one expected visit summed over the run. The same argument applies to any fixed single or pair detector, including the incident electric link. Sample each requested record on a fresh copy just before stopping that copy, with earlier standard checks and zero contribution from already stopped trials. A joint score on the two sides of a single contact is included when it uses only that pair and its local electric reading. Weights can differ between places and stages but must repeat each sweep.

This excludes every area or volume inferred just from those integrated means on this path. Even with a constant inferred volume, the predicted selected minus remaining area in entropy units is [ln(3)/20](blank_capacity.md). The response here is exactly zero. The proof leaves time bins, comparisons of several contacts, different arms of the source and independently measured changes of the clock weights open. Identifying vacancy time with a proper volume would itself require a separate calibration.

## Why ignoring and omitting differ

Let \(R=\sum_{k\ge0}[(QU)^k]^\dagger(QU)^k\) and \(B_j=U(QU)^{j-1}P\). With a question omitted at sweep j the change in expected sweeps is the expectation of
\[
 B_j^\dagger (R-QRQ) B_j.
\]
Measuring and ignoring leaves only \(B_j^\dagger PRP B_j\). At the first two checks the returning branch has just one vacancy route, a scalar amplitude times a permutation-generated unitary on the colours. Conditional on returning, the triple therefore has the same statistics. Continuing after the answer adds twelve writes times the first-hit probability. Omitting also retains the interference between the returning and surviving paths. Its effect reverses between the two detector choices above with the very same contacts and clocks.

The calculation sums 512 terms by doubling. Independent interval arithmetic in each permutation sector bounds the squared norm of the remaining power by \(10^{-18}\). Grouping the tail in blocks of 512 bounds its norm by \(512\cdot10^{-18}/(1-10^{-18})\). The check also replays all 27 colour inputs with the v4 contact generator and checks the pair reductions. The comparison concerns a charge detector. It supplies no source-dependent lapse or free-fall measurement.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.return_clock` at repository root.
