# Test the native cubic candidate against two local references

At three keyed offers and 128 held sweeps, three repetitions of the original marked word almost restore the moved end. The two stations bound the mean-square return error between 0.00189 and 0.00230. The one-word reading nevertheless excludes a scalar colour centre. Its zero-debit middle-rung overlap is about \(-0.1123\) with a signed imaginary quadrature consistent with zero. Either nontrivial cubic scalar would give an imaginary quadrature of magnitude 0.8660. For the registered word, the finite implication excludes both phases exactly. [Protocol](DESIGN.md) · [Joined records](records.json)

## Compare each rail against the independently parked clock

Use the original upper pair enrolled on the level-202 slice at sweep 48. At the placements distinguished by two and three keyed half-return offers, replay the posted words from sweep 54 up to waits 0, 128 and 512. The sensing rail and protected duplicate separately replay the same archived marked rotation. A third bypass holds the moved-end clock rung unchanged. The home rail receives the same booked turn in each pairwise comparison. Independent sharp batteries record the endpoint debits. Both stations keep every commissioning stop and join the real or quarter-turn lamp to both endpoint matter and work records. The rail control, coherent split and protected bypass are supplied. [Transported pair and range bookings](../ranged_extraction/README.md) · [Previous sensing-rail comparison](../local_centre_witness/README.md)

Select the moved terminal middle rung and zero debit from the joined table. Local energy conservation identifies the incoming middle rung in that bin. It occurs with weight one half in the original pair. Twice the signed lamp contribution of that bin, with every other outcome counted as zero, gives the real or imaginary return amplitude against the parked bypass. The threefold recurrence is measured separately from the full marked-versus-parked bank. If the real bright-minus-dark mean is \(X\), its mean-square return error is \(2-2X\) on the original moved preparation, so four times the dark probability measures the miss. The threefold trial repeats the same posted word three times under controlled replay.

## Read the phase and work records

The following values round the averages of the two simulated stations. The banks are independent seeded counts from the finite detector laws on the archived pair. The middle-rung quadratures have a simultaneous 99% counting half-width at most 0.0041. The parked bypass phase calibration allows an additional 0.00054 radians. Every observed no-added-phase imaginary estimate has magnitude below 0.0015 across the marked and clear trials and their repetitions. The clear trial runs the same posted order on the supplied clear-sector preparation with the same clock rungs. [Counts-only decoder](verify.py)

| Keyed offers | Held sweeps | Marked real middle-rung return | Clear real middle-rung return | Mean-square error after three marked repeats |
| ---: | ---: | ---: | ---: | ---: |
| 2 or 3 | 0 | 1.000 | 1.000 | 0 |
| 2 | 128 | 0.236 | −0.470 | 2.040 |
| 2 | 512 | 0.689 | −0.409 | 2.626 |
| 3 | 128 | −0.112 | −0.453 | 0.0021 |
| 3 | 512 | −0.152 | 0.847 | 0.160 |

The marked and clear blocks move different quantities of recorded local work under their respective replayed turns. For example, at three offers and 128 sweeps the moved meter records mean debits of approximately 0.556 and 0.726 rungs. At 512 sweeps those means are about 0.576 and 0.076. The installed scalar leaves the entire matter and debit histogram unchanged at each placement. Each local debit equals that endpoint's terminal rung minus initial rung. These are differences of local work under the commissioned metered rotations. Connecting them to a native shared load requires a separate carrier and readout.

One phase confined to the protected duplicate can imitate a sensing-only phase in the original two-rail comparison. The third bypass separates the two at every wait and both keyed placements. At three offers and 128 sweeps an installed positive cubic phase changes the sensing-versus-bypass imaginary reading to about \(-0.0972\), whereas the single spoiled reference gives a reading close to zero. A phase shared by all three rails leaves every law unchanged. Applying the inverse phase to both references reproduces a sensing-only phase up to a common factor. The complete three pairwise laws, including both work words, then agree exactly. Independent reference protection is a physical premise for turning the local phase into a source identification.

## What the finite result excludes

The middle clock rung has a real physical representative. Each marked block on the archived word is a real three-dimensional rotation. The same holds for the clear block on its supplied comparison. Multiplying the posted real blocks preserves reality. The overlap of the real rung with any such word therefore has zero imaginary part, regardless of how closely the word returns after three repetitions. Its squared distance from either primitive cubic scalar is at least \(3/4\) on that rung from the imaginary quadrature alone. The experiment identifies this particular rung and real word on the original source. [Finite real-word and reference identities](ProtectedNativeCentre.lean) · [Archive and detector replay](__main__.py)

**OW-22 remains Partial.** The third bypass closes the single-spoiled-reference discrimination on this calibrated bench. The native real marked-block word cannot supply the required scalar centre on the enrolled pair. The next native test needs a source-linked operation outside this real-word family, independent protection against a joint reference shift, and a separate native shared-load record at calibrated physical distances.

From the RER root, run the archive replay, counts-only decoder and finite proof.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.protected_native_centre
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.protected_native_centre.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/protected_native_centre/ProtectedNativeCentre.lean)
~~~
