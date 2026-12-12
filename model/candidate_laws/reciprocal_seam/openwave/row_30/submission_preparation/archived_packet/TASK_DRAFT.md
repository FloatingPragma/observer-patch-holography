# Draft task: OW-30 signed frequencies about a conical crossing

**Unfiled draft, on HOLD with the package.** This document makes a future in-platform reproduction concrete. It is no upstream task identifier, no prospective registration and no owner authorization to send. Every result below is already known, so a later run of these gates is a reproduction ([caution 7.45](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#745-do-not-count-a-registration-that-precedes-a-known-replay)). A run that could carry new weight for the row is experiment E30-A or E30-B of the [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_30.md#the-experiment), registered before it runs.

## Inputs

| Input | Value |
| --- | --- |
| Candidate | Reciprocal Seam, source revision `8c75dd3273f23d10492b805878f27eda9b87b2d2` |
| Construction | The motif of Level 202 owner 1431127786, mouths 0, 2, 8, repeated on the two-owner tangent, period N = 384, all 30 internal bonds and three mouths open; contrast coefficient 8 and exchange coefficient 1 on every active bond; one time-independent exposure |
| Preparation | One neutral load-one upper weak stock on vacant ports; reference parked at K = (256, 128); phase plates at (h, j) = (1, 0), (1, 2), (4, 2), (1, −2); packet envelope at index 266, standard deviation two bins, transverse index 128 |
| Instruments | Coarse window [40, 41); translation readers; current reader; path interferometer with 14 waits of 2^0 to 2^13 ticks; dimer clock with π exposure per tick and controller range 0 ≤ T ≤ 4π; column detectors after 1,024 ticks |
| Statistics | 2^25 draws per bank, 2^32 grid, at most 320 marginals, simultaneous coverage 99% |
| Data | The five receipts of [data/](data/), bound in [PIN.md](PIN.md) |

## Gates with numbers

| Gate | Pass condition | Rejection |
| --- | --- | --- |
| Spectral map | P has 7 simple real roots sharing none with Q or L; L has degree 10; the valley lies in [40.6046176983, 40.6046176984]; s = 0.0028113373 | Any other count or value |
| Uniform bound | All 36 refinement modes within $a(B/352+C(r+aB)^2)$, C = 51/21807104 | Any mode outside |
| Winding fits | Fitted c between 0.95592 and 1.01399 of s·a; gap over (√3/2)·s·a at 0, 1.00236, 2.00936, 3.02096, 4.03707, 6.08260, 1.99046 for η = 0, 1, 2, 3, 4, 6, −2; largest held-out relative miss 1.911 × 10⁻⁴ | A change in any value at the stated precision |
| Current calibration | s ∈ [0.002780320, 0.002836968] | Another interval |
| Clock | T ∈ [3.137469362, 3.143220694]; the 3π scale rejected | T excludes π, or 3π accepted |
| Held lines | Unique translation indices (257, 128), (257, 130), (260, 130), (257, 126); each signed interval excludes zero with the branch's sign; each overlaps its forecast; the computed lines 45,999.9, 80,047.8, 157,816.4, 122,432.9 (10⁻⁹ per exposure) inside forecast and both intervals | Any disjoint interval, sign error or ambiguous index |
| Packet | Released means −8.97816 and +8.98428, quiet +0.00131, radius 0.156 | Released means within the radius of the quiet control |
| Settled face | Neutral contrasts unchanged at 1 and 4 waits for m = 0, 1, 2; charged contrasts 0 after 1 or 4 waits and restored after the inverse field steps | Any neutral advance; a charged fringe that survives |

## Controls

The ordinary primary service on the same stock and reader; the quarter-turn and same-arm references; the 3π clock; the archived wiring and enrollment on the Level 1 sphere; the five mutations of [headline.py](headline.py). The control that returns the same answer, the gapless two-dimensional reading of the same frequencies, is reported with the result. [CONTROLS.md](CONTROLS.md)

## Execution after a real registration

1. Publish the source commit and the package manifest. Record the upstream task identifier and pushed timestamps in a separate registration record.
2. File the task with the OpenWave maintainers through their process before the run.
3. From a clean copy run `python3 -I -B openwave/30/headline.py` and the research replays named in [METHOD_NOTE.md](METHOD_NOTE.md). Keep stdout, exit status and every failed or inconclusive attempt.
4. An independent reviewer compares the outputs with these gates and with the exact outgoing wording.

The maintainers decide candidate adoption and every mark.
