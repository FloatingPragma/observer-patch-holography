# Two observers add agreed records while their measured range stays fixed

Two stationary dimer owners alternately choose a sign, send it and acknowledge the sign they read. Their continuously evolving field carries four successive marks. Across the 16 possible choice histories, both owners recover the same four signs. In one example their common record grows from **+** to **+−** to **+−−+**. Every acknowledged exchange gives the same corrected electric radar distance of one local phase-landmark unit. This establishes on the tested apparatus that adding shared records does not by itself require a change in the observers' measured range. [Complete signed readings](shared_range.json)

| Owners | First signed tap gains in the two directions | Incorrect sign decisions using unsubtracted taps | Incorrect sign decisions with matched comparisons |
| --- | --- | --- | --- |
| 82 and 94, Level 2 | +2/9 and −2/9 | 22 of 60 | 0 of 60 |
| 1597173372 and 1597173375, Level 202 | +1/9 and −1/9 | 28 of 60 | 0 of 60 |

The owners, taps, phase hands and enrolled windings come from the stationary dimer survey. Both cuts of Level 202 give the same native apparatus. This replay starts with a quiet signal field on that chart. The earlier survey tested the superposed signal against the original source backgrounds. The rotor of each hand is a separately commissioned electric mode read at its owner's private tap. The local inverse compares consecutive normalized flux readings. Its nine distinguishable landmarks suffice for four full round trips. [Dimer survey and calibration](ranging.md)

## Which comparison establishes a shared sign?

The first owner chooses the first and third signs, and the second owner chooses the second and fourth. At each fork the two choices begin with the field remaining from the entire preceding conversation, including its magnetic flux and previous replies. The completed pilot winding changes the actual current field by native exchanges and restores the transmitter's stock labels. Past marks continue to propagate.

The receiver compares its private tap against a copy with the identical preceding history on which the current sender withholds the new mark. It divides the difference by the independently calibrated signed tap gain. It then acknowledges the decoded sign using the opposite winding. At the original sender a second control includes the new outward mark and withholds only its reply. Consequently the returned sign is readable even when the outgoing field is still present.

For example, after the first positive mark on Level 2, owner 94 chooses a negative sign. Owner 82 reads 706/729 on its tap and 544/729 on the same-history control. The difference is +2/9. Dividing by the signed 94-to-82 gain of −2/9 gives −1. Owner 94 then reads 11576/6561 with the acknowledgment and 10118/6561 with the return withheld. The +2/9 difference decodes the negative sign under the agreed return convention. The local emission, reception, turn and final reception landmarks are 2, 3, 3 and 4. Both owners recover **+−** from their own readings. [Exact per-prefix marks and phase pairs](shared_range.json)

There are 1, 2, 4, 8 and 16 distinct agreed strings after respectively 0, 1, 2, 3 and 4 choices. A **single** history accumulates respectively 0, 1, 2, 3 and 4 acknowledged marks. The 60 sign comparisons per level consist of 30 different one-step extensions of histories, each with one remote read and one return read. The two sign choices are controlled inputs. No stochastic entropy rate is inferred.

## Resolution and controls

Each accepted round costs two sender phase increments with an immediate reply. Delaying the second reply by one receiver landmark changes the time marks to 2, 3, 4 and 5. The raw half-return changes to 1½ and the turnaround-corrected half-return stays 1. Withholding or reversing the acknowledgment leaves the same valid remote measurement but prevents agreement in that round.

The smallest received or returned tap difference in the completed trials is 1/9. An absolute error at most 1/100 on each raw flux read guarantees a difference error at most 1/50, preserving the sign. The previous phase calibration permits normalized component errors below 0.030 for distinguishing clock landmarks in this window. Travel is resolved in one-landmark increments. A change wholly inside an increment is unresolved. Each comparison uses matched apparatus replicas with the same prefix. Winding-preparation times lie outside the declared flight measurement. This finite result concerns shared recorded histories of two named owners and their commissioned radar ruler. It supplies neither a cosmological distance measurement nor a homogeneous proper-length strain.

Run the replay from the research checkout. The pinned dimer survey receipt supplies the native wiring, so the repeated-message comparison can run without the external archive.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.strain.shared_range
~~~
