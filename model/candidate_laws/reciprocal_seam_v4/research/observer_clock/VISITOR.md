# What does the Level 3 visitor measure?

**The three transition lines persist on links with zero transverse field response.** A different set of readings nearby detects two independent transverse responses. The distinction matters for [row 23](../../openwave/row_23/README.md). Counting lines in a spectrum does not count independent probe scales.

[Calculation](visitor.py) · [Records](visitor.json) · [Visitor protocol and controls](../scale/README.md) · [Local action](matter.py)

## Which contacts respond to a field impulse?

Use the registered Level 3 component of observer 0, seed 2026120113, release `20261203-electric-seams-v1`. Check the [parent chart](../../../reciprocal_seam/openwave/row_29/forced_step/forced_step.py) against the deposited archive. The run manifest SHA-256 is `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The wiring is archived. All trials below are calculated follow-ups.

On separate copies apply one signed unit on a seam, with the corresponding balanced source at its ends. Start the face reading at zero. Each observer reports its outward electric difference between launch and one field step later against the blank control. Record the lower address's sign. The other end reads the opposite. One field step per matched comparison is supplied. Let K denote initial minus final electric readings, one column per pulse.

| Seam | Faces in signed order (+, −) | K diagonal |
|---|---|---:|
| 100–120, 100–103, 100–152 | 34, 34 | 0 |
| 101–103 | 44, 34 | 8/135 |
| 102–103 | 34, 44 | 8/135 |
| 101–109 | 46, 44 | 4/27 |
| 101–122 | 34, 46 | 2/15 |

The first three are graph bridges. Both signs refer to the same face, so each entire electric response column vanishes. The two other contacts at 103 detect opposite copies of one response. Take the columns at 101–103 and 101–109. Their cross reading is −1/27. Their principal determinant is 1/135, so they are independent. At 103 the remaining column is minus the first. At 101 the three outgoing columns sum to zero because a pure potential difference produces no circulation. Those predictions agree exactly with direct impulses on 102–103 and 101–122 across all 3,342 held entries. This establishes rank two on the seven selected inputs. The two calibration links were chosen after inspecting the chart. This is a consistency test.

## Can the same action predict the visitor?

In the [two-contact trial](../scale/test_second.py) the lower can move among 100, 120 and 103. The others are neutral uppers. The writer setting y is zero or one. Map the three addresses of the [address action](matter.py) to 103, 100, 120 respectively. In that orientation the initial fields for a lower at 100 are (0, 3−y). The sign on the second link reverses. Visits on 100–120 and then 100–103 make one cycle of two matched counts.

For each writer setting the resulting period matrix agrees with the independent local rotations to absolute tolerance 10⁻¹⁴. Use the original signed launch and the same mixture of ages. Predict the prices from the probability at 103 and compare with the original terminal exchange of the second visitor. The timing packets that cancel two or three lines use the same declared detector and age weights as before. The three-line cancellation gives 1.061621519 at each of the three shifts. The measured lines are 0.879931, 1.409043 and 2.288974 radians per cycle with the writer active. Parking idle phases changes them to 0.862161, 1.424757 and 2.286918. At absolute error below 0.0088 radians per cycle the first line distinguishes those two settings. The calculation has no new fitted rate.

Both contacts acting freely are bridges, so this measurement is insensitive to the transverse stiffness of the source-free step at fixed electric phase. The booked writer and meter use nonbridges as well. Their operations have no intervening field evolution in this protocol. No claim follows about the response to driving those contacts through a field step. Testing running still needs independently calibrated scales, an onset prediction from the lightest charged excitation, and a held change that survives the measured timing and geometry controls.

From the research root, omit `--mounted` for the deposited archive alone.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.observer_clock.visitor --mounted
