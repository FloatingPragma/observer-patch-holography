# Can the time needed to read a signal look like expansion?

**Yes, on the four settled Unison Loom spheres in this comparison.**
The receivers can recover a hidden opening across almost the whole
sky. An expanding ball predicts the subsequent readings well at
coarse resolution. A steady ball does about as well when the first
possible signal and the later rise in sensitivity have separate
timings. The data also give an upper bound on rapid expansion
under explicit clock and detector hypotheses.

This is a direct comparison of shared reports. It needs no
intermediate surface quantum field. The two meters measure loop
and electric responses. Their agreement here does not establish
a quantum field, physical depth or gravity. Loom is a candidate.
Arc remains the reference. The final law is open.

[Plan in stages](PROFILE_PLAN.md) · [Measurements and clock bounds](PROFILE_CLOCK.md)
· [Predictions and controls](PROFILE_FITS.md) · [Finite proofs](Profiles.lean)
· [Settled records](manifest.json) · [Archive](https://floatingpragma.ai/experiments/lss202-data.html#data-loom)

## 1 · What the receivers share

On L2-6093, 7093, 8093 and 9093, home 0 and home 319 verify the same
active records by origin, local write, transaction and corner or
seam address. The [manifest](manifest.json) has SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The four randomly initialized 320-home spheres settle after 165,
87, 66 and 44 active writes. Replay labels 1 to 44 after delivery.
The two inboxes can complete at different local versions. Equal
proper periods and a common opening are hypotheses for the chart.

## 2a · Can a distant group read five bits?

Hide a magnitude bit on each of the five seams of the first
opening at corner 0. Keep the signs and the other settings so the
load history and stopping rule are unchanged. Try all 32 words.
Five sixfold corners at 165.45 degrees on the supplied round
chart give the most distant such group. Use only their final
six loop reports in the window and the final six paired electric
reports on their 25 incident seams. No private trajectory or
second settlement enters.

| Rank of the recorded word, 1 is best | 6093 | 7093 | 8093 | 9093 | Joint rank out of 1,048,576 |
|---|---:|---:|---:|---:|---:|
| Loops | 1 | 1 | 1 | 5 | 17 |
| Electric pairs | 6 | 1 | 2 | 1 | 53 |
| Both | 1 | 1 | 1 | 1 | 1 |
| First six reports, both | 32 | 32 | 32 | 32 | 1,048,576 |

These are ranks of **actual readings** under the [calibrated
analyser](READER.md). Early reports give a complete tie. The
conditional independence test uses every equally likely assignment
across these four preparations, counting ties against success.
The first row is the primary comparison. The combined score uses
the same settings at both meters. This shows a channel for
information on the disclosed settings. It gives no flight time.

[Decoder](profile_tag.py) · [Every score](profile_tag.json)
· [Separate calculation](test_profile_readings.py)

## 2b · One travel law for two meters

The [earlier comparison](DELAYS.md) timed decisions. Here the
receivers replay how well the two possible settings can be
distinguished at each label, including before a decision. Use
twelve separate masks, each hiding **one** bit by disclosing
four parities. Average the signed measurements over the 18
remote sixfold angular classes. The wiring, measurement axes,
conditional response calibration and round chart are supplied.

Fit a common travel law and separate rising curves for the loop
and electric meters on 6093 and 7093. Predict 8093 and 9093
without changing them. The error below sums squared differences
in units of the measurement noise, including correlations.
Smaller is better. The 1,566 entries come from 18 angles times
44 loop and 43 paired electric labels. All the histories are
familiar. These are retrospective predictions on fixed splits.

| Source and timing rule | Chosen expansion per write | Expanding ball | Steady ball | Steady screen |
|---|---:|---:|---:|---:|
| Point, arrival sets the start | 0.050 | 1,674.7 | 1,970.2 | 1,745.0 |
| One edge, arrival sets the start | 0.030 | 1,626.8 | 1,714.6 | 1,660.1 |
| One edge and one extra write | 0.020 | 1,602.5 | 1,654.1 | 1,639.8 |
| One edge, earliest response from local repair | 0.010 | 1,557.5 | 1,559.4 | 1,629.4 |

**What changes the answer?** Each question affects the first
ring of corners at the opening. A point source gives the flight
model credit for explaining a change in sensitivity. The final
comparison uses the same limit from local repair for all
geometries. Each can fit a distinct time for the rise. The
expanding and steady scores differ by **1.94 with noise standard
deviation 9.17**. The two test histories favour different signs
of that difference. A contracting ball scores 1,550.6. A shrinking
screen with contact distance scores 1,558.9.

**How good is the approximation?** For the expanding fit in
the last row, a one-sided 95% upper bound on the root mean square
error of the conditional means is 0.332 noise units after
whitening, allowing 40 comparisons. A targeted test using the
calibrated response resolves a discrepancy of 10.08 standard
deviations. The steady model also fails this sharper test.
The coarse prediction is useful while the records distinguish
it from the full response. The [fit analysis](PROFILE_FITS.md)
gives the error definition, the detector controls and a static
account with exactly the same response curve as an expanding one.

## Which clocks fail?

In the flat expanding chart, write \(g\) for the logarithmic growth
of comoving observers' proper separation per active write. Try two
different hypotheses for the time on which a detector builds evidence.

* **Conformal time.** The measured ordering early and late at
  43.65 and 136.35 degrees conflicts with \(g\ge0.1\) for a common
  increasing response at fixed delays. The test needs no assigned
  radius. The electric measurements repeat the comparison.
* **Proper time.** At two angles the later reading is weaker even
  with a ten-write advantage. A third group farther away also
  hears the source. These observations exclude \(g\ge0.1\) under
  the point placement, common response and fixed comoving radii,
  even allowing the two radii to differ. Moving the effective
  source or varying the response by direction changes the test.

These are [conditional statistical exclusions](PROFILE_CLOCK.md),
with a finite implication for each. The proposed direct conversion
of the [calibrated hand](MODULAR_CLOCK.md) gives about 3.005 in
these units. It fails those joint hypotheses. Independent calibration of the hand and
measurement of
cosmological expansion remain open.

**The missing comparison.** Match two distinct launches on
the same route with a measured common response time or a bound on
its change. Compare their arrival gap and frequency on the same
calibrated hand. A static propagation delay with stable detector
lag and an expanding comoving route make different predictions
there. [Later choices](REMOTE.md) and the [return budget](ECHO_BUDGET.md)
limit which such comparisons fit the archive. The
[matched hand comparison](GAP_CLOCK.md) tests this prediction
on repeated commitments with the travel scale left explicit.

## Replay the predictions

From the repository root run

```sh
python -B -m model.candidate_laws.unison_loom.profile_view loom-profiles.html
```

Open the file locally. At 90 degrees and label 26 the loop reading
is 0.353 ± 0.055. The expanding and steady descriptions predict
0.307 and 0.308 with one edge and the local repair limit.
Change the first possible response to the fitted arrival. The
measurements stay fixed. Switch meters, change the bearing or
follow successive origin labels. The [builder](profile_view.py)
checks the scores against the archived fits.
