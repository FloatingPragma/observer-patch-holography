# Which readings give the receivers a common event?

**Homes 0 and 319 can align local report counts without a
common time origin.** Mix 15,360 fragments of eleven reports
from 48 Level 2 settlements. Hide the preparation, home, partners
and starting report of each fragment. The signs and relative
magnitudes of the opening comparisons recover 48 connected groups
of 320 homes. Within each group all relative offsets are fixed.
The reader pairs 23,036 of 23,040 contacts. Supplying the number
of independent preparations resolves the last four.

The result uses repeated copies of the same opening comparison.
A separate experiment uses **unrelated** preparations to recover
the surface and constrain the clocks. There are two possible
alignments even with the declared apparatus. Neither experiment
assigns a proper duration to a report.

[Local offsets](OFFSETS.md) · [Surface derivation](METHOD.md)
· [Measurements and manifests](results.json) · [Finite algebra](Meters.lean)

## 1 · What is available to each receiver?

Use Unison Spindle and the matched Loom control. The final law
remains open. Each run settles in the standalone Collider.
Both receivers get the same active records. Check the two
deliveries and the replay of each run. Count the common field
once. Test each hand separately.

Give receiver 0 the [contact panel](../contact_echo/PANEL.md)
and 319 the [relay panel](../contact_echo/RELAY_PLAN.md). Each
uses 576 starts for reconstruction and 192 for comparison.
Different names and sign conventions hide the correspondence.
The [design](PLAN.md) uses stable meter identities within a
bank. Both panels have served earlier experiments. A pilot
includes aggregate measurements from all four parts of the
first bank. The [further comparison](COMMON_PLAN.md) uses
48 separate starts booked before generation.

## 2a · What does one receiver recover?

**Connections.** Give the reader the transfer and electric
readings at each anonymous contact and a separate list of loop
readings. Assume a fixed linear response to at most two loops
per contact, with the detector calibration of the law. Each bank
identifies all 960 signed terms with arbitrary response strengths
at width four. A coarser error bound leaves one term unresolved
at receiver 319. Removing the already conditioned meter from the
noise bound raises the lowest score there from 5.62 to 6.27 at
the same cutoff of 5.75. The [derivation](METHOD.md) gives the
simultaneous risk bound and the scope of the calculation.

With the additional bound of 0.4 per response, each entry gives
the number of contacts with both terms resolved, out of 480.

| Reports per block | 1 | 2 | 4 | 8 | 16 |
|---|---:|---:|---:|---:|---:|
| Receiver 0 | 337 | 480 | 480 | 0 | 0 |
| Receiver 319 | 345 | 480 | 480 | 0 | 0 |

**Hidden electric readings.** Use two divided by the recovered
degree for the magnitude. At width four the whitened squared
errors pass the two-sided test at 0.001 in each bank. Both
controls fail. Values are rounded to the nearest integer.

| Receiver | Degrees of freedom | Same report | One report late | Shuffled loops |
|---|---:|---:|---:|---:|
| 0 | 1,875,360 | 1,877,274 | 1,955,996 | 2,225,834 |
| 319 | 1,804,800 | 1,802,270 | 1,880,349 | 2,140,988 |

**Which home?** Complete the triangles in the recovered graph.
Match their signed transfers against a separately released list
of load changes. Each triangle has one home and orientation.
In the test starts use only the three closing electric readings
to estimate the load change from the opening. The aggregate
response at every home in both banks agrees with unit gain
and excludes both zero and the preceding report's mean within
the stated six-standard-error test. The weakest separation
from the delayed mean is 7.53 standard errors.

**How far does the hand turn?** Supply the contact order, opening
contrasts, exchanges and [instrument design](HAND_PLAN.md)
after inferring the connections. Hide the placement and both
angles. Predict first-report hands from the earlier parts. The
table gives outer intervals in radians modulo a turn. Each row
uses a risk limit of 0.001 for excluding the true setting.

| Receiver | Law | Signs | Triplet plane | Doublet |
|---|---|---:|---:|---:|
| 0 | Spindle | 29,044 | [0.355, 0.682] | [1.254, 1.482] |
| 319 | Spindle | 29,393 | [0.263, 0.623] | [1.182, 1.436] |
| 0 | Loom | 29,044 | [−0.205, 0.192] | [0.375, 0.677] |
| 319 | Loom | 29,393 | [−0.182, 0.173] | [0.400, 0.671] |

**A separate prediction.** On the 48 further starts, use the
angles learned separately by each receiver. Both forecasts
face the same 7,633 first-report signs per law. For Spindle
the respective plane enclosures are [0.149, 0.838] and
[0.171, 0.819]. Both exclude a stopped plane, even with the
doublet angle free. Both Loom tests admit the stopped plane.
In all four tests the prescribed setting passes and the other
law's setting fails. These estimates assume one pair of angles
throughout each sample. They calibrate the response at an
opening. They give no independent duration between openings.

## 2b · How much agreement follows?

Both banks give 162 vertices, 480 edges and 320 triangular faces.
Twelve vertices have degree five, the rest six. The triangles
form a closed connected surface with Euler characteristic two.
The sphere has 120 possible correspondences. One ordered triangle
fixes a map. A degree-five vertex, one of its neighbors and one
of the two triangles on that edge give at most 12 × 5 × 2
choices. All occur. Two agreed corners fix one map for 11,280
of the 13,041 possible pairs.

For each law, the predicted hand signs leave two placements
per bank with identical pulses and analyzer settings. Freeing
the analyzer at every home leaves four placements, even when
the test allows a separate linear response at each home.
The two banks then have two or four relative maps respectively.
Every single home has a different image under each remaining map.
An agreed home would fix the correspondence.

**What if the receivers compare one shared history?** For each
of the 48 further starts, let receiver 0 offer a single anonymous
home's string. Receiver 319 checks the possible images against its
own copy. Count how many of the 15,360 choices give just one map.
The hand string includes absences. These overlapping comparisons
are a census of the archive.

| String | Surface alone | Free analyzers | Declared apparatus |
|---|---:|---:|---:|
| Eight Spindle reports | 2,974 | 14,017 | 14,814 |
| Full Spindle hand | 5,358 | 15,283 | 15,336 |
| Full Loom hand | 5,353 | 15,279 | 15,332 |
| Full load changes | 5,515 | 15,293 | 15,336 |

All unique matches agree with the disclosed map. Shifting receiver
319 to the next preparation in cyclic order produces **494 false
unique maps** on the eight-report Spindle comparison with the
declared apparatus. The [opening experiment](OFFSETS.md) gives
a test of which events are shared. Its clock correspondences
leave the duration, distance and any gravitational change of
either open.

## Replay

Use the clean [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the linked revision. The first two commands regenerate the earlier
panels. With existing runs, omit them and the generation option.
The [results](results.json) bind all 18 manifest SHA-256 values.
The first two panels use Level 2 seeds 3426093 through 4193093
and 4194093 through 4961093. The third uses 4962093 through
5009093. Each advances by 1,000. The [independent check](crosscheck.py)
lifts the symmetries of the twelve original corners and compares
first differences in the unblinded records.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.contact_echo.panel" temp/contacts "$LDC" --workers 4
python -B -m "$p.contact_echo.panel" temp/relays "$LDC" --workers 4 --relay
python -B -m "$p.surface_recovery" temp/contacts temp/relays temp/shared --generate "$LDC" --workers 4 --out temp/results.json
python -B -m "$p.surface_recovery.crosscheck" temp/shared
python -B -m "$p.surface_recovery.openings" temp/shared --out temp/openings.json
python -B -m "$p.surface_recovery.offsets" temp/shared --out temp/offsets.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/surface_recovery
lean model/candidate_laws/unison_spindle/surface_recovery/Meters.lean
~~~
