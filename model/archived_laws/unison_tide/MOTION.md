# Do solitary load differences end at the slower hand?

**1 and 2a · Retrospective comparison.** On the two existing no-launch
Tide panels, home 0 and the last home compare every delivered contact
on the originating journals through settlement. The
[reader](motion.py) verifies matching active receipts and applies the
[Counter transport test](../unison_dwell/MOTION.md) with Tide's own
clock settings. Neither Tide panel was booked specifically for this test.

For write \(j\ge1\), reconstruct the incident averages \(u\) from
the opening labels and \(j-1\) local averaging steps. The supplied
[hand calibration](PLAN.md) uses
\(d=(1+\exp(\sqrt j\,u))^{-1}\) at each corner and phase increment
\((\pi/6)\operatorname{mean}_{\rm face}\sqrt d\) at each home.
Slower means a smaller increment. Use these predictable settings,
without selecting on a later hand outcome, transfer or survival.
Treat differences of at most \(10^{-10}\) radians as ties.
The [cross-check](test_motion.py) replays local sums and reads the
opposite endpoint copies. No solitary gap lies between \(10^{-13}\)
and \(6\times10^{-10}\) radians on these records.

Count a contact as solitary when exactly one home differs from load
one just before that comparison. Record which home has the difference
afterward, including both vacancies and doubles. Keep ties in the
movement count. Omit them only from the directional comparison.

| [Result](motion.json) | [First eight](manifest.json) | [Separate eight](repeat_manifest.json) |
|---|---:|---:|
| Active writes | 400 | 944 |
| All contacts | 165,360 | 453,120 |
| Moved / solitary | 6,599 / 13,121 | 11,819 / 23,598 |
| Tied hand settings among solitary | 193 | 313 |
| Ended slower / unequal | 6,469 / 12,928 | 11,495 / 23,285 |
| Ended slower, separate 95% interval | 50.04% [48.34%, 51.74%] | 49.37% [48.07%, 50.66%] |
| Fair forecast gain over 55% slower, nats | 63.96 | 146.61 |
| Fair forecast gain over 45% slower, nats | 65.97 | 87.41 |
| Like differences / opposite pairs | 327 / 203 | 455 / 332 |
| One-write squared error, pair averaging / frozen loads | 3,523.56 / 7,988 | 6,317.48 / 14,280 |

The intervals invert the uniform-mixture likelihood ratio at 20 for
a common conditional probability, allowing the observed random stops.
They are separate exploratory intervals. Each write forecast applies
pair averaging in appointment order to its opening loads. The
[contrast](../unison/candidate.py) cancels the shared signal and leaves
a fresh fair sign. Even within a write, the current loads and hand
order are predictable before this sign. Changing only Tide's common
meter signal or hand calibration leaves the load trajectory unchanged
for the same signs and appointments.

Neither panel resolves a bias toward slower hands in this comparison.
Two like differences have ambiguous identity and opposite differences
annihilate. The test supplies neither a persistent particle trajectory
nor a verdict on the motion of a separately identified field signal.
