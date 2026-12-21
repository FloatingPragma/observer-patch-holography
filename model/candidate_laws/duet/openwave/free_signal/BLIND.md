# Predict the writer sign on new openings

**In the second sample the weighted response at 6 lies 3.42 null
standard deviations above zero.** The sign alone is a weak classifier.
Of 2,519 qualifying meetings it calls 1,244 correctly and 1,136 wrongly,
leaving 139 unresolved. The comparison predicts a statistical change
of tags. A single tag rarely provides decisive evidence.

[Independent trial](blind.py) · [Counts](blind.json) · [Fixed calibration](reference.json)
· [First sample and error calculation](REFERENCE.md)

Freeze the direction in each cell of the earlier calibration before
generating the new sample. Use 524,288 openings with seed 202612220323.
The writer sign and preparation phase are randomized independently.
Start on the face 4 question and require that neither 6 nor 15 has
sent out a reserve transfer before the first joint load approval
involving either. Require that meeting to be shared by 6 and 15.
The [funding argument](REFERENCE.md) ensures a terminal reading with
either writer orientation without seeing the prices.

**2a · Prediction before unblinding.** Home 15 reports whether it
heard a question on face 9 and later one on face 5. Refusals count.
Use only meetings with that sequence for the primary test. No evidence
of a successful release is needed. Take the direction $B$ for 15's
ready count and the terminal setting from the first sample. Home 6
scores $Y=+1$ on tag 0, $-1$ on tag 3, zero otherwise. Form

$$
U=\operatorname{Im}(2Yi^k\overline B).
$$

Predict $s$ by the sign of $U$. Take $U=0$ for an absent reference or
a miss. Compare to the writer labels only now. No price, phase advance,
turn matrix, incoming edge or work bill enters the score.

| Set | Meetings | Sum of $sU$ | Null standard deviations |
|---|---:|---:|---:|
| Heard 9 then 5 | 2,519 | 241.02 | 3.42 |
| Other qualifying meetings | 88,445 | −102.43 | −.25 |
| Both releases, within the first row | 1,579 | 305.94 | 5.44 |
| Remaining part of the first row | 940 | −64.92 | −1.53 |

With all other openings scoring zero the primary effect per opening
is .000460, conditional null standard deviation .000134. The
[conditional sign bound](REFERENCE.md) is .00575 two-sided under
independent fair signs and no tag dependence on sign at fixed unsigned
history. This bound applies to the **weighted** comparison. Among
the 2,380 calls the unweighted accuracy is 52.27%.

The last two rows use the releases revealed after scoring. Where both
occurred, the estimated angle is .321 radians. The mean component
perpendicular to the predicted angle $5/18$ is .0264 ± .0354
(one estimated standard error). The direction is compatible with the
predicted response. This tests the detector within Duet. A classical
signed crossing record feeding the same phase operation remains
indistinguishable here.
