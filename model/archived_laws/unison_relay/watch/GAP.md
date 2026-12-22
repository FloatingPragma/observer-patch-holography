# Does a sign remember the elapsed turns?

**A continuing hand predicts the two signs better than a stopped hand
on both panels. The single-turn test is mixed.** In the randomized
start panel, home 1's signs favour one fewer turn by 3.49 natural log
units. That preference reverses in the separate two-bit panel.

[Plan](GAP_PLAN.md) · [Follow-up decision](GAP_FOLLOWUP.md) ·
[Reader](gap.py) · [All conditional probabilities and log scores](gap.json)

## 1 · Locate the last reset

Use all 48 [interval](../belt/INTERVAL_PLAN.md) and 48 [two-bit](../belt/MAIL_PLAN.md)
settled L0 Relay deliveries. This analysis reuses their records.
At homes 1 and 11 find the first read B after write 35 from the
contact words alone. A change ending on a single triggers the read.

The four moves beginning at A end on A+12. The last undo on A+13
leaves the supplying home (2 or 12) single, triggers its detector
and resets its hand. Every intervening transfer on these two homes
is zero. Thus the hand reaching 1 or 11 has **B−A−13 turns**, from
A+14 through B inclusive. The two randomized intervals 95 and 97
give 82 and 84 turns. The two-bit panel also admits 83. All 192
readings pass these checks. Each origin uses its reference
π/(6 ln 3) per active write.

## 2a · Withhold the sign

After consent the receiver can consult the agreed journal through
B. This test needs the shared prefixes, including the donor's
contacts and the earlier gains around the sphere. The local
[noisy interval decoder](../belt/MAIL.md) used a narrower interface.
Neither its choices nor any sign values enter the predictions here.

Start from the declared reset and apply the supplied free turn before
each write's port rotations in their observed order. Their angles
come from the two offers. On B follow the donor through the moving
contact, cross the adjoint link and use only the receiver's remaining
rotations. The first offers give full turns, so the central recurrence
from earlier gains fixes the link angle. With amplitudes numbered from
zero, the odd home reads plus with probability |a₀ − i a₃|² / 2.
No outcome after B is used. The alternative clocks retain the observed
contacts and visits. They test the sign conditional on those inputs.

Each cell is the nominal log score minus the alternative's log score,
summed over 48 first signs at one home. Positive values favour nominal.

| Alternative | Interval 1 | Interval 11 | Two-bit 1 | Two-bit 11 |
| --- | ---: | ---: | ---: | ---: |
| No free turn | 5.70 | 9.63 | 11.25 | 2.95 |
| Free turn only on B | 3.79 | 10.52 | 9.68 | 1.64 |
| One fewer turn spread evenly | **−3.49** | 3.90 | 6.35 | 3.67 |
| One extra turn spread evenly | 6.21 | 8.33 | 1.69 | 0.64 |
| Reset immediately before B | 12.94 | 5.88 | 12.48 | 12.40 |
| Swap without link phase | 3.12 | 1.46 | 1.50 | 3.06 |
| Keep the receiver’s own hand since A+12 | 1.13 | 11.86 | 9.32 | 1.85 |
| Fair sign | 9.76 | 9.98 | 12.09 | 17.79 |

**Audit of the miss.** At 1 on the interval panel the smaller turn
wins both when the donor's peer order changes on B (22 cases, 1.87
log units) and when it stays fixed (26 cases, 1.61). It wins for
each cut sign and for the blank. A [separate check](gap_audit.py)
of every active sign reproduces the detector stream at the recorded
offset. Moving that index back or forward one draw misses 13 or 19
of these 48 target signs. This use of input draws checks execution
only. The independent [full matrix reader](../trace.py) agrees with
all 192 nominal probabilities to within 6 × 10⁻¹⁵.

Under independent nominal detector draws conditional on each
pre-read path, nominal should beat one fewer turn about 90.4% of
the time in the interval panel at 1. A result at least this poor
has probability about 0.00420–0.00426 for this one comparison.
These are numerical bounds from convolving each sign's two log
ratios rounded down to a 0.0002 grid and allowing one grid step per
sign, with floating-point probabilities. The comparison was singled
out among several. On the separate archive chosen for follow-up,
the same receiver favours nominal by 6.35. There is no repeated
one-turn deficit here.

## 2b · What can be compared?

Both observers can verify the path, read and reset in their shared
records. The sign supplies evidence for phase evolution during the
wait. The test uses a calibrated turn and a single binary read per
path. It gives neither a precise elapsed time on an individual path
nor an independent conversion of reference writes to physical seconds.
Keep both ends of a sphere and the two decoder tests on the same
records together when judging the evidence.

Run from the repository root. The last command is a separate audit
of the archived detector draws.

```sh
python -m model.candidate_laws.unison_relay.watch.gap
python -m pytest -q model/candidate_laws/unison_relay/watch/test_gap.py
python -m model.candidate_laws.unison_relay.watch.gap_audit
```
