# How far must home 3 look to account for a reroute?

**Two steps on the contact graph suffice and one fails.** This
is a minimum for additional third-write records, given the
[calibration and shared prefix](README.md#what-must-happen-on-any-eligible-switch)
through write two. The quantity to recover is the difference in
the field term $K+V$ between two eligible destinations. Graph
steps here count who can supply the information. They carry
no physical length.

[Plan](REMOTE.md) · [Acquisition](remote.py) · [Receipts](remote_receipts.json)
and [tapes](remote.npz) · [Reader](neighborhood.py) ·
[Results](neighborhood.json) · [Inequality](Cost.lean) ·
[Tests](test_phase.py)

## 2a · Same local readings, different cost

In [fresh pair 11](FRESH.md), home 9 sends a unit to 19 and
receives one from 18. Rerun both phases at 2 on the same
202612337 opening. On write three change just the standard normal
at 9 used to make its offer to 19. Keep the random streams.
When the set of triggered detectors changes, a home can consume
a different draw from that stream. Use the same reference interval
$\pi/(6\ln3)$ per active write at each home.

Four further complete L0 settlements give 58 active writes,
80 receiver seals and four opposite service checks. All reach the
fourth close. For each phase separately, the opening through close
two agrees everywhere. Through the third close, all words,
appointments, offers, signs, ring traces, electric readings,
consent flags and [commitments](../../local_reply/journal.py)
at homes 2, 3, 4 and 8 agree with their respective originals.
The full histories delivered after settlement distinguish all
three settings.

| Extra input at 9 | Writes at zero and π | Signed sums at zero | Kinetic change | Potential change | Field change |
|---|---|---|---:|---:|---:|
| 0 | 19, 20 | −1, −1, −1 | 0.068953 | 0.349577 | 0.418530 |
| 0.1 | 19, 20 | −1, −1, −1 | 0.068953 | 0.349577 | 0.418530 |
| 1 | 11, 8 | −1, 0, −1 | 0.068953 | 0.330453 | 0.399406 |

The small increment changes only the third commitments at 9
and 19. The larger reverses the winner, so 9 stays occupied
and the transfer from 18 disappears. On the three rings at
3, only the current across 9–18 changes at fixed phase.
The [intervals](bound.json) and [triangle inequality](Cost.lean)
exclude *every* deterministic attribution based on the two third
prefixes at 3 and its three neighbours with worst error at most
0.00956. This includes arbitrarily complicated functions of those
records. A payment distributed across a larger set or made
later remains possible. No conservation law is assumed.

## 2b · Which reports suffice?

Hold the calibrated prefix fixed. On a switch, the kinetic
difference is fixed. All potential terms outside rings 0, 7 and
10 cancel because both changed currents are incident to 3.
The third gains enter the traces through their signed sums.
Each of these rings is a pentagon through 3. Four of its edges
touch 3 or a neighbour. The fifth edge joins two homes at
distance two. Read that edge's gain from either participant's
comparison word, oriented from the lower label. The three far
edges are 0–1, 9–18 and 7–17.

This determines all three sums from the zero phase arm.
[Factoring out the third current](bound.py) gives the difference
to the other route for every eligible switch. The reader checks
the sums against the full third currents on the eleven original
switches and the two new pairs. The argument bounds the required
radius on this preparation. It does not require all three far
reports to be individually necessary. Delivery provides these
words eventually. Immediate access at the third close would be
an extra assumption.

## What changes on the next write?

At 3 the imported third commitments, local appointments, offers,
contact words and sign still match on write four. Only ring 7
and two of the three electric closes change for the larger
intervention. The [predicted](REMOTE.md) difference between
the two phase contrasts, read from the real parts on ring 7
alone, is **−0.01912375134** within $10^{-11}$.
The smaller intervention gives zero.

As a further check after the experiment, let $r$ be the change
at fixed phase in the four components of ring 7, in the order
real and imaginary for the triplet and then the doublet.
The [registered field step](../../../unison_loom/connection.py)
projects the imaginary traces onto the central current.
Both incident orientations are positive. The two electric changes
on seams 2 and 27 must each be $(-4r_1+6r_3)/25$ using zero-based
indices. Seam 3 should stay fixed. The two shifts were −0.117277
at phase zero and −0.111802 at π, with errors below $10^{-12}$
and zero on seam 3.

All these precise comparisons subtract common meter errors. With
four independent readings of both real channels, conditional on
the same third prefixes, the standard deviation of that direct
potential contrast would be $(6/25)\sqrt{8/(1/3)}=1.176$.
One noisy measurement cannot resolve this small shift reliably.
The inference from delivered words instead depends on the specified
action and detector calibration. Neither calculation identifies a
gravitating stress or a physical source of work.

## Reproduction

From the repository root read the deliveries with
**python -m model.candidate_laws.unison_relay.latency.phase.neighborhood**.
For new settlements run **remote** under the same module prefix
with the local Collider checkout as its argument. The acquisition
checks existing receipts on a repeat.
