# What remains after the electric guide?

**1 · Fixed before scoring, retrospective histories.** Use all six
ordinary neutral L3 Shuttle deliveries (717002, 818010, 919006,
1020040, 1130007, 1240030) separately at receiver 1279. Earlier
[steering results](../relays/STEERING.md) and tests on these
records are known. Use the original home reports before the
seal, labels $t=2,\dots,T$, including terminal outcomes. Each
origin's reference advances $\pi/(6\log3)$ per active label.

**2a · Charge-even predictor.** Use [the stationary hand's
exposure](../journeys/HAND.md). At each home take the mean squared
opening average on its three incident edges over labels
$\max(1,t-9),\dots,t-2$. Subtract 3, clip below at zero and set
$U=u/(3+u)$, taking zero on an empty interval. This gives a
measured proxy before the steering close $C_{t-1}$. It has no
independent calibration as energy or gravitational potential.

* **First movement.** At $t$ use every contact first at both
  endpoints with one single and one signed discrepancy. Freeze
  that order. Keep every movement and every stay. Take
  $F=U_j-U_i$ for discrepancy at $i$, single at $j$. Test
  conditional movement probability $\operatorname{logistic}(\beta F)$.
  Confirm the chosen sign and the opposite prediction against
  the actual contact at both homes using the offer ordering.
  This is a deterministic sensitivity check.
* **Guiding report.** Before $C_{t-1}$ take every discrepancy
  at $i$ surrounded by singles through two contacts, based on
  the loads after label $t-1$. Use the first two incident edges
  in ascending edge address, leading to $j,k$. No gain ties,
  threshold cuts, order or move selection. Orient each reading
  by the discrepancy sign times +1 for a lower-address home $i$
  or −1 otherwise. Take $F=U_j-U_k$. Test a mean $\beta F$ in
  the oriented first-minus-second difference of $C_{t-1}-Y_t$,
  with independent Gaussian noise of variance 12. Check that
  the two oriented guides order the contacts correctly and
  that their reversal fails. This tests an extra guide signal
  absent from the next opening. A common shift cancels.

**2b · Comparison across signs.** For each detector fit the two
signs separately and together, always within one history. Invert
a conditional likelihood ratio against an equal mixture over
$\beta=0,\pm 2^j,\ j=-6,\ldots,3$. Mix after multiplying across
labels. Retain the values with log ratio below $\log(36/0.01)$
for simultaneous confidence sets and report the ratio at zero.
Keep all zero-predictor trials. Report the intersection of the
three sets per detector as a constraint on a common coefficient.
The two detectors have different units. Give the resulting bounds
on movement probability at unit predictor. A preference for an
outlet already conveyed by the actual electric order is outside
the movement test. Neither comparison tests an arbitrary
unobserved effect of gravitation.
