# Two arrivals in one payment test reciprocal signal times

**2a and 2b · Bounded Level 202, opening 1501.** Observers 312, 444, 564 and 724 each mark one outgoing payment after a receipt in their own journal. The twelve first arrivals are available together in a single settlement for each source placement. The preparations use the [four-observer survey](../PLAN.md) and its 17 funding stages. Each observer arms at its own registered receipt. A receiver reads all marks carried on the arriving payment.

| Receiver | Launch from 312 | From 444 | From 564 | From 724 |
|---|---:|---:|---:|---:|
| 312 | — | 4081 / 2039 | 4081 / 2039 | 4081 / 2039 |
| 444 | 4101 / 2049 | — | 4107 / 2052 | 4107 / 2052 |
| 564 | 3980 / 1989 | 3978 / 1988 | — | 3976 / 1987 |
| 724 | 3883 / 1940 | 3878 / 1938 | 3878 / 1938 | — |

Each entry gives the receiver’s journal number and local credit. Equal entries at the same receiver identify one payment carrying several marks. Both placements give this table. Four single-launch mutes on each placement erase exactly the selected component, and the blank carries none. All 92,671 words per trial on 10 and 92,599 on 11 match a prediction using the four earlier single-caller records. The independent replay also infers each launch and all its later copies from the unmarked paid paths. [Native books](signals.json.gz) · [Ticket identities](readings.json) · [Launch protocol](PLAN.md)

**The 312→444→564→312 comparison.** At each receiver subtract the date of the first mark from its next neighbour in the cycle from the date of the mark from its previous neighbour. The differences are 0 at 312, −3 credits at 444 and −1 at 564. Using one common installed modular increment per credit gives −4 increments. The sign survives every strictly increasing conversion of local dates. The zero at 312 comes from both marks arriving together on (371,0,689). Each other comparison uses two ordered receipts.

**A test on just one observer’s interval.** For the cycle 444→564→724→444, both remote marks reach 444 in one payment from 511. Both reach 724 in one payment from 813. At 564, the mark from 724 arrives from 491 at credit 1987, then the mark from 444 arrives from 643 at 1988. The signed difference is therefore exactly that one interval on 564’s clock.

Suppose a proposed reconstruction uses one emission date eᵢ per station and a fixed transfer duration dᵢⱼ in the two directions of each reciprocal path. It can give each receiver its own constant reporting delay. Associate eᵢ + eⱼ + dᵢⱼ with each undirected edge. At a single receiver, first-arrival order must agree with the order of its incident edge values. The joint receipt at 444 equates two edges and the joint receipt at 724 equates the third. The ordered receipts at 564 then contradict equality. This proof works with any local dating that preserves the two identical events and 564’s strict order. For direction-dependent costs the exact oriented sum of the three forward-minus-reverse durations equals the interval at 564 in the proposed comparison units. [Lean proof](Coarrival.lean)

The observed durations include all forwarding and reception along the first paths. The registered copying rule explains the joint receipts and delays. Applying the test to light propagation or spacetime geometry requires an independent identification of those paths and their handling times. A reciprocal range model can allow different forwarding delays on the two routes.

Run `python3 -I -S -B verify.py` for the independent [journal check](verify.py). With NumPy and a C compiler, `python3 -I -B acquire.py` repeats all twelve [native trials](acquire.py).
