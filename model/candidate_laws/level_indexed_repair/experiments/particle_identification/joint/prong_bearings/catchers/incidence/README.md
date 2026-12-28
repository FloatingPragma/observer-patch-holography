# What can two catchers agree on about another observer's clock?

K and Q each receive **one payment**. On 960 free releases both recover the credit at which W wrote an original. In a separate comparison the same two books fit **one or two** W credits between two payments. A different preparation lets Q read that interval with just three source labels. The difference is which pages arrive. The law stays the same.

This is Level Indexed Repair v0.1 on prepared Level 202 contacts. The final law remains open. These are counts on W's local receipt clock. A comparison of rates with an independent moving clock is still needed for proper time. [Plan and controls](PLAN.md) · [Test of a mass reading](BEARINGS.md) · [Replay](#replay)

## 2a and 2b · From one date to two separated readers

W receives from U and D. W already knows one label. Exactly one of U and D carries a different label. W seals the pair at credit 1 or 2, depending on which receipt brought it. W pays A. A has a third label. Once L has also paid A, the two payments by A let the original travel to both readers.

```text
U, D → W → A → J → K
           ↓
           W → U → P → Q
```

J also needs a payment from B, funded by P. Neither terminal pays onward. Their receipts have a common past and neither precedes the other. The communications share relays, so the two readouts are correlated. An observer reads a copy by its pair, author and author's credit. The [notebook rule](../../../../../../SPEC.md) seals a newly formed pair before copying other originals. If W pays into a receiver with a third label, the union has three members and the receiver can keep W's original.

| Preparation | K keeps W's original | Q keeps W's original |
| --- | ---: | ---: |
| Four contacts along the route ending at L → A | 960 / 960 | 960 / 960 |
| Start the side payment at L | 240 / 960 | 960 / 960 |
| Remove A's label, both route lengths | 0 / 32 | 0 / 32 |

The long path starts at 32674310 and takes four contacts to reach A. A receives one payment from that path. The short path can put A's first payment ahead of W's receipt at A. Then K gets A's label alone. Without the third label a reader that receives the pair seals its own page instead. The counts exhaust 60 assignments of three distinct labels, two choices of labelled inlet, four choices of inlet paths and two receiving priorities per route length. The deletion control uses one assignment. Replays at another width or traversal do not add trials.

## What a date leaves open

On a new opening D can pay W twice. Let the endpoints be W's first issues to A and U, in that order. W counts only its own intervening receipts. The first issue occurs at W credit 2. In one preparation W receives from A and again from D before paying U at credit 4. In the other, W pays U at credit 3 before D's second payment arrives. The same seven grants are spent except for moving one grant by one contact. Within each inlet and priority, **all retained pages agree** across the preparations. The complete compact journals at A, J, K, U, P and Q also agree. Even pooling these six books cannot select the interval. This is a finite ambiguity for readers without the grant list or W's later journal.

There is a general reason that reading two dates from W's own originals cannot work here. A source mask can only grow by union. It can grow to cardinality two at most once. Thus a register can author at most one pair page over its unreset lifetime. This bound concerns originals. Payments, other writers and the special Ada and Bea clock reports carry other information.

## An interval from a second author

First put a fourth label at X. X funds D's second payment to W. Q sees this label exactly for the longer interval in all 960 marked cases. Every payer and recipient still agrees in order with the unmarked run at its station. K never sees the marker. In 16 controls with the marker at L or P both K and Q see it, including on the shorter interval. K detects both misplaced sources on this panel.

**Three labels suffice even with the delivered mask fixed.** Label D, W and H. H now pays L then X. This supplies the third label to A via L and lets D seal a second pair when X pays D. Compare two grants at H with one at H and one at its neighbour 32674315. The other five grants go to D three times and to U and P once each. Service runs freely to clearance.

| Q's only receipt from P | What Q predicts for W | W's actual credits at the issues |
| --- | --- | --- |
| All three labels, W's original and D's original at credit 1 | Two intervening credits | 2 and 4 |
| All three labels, W's original alone | One intervening credit | 2 and 3 |

D's original can reach Q only through D's second payment to W, W's issue to U and the continuation via P. When D pays W after that issue the copy misses the only route to Q. Q's reader uses neither the opening grant list nor W's journal. **240 of 240** readings agree with W across all label permutations and both priorities. On the sorted priority K keeps the same W original as Q. On the native priority K keeps A's original for that pair. Agreement on the labels alone would miss the difference.

Move D's label to U. Q keeps W's original but D cannot supply its own. The rule now reads one in both cases and misses **120 of 240** readings. The source calibration matters. The result establishes one finite interval on a known apparatus. It gives no universal rate for another observer.

**Lower bound for an empty reader.** With at most two distinct labels, one incoming payment of fixed mask and no earlier pages or special clock reports, there is no information in retained pages beyond that mask. A mask smaller than a pair cannot carry a page. For two labels an empty reader seals its own pair at credit one before copying. No other pair is possible. The three-label protocol reaches this bound for distinguishing these two intervals from pages at a single receipt. More receipts, prior memory or a variable mask change the problem.

## Replay

[Native experiments](dates.py) · [Reader using only the archived books](read_clocks.py) · [Mounted order comparison](order.py) · [Three-label comparison](pages.py) · [Independent pilots and flights](acquire.py)

All addresses are twice the physical triangle name plus the register lane. U, W, A, J, B and P are 32676884, 32676887, 32676882, 32676893, 32676894 and 32676891. K and Q are 32676868 and 32676874. D, H, X and L are 32676880, 32674318, 32674313 and 32674317. The opening, sources, doors, grants and two receiver priorities are supplied. No scheduler index enters any reading. Two physical collars of widths five and nine reproduce the books. All paid routes close inside them. These are local preparations, with no inference about ordinary loading of a whole sphere.

In this directory run `python3 -IBS read_clocks.py` and `python3 -IBS read.py` with the standard library. The reader matches both sides of each transfer, rebuilds every retained page from the local order and opening labels in two traversal orders and compares against the native notebooks. To reproduce the archives with NumPy and the C compiler, run `python3 -IB` on each of `acquire.py`, `order.py`, `pages.py` and `dates.py`. Each compares the decoded archive byte for byte. The optional `--record` creates a missing archive only.
