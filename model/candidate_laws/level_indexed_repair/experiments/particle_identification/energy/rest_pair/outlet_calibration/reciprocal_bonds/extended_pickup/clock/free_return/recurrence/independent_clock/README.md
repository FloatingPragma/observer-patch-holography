# Can N put a separately funded clock turn between two receipts from the weighed capture?

**Yes, with a paid request and acknowledgement.** On the genuine B flight, N (32674335) received from K, paid B and later received its science reply from B. On an instrumented copy, observer I (32674315) made one complete three-payment turn strictly between those two science receipts. Buying six payments gave two turns inside the same bracket. N’s entire notebook was identical in the two cases. B and I could distinguish them by comparing their signed transfers. The experiment covered eight combinations of collar width, service direction and inlet priority on bounded Level 202 patches. [Registered forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/09d48eaeda) · [Native books and apparatus actions](books.json.gz) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=independent-remote-turn)

## How the three observers read the date

N’s receipt from K is entry 3 of its book. Its next issue goes to B (32674330). With that receipt in hand, B buys a full three-door turn. The first payment to N announces the instrument, the second requests a mark from I, and the third restores B’s initial direction. The apparatus parks all three signed deliveries. In particular, I has only its resident unit after the request is parked. With no new grant, its next purchase is refused.

The laboratory releases three or six independent grants at I. Each three payments take its door once around and produce one I→B acknowledgement. B parks each delivery. On the agreed final acknowledgement, the hold at B opens, and B pays N through the same door as on the original flight. Both ends sign the science reply, which is entry 6 at N. On N’s incoming-payment clock, the science receipts are ticks 2 and 4. Its intervening tick 3 is B’s announcement.

| Remote funding | I’s entries acknowledging B | N’s two science entries | Transfers on the projected science flight |
| --- | --- | --- | ---: |
| Three grants | 7 | 3 and 6 | 17 |
| Six grants | 7 and 10 | 3 and 6 | 17 |

The arrows N→B→I and I→B→N, together with the order inside each book, date each acknowledgement. I advances its **outgoing payment count**. It receives only the request during either set of turns, so its own incoming-payment clock gives the same reading for both acknowledgements. N has no reading of the number of turns until it compares books with B or I.

Removing the recorded apparatus payments recovers every signed word of the [original seventeen-transfer flight](../README.md), including its terminal receipt. Holding the science grant at N and explicitly starting the apparatus still yields precisely the same six instrument payments as the one-turn run, with no science transfers. Holding I’s funding instead leaves the request unanswered. A separately authorized release of that stalled hold completes the science flight. Keeping the request spendable changes the underlying continuation to **25 transfers**, including the three before the instrument opened.

## What does an unconnected motor tell N?

We bought an issue from 32670725 to 32670726, two observers who play no part in the original seventeen transfers. Buying it before the entire science flight or afterwards gave **identical complete local books**. Both ends of that payment are incomparable to the endpoints of the science interval in the signed record order. Withdrawing its separate grant removes just that ticket. Its existence alone therefore gives N no way to date it inside the interval.

We also removed the apparatus holds and deposited I’s funds *before* any science transfer. On independent copies the entire collar could spend from both sources, I alone, or the weighed B alone.

| Grants at I | Both sources freely released | Sum of the two separate releases | Directed contacts whose counts differ |
| ---: | ---: | ---: | ---: |
| 3 | 29 payments | 17 + 19 = 36 | 15 |
| 6 | 50 payments | 17 + 48 = 65 | 14 |

For example, 32674307 paid K once in each joint release, against twice across the corresponding separate books. No interleaving of the unchanged reference and science histories can produce either joint record. A further check on the same free books asked whether *any* two post-release receipts at N strictly bracket one of the I→B issues. I paid B once with three grants and three times with six. None of those issues has both an earlier and a later N arrival linked by signed causal chains on any of the eight panels. This excludes that particular nondisturbing reconstruction under ordinary free service. The experiment leaves other motor preparations and couplings available.

**OW-03.** An observer can bracket a separately funded remote mark on the same weighed science record. The number of turns in this apparatus is set by the loan and the gate waits for the chosen acknowledgement. The bracket establishes causal order, with no uniform proper period or measured excitation frequency. The free release shows where the projection onto the original two histories actually fails.

**Reproduce.** Run `python3 -IBS read.py` for the signed independent-order and work checks across all 104 trials. With the model dependencies installed, `python3 -IB acquire.py` repeats the native acquisition and compares the archive byte for byte after decompression. The published pages retain each named observer’s full post-opening word as well as the signed apparatus purchases, grants, parked deliveries and the explicitly released stalled control.
