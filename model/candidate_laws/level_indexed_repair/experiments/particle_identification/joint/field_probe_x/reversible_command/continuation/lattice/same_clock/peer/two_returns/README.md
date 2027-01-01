# Two rhythms, one return time and two independent job bills

[Dating H's anonymous receipts and predicting P's bill and door](one_unit/README.md)

[Two fair answers at H reveal a relative phase](mixer/README.md) · [Predicting D's bill and Y's return](mixer/LATER.md)

[Which interval contains the other after swapping the funding?](enclosure/README.md) · [Two clocks that still fit](enclosure/TIMING.md)

**2a and 2b · Ordinary release on two boundary placements of one Level 202 patch.** P sees two repeating streams. H times their returns with a separate notebook. Given the slower period, the number of inputs and the local door order, the payment rule predicts the faster period, the arrival of the next message and the work delivered over 64 contacts.

A short pilot at the first placement had already shown both periods. The tests here are whether the same predictions hold on longer releases, after changing the phase and at a second placement. We also check them against independent message records and job bills.

| Comparison during 64 reference contacts | Slow branch S, X | Fast branch F, Y |
|---|---:|---:|
| Fundamental period in reference contacts | 8 | 4 |
| Payments received at P | 24 | 48 |
| Saved grants inferred from separate purchases | 24 | 48 |
| New leaf reports reaching H | 8 | 16 |
| Round trip for the returned mark, in P contacts at H | 3 | 3 |

These numbers held on both placements in all three releases. In the first release nobody intervenes after the opening. In the others a single two-unit grant changes the phase partway through the run. Two copies per release register different returning marks. [Predictions and addresses](PLAN.md) · [Payment and mark records](books.json.gz) · [How to reproduce the result](#replay)

In a follow-up [P measures the price of a phase change](susceptibility/README.md). On [one live pair](orbit/README.md) the two payees can read that phase together. A local decision about a missed payment prepares a turning signal. It also exposes a distinction between two proposed quantum mixtures.

## What the observers do

At the first placement P is 662994, H is 662999. At the second they are 1728332 and 1728345. Each starts with 321 units, as does an auxiliary station D. Each of S, X, F and Y starts with one. Every hand starts at door zero. All other stocks, messages, labels and notebooks start empty. The local connections relevant to the two readings are

```
           H
           |
    X — S — P — F — Y
                |
                D
```

X and Y are boundary stations. Two of each one's three doors pay the collector. S has a third door to the collector. P and D pay F, P alone pays S from outside the branch. The exterior neighbours of H and D remain active.

While P, H and D can each afford all three doors, P exchanges one payment with H on every full turn. At each end count **incoming payments from the other**. Match the kth such contact by the two receipts and their corresponding issues. P records which branches answer between two successive three-payment groups. A group can include receipts after H’s payment. All cuts here include the full group. D uses its own full turns from the opening. [The replay](read.py) verifies the correspondence for this preparation. These observers require neither a calendar nor access to the service order.

In the first placement’s ordinary run, starting at contact 25, P’s book gives the following answers. One means that the branch paid P.

```
S     10010100 10010100 10010100 ...
F     11101110 11101110 11101110 ...
```

After calibration, seven slow and three fast answers uniquely identify the position in each repeating sequence without any preparation label. The same two templates predict the rest of each 64-contact window, including the other placement. The [finite calculation](COUNTS.md) uses the local payment rule to predict the phases directly.

## Turn a rhythm after it has started

At the complete intake containing the 16th H payment, give **two units once** to F or Y. Allow ordinary service to continue. P compares the responses in groups 25 through 88. Both changes preserve the count and the entire cyclic pattern of each branch. At fixed placement the fast pattern advances by one or three positions, respectively. Score the number of slow payments followed by a fast payment at each offset. Only the zero offset needs no wrap. For the other columns use the measured periodic pattern cyclically.

| Intervention | Same group | One later | Two later | Three later |
|---|---:|---:|---:|---:|
| None | 16 | **24** | 16 | 16 |
| Two units at F | **24** | 16 | 16 | 16 |
| Two units at Y | 16 | 16 | **24** | 16 |

The two opposite shifts cost the same. If the start is unknown and equally weighted over a cycle, **no measurement of either binary stream by itself** distinguishes the three cases. P’s joint reading does. This is a classical relative phase at fixed marginal frequencies. It uses no instruction containing the next pattern. The [three-sign apparatus](../choice/trine/quarter/README.md) tests a different, conditional quantum representation. There is no demonstrated transfer between the two instruments.

## The message makes a round trip

H records the latest registered X credit or, on a separate copy, Y credit. Each leaf also records the latest H credit it learned. For a new report reaching H, look up that exact leaf receipt, find the H mark it carried, and count P receipts at H since that mark. This uses the actual message history. The [marks and raw clocks](COUNTS.md#travel) agree on **three** for all 144 new reports. On H’s clock counting *all* its incoming payments the spans instead range from five to seven.

For example, H at 662999 hears new X reports at its P contacts 31 and 39. The corresponding H marks are three P contacts earlier in each case, but the raw spans are five and six credits. Changing the fast phase shifts the first new Y report in the window from 26 to 25 or 27. Its round-trip span stays three. This times the reported messages including waits. The division into one-way flight and waiting remains undetermined.

## What the work measurement adds

Use fresh copies at the selected cuts. Hold the other stations and have P and D each perform 360 real jobs, each one a payment to a neighbour. Supply a fresh unit only when needed. The [price comparison](COUNTS.md#work) infers the two returns without reading S or F arrivals at P. It needs the independently counted exterior income of D and complete door turns at F. The separate [intermediate purchases](bids.json.gz) also confirm all 48 predictions for P’s bill during groups 25–32. Ending a comparison one contact early exposes an error of one grant if the uncompleted turn is ignored.

The faster pattern delivers twice the work in the same interval. **Both deliver three grants per cycle.** This is a measurement of work flow with finite reserves. It does not measure a quantum of energy, establish a rest mass or derive a conversion to seconds. The boundary, saturated supply and preparation of the hands matter. Transfer to an interior source or a universal proper time remains open.

## Does shifting one stream amount to waiting?

The [clock and flight test](CLOCK.md) uses the timing team's matched payments on these same placements. Two exact clocks can predict even the missing receipts at the same minimum energy and still disagree by a factor of two about the flight time. An independent reading of two local intervals would distinguish them.

An [eighth grant](pause/README.md) distinguishes a particular common delay from a relative change. The pair returns to its initial pattern in 72 of 72 comparisons at each placement. The delay predicts a shift and misses 63. A smaller delay with extra memory still fits. On the same opening [P's joint reading](reflection/README.md) fails the reflection inequality both on direct H contacts and on all local receipts. These are distinct calibration tests.

## Replay

Run `python3 -IBS read.py` to check every original payment, all the leaf and reference marks, all bids and their signed payments, the independent phase predictions and the controls. With the reference dependencies run `python3 -IB acquire.py` to repeat [the native releases](acquire.py). The original acquisition recorded the two long-interval bills. The follow-up repeats those records exactly and separately checks the intermediate bids. Reversing independent work enumeration gives identical books. All runs finish at settlement on this finite preparation.
