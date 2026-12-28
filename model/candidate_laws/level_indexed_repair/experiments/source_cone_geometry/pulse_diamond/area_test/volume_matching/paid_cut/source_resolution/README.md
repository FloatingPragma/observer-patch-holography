# Who sent the same one-bit mark?

**2a and 2b · Bounded Level 202, opening 1501.** Suppose 312, 444 and 724 can each turn on a lamp. The mark carried by a payment says only that **some** lamp was on along its history. Can a listener tell which ones? We tried all eight subsets on each of placements 10 and 11, muting 434’s report. The three listeners at the [registered cut](../README.md) become the transmitters here. Enabling a transmitter makes its future payments carry the same persistent mark.

By the ninth pulse, observers 45 and 66 can each distinguish silence from any transmission. Even together they get just those two answers from their incoming marks. **99 and 1112 can distinguish all eight subsets** by comparing three incoming entries in the pulse 8–9 interval.

| Listener | Payment | Local entry | Receipt count | Only transmitter that can mark it |
|---|---|---:|---:|---:|
| 99 | (128,0,661) | 3890 | 1944 | 312 |
| 1112 | (1013,1,692) | 4110 | 2054 | 444 |
| 1112 | (1009,1,685) | 4114 | 2056 | 724 |

Each transmitter needs such a private response somewhere in the pooled books. Otherwise every mark it can send is duplicated when the other two send, so removing it from the all-on trial is undetectable. The replay verifies this union rule on **566 received payments** in each placement against all eight native runs and checks the earlier three-colour code. Among 215 eligible listeners, 75, 120, 17 and 3 resolve respectively one, two, three and four classes. No one resolves all eight alone. A second, disjoint group (128, 363 and 515) also resolves all eight. Pooling selected entries assumes the ticket correspondence. This test does not show that one station gets all three answers by pulse 9.

**What changed with the source?** Every eligible ticket responds to exactly the same subset of transmitters on 10 and 11. The route **into** 444 changes for [one earlier emission](../matched_emission/bundle/README.md). The tested routes **out of** the three stations preserve their ability to carry these choices. Counting distinguishable senders alone would miss the change in illumination. Neither count yet measures physical area.

The survey omits the funding homes, 26 and 144, 434 and the three transmitters. The 16 experiments check all mechanical words against the registered preparation. Run `python3 -I -S -B resolve.py` on the [archived words](books.json.gz) and `python3 -I -B measure.py` with NumPy for a native repeat. [Plan](PLAN.md) · [Readings](readings.json) · [Reader](resolve.py) · [Experiment](measure.py)
