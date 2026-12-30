# Five purchases let one observer read the opening

**After five successive single-grant purchases, observer 0 can identify which of all 54 recurrent settings it started in from its own signed notebook.** It can therefore recover the earlier recipient at 0 and the last door at 7, 33 or 65. Each trial used a single continuing history. All 648 native trials matched the lookup frozen before acquisition, including the other seed and reversed inlet priority. [Forecast](forecast.json) · [Protocol](PLAN.md) · [Continuing books](books.json.gz)

| Who buys and who reads? | What the reader learns |
|---|---|
| 0 buys five times and reads at 0 | Successive observations distinguish 12, 24, 39, 51 and 54 opening settings. After four, three pairs still share a reading. One pair even differs on the interior record for 0 and 7. |
| 7 buys only at 7 | After 15 purchases, 7 always knows whether 0 last paid 7 or crossed towards an outside leaf. Fourteen leave ambiguity. Eighteen purchases restore the original setting and give 36 readings. Repeating the cycle yields the same distinctions. |
| 7 buys eleven times, 33 buys once, then 7 buys fifteen times | 7 can distinguish all 54 settings by itself, including which of the two outside leaves 0 paid. It receives no report of 33’s outlet. |

**How a run begins and ends.** Two purchases at each leaf give every observer real prior issues and restore the recurrent setting. The test asks what can be decoded using only the new entries. Its window starts on the reader's own next grant. One additional single grant there closes the window at a locally recorded funding ordinal. For the five-purchase protocol this sixth purchase also restores the starting doors. Without the closing mark, some shorter five-purchase books are prefixes of longer ones, so observing silence would be ambiguous. Inside the window, deleting every funding mark leaves the same numbers of distinguishable readings. Paying door numbers and incoming peer identities suffice.

The laboratory funds the specified addresses and admits each grant after its predecessor clears. That scheduling is supplied apparatus; the decoder receives neither an outside clock nor intermediate clearance notices. Every internal transfer is independently matched to its received ordinal. Each original absorbing issue remains in the issuing leaf’s book. A reader at 0 or 7 does not need that issue reported to it.

**Why the extra payer matters at 7.** Its 36 self-purchase readings contain 18 singletons and 18 unresolved pairs. In six of those pairs the opening’s central recipient could be either 33 or 65. Even giving 7 the end of every individual job and an adaptive choice of purchases at 0 or 7 still gives just 36 classes. The finite check repeatedly splits candidate settings whenever an allowed grant produces a different local word or can reach distinct classes. The partition stops changing. This upper bound is for the known single-grant controls and a policy depending on the reader’s observed history. A collaborator revealing hidden information through its choice of action would add a channel.

One grant from a **sibling** removes this limitation. With just one such grant, 27 diagnostic purchases is the shortest fixed sequence separating all 54 settings on 7’s own notebook. Inserting it after 11 or 16 local purchases works, with either sibling. The tested run paid 33 after 11. This optimum counts diagnostic purchases and excludes the local closing grant.

### An entropy difference hidden from four outlet measurements

For the interior 0 and 7, begin with weight 1/54 on every setting. Add 1/108 each to 0000 and 2100, and subtract 1/108 each from 0100 and 0220. The four digits identify the prior next-door settings in home order 0, 7, 33, 65. Each of the four possible buyers has **exactly the same distribution of numbered collector outlets** as before. Yet the continuing records distinguish all four altered settings. The total variation distance between the two distributions of 0’s local readout is **1/54**. The entropy of the reconstructed interior pair decreases by **0.0051763631 nats**. [Earlier outlet ambiguity](../geometry/README.md)

On an arbitrary mixture, the one-to-one readout gives the distribution of the interior pair, its Shannon entropy, the crossing probability, and the full distribution of the four-door settings from the distribution of decoded histories. These probabilities require an ensemble; one run reports one setting. An independently counted capacity of six or nine is the support size conditional on an interior record. Its logarithm is an upper bound on conditional exterior entropy, with equality at uniform conditional weights. This identification of the readout does not supply a physical ensemble, proper area, or the gravitational response.

Run `python3 -IBS forecast.py` and `python3 -IBS read.py` for the standard-library checks. The native environment reproduces the archive byte-for-byte with `python -IB acquire.py`.
