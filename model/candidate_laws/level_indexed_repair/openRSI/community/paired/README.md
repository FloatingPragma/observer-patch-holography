# From 156 receipts at X to the next 216 pairs at Y

**2a and 2b · [Predict a record](forecast.py) · [Exhaustive proof and replay](predict.py) · [Native books](four_cycles.gz) · [Acquisition](acquire.py) · [The two work surveys](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md)**

After each receipt at X, record one bit. Was it from the marked neighbour? After **156 consecutive receipts** and their associated issues, X can predict how many more complete receipt and issue pairs intervene before X next pays Y. Starting with Y's receipt of that payment, X can predict the payer and payee for **216 consecutive pairs at Y**. The first of these includes Y's first outgoing issue in response to that payment.

| Placement on the twelve-worker instrument | X | Marked neighbour | Y | Ordered neighbours of Y |
|---|---:|---:|---:|---|
| Level 2 | 38 | 37 | 33 | 0, 96, 38 |
| Bounded Level 202 | 12 | 25 | 5 | 0, 14, 12 |

Use the indicated placement, contacts and [three-door convention](../../../experiments/tidal_shape/reply_area/three/README.md#who-saw-what). X, the marked neighbour and Y are positions 0, 1 and 3 in that local chart. On the controlled instrument one separated unit at a time enters at position 1, with one resident per worker at clearance. All rooted starting patterns are allowed. The starting phase, admission numbers and Y's history are withheld from X's predictor. The [test on releases](#a-test-without-subsequent-grants) uses a different input procedure.

Each reader uses its own ordered entries. For verification, identify the shared payment by payer, recipient and ordinal on that directed link. No elapsed-time conversion is used. A forecast can be checked at a later exchange of books. It need not have reached Y before the event.

**Unknown initial doors.** For separated trips on X's side, [one earlier receipt](ENTRY.md) suffices. Use receipts 2 through 157 to make the first guaranteed signed forecast. The 156-receipt result without that earlier entry assumes a rooted start.

**Can the exterior predict both surveys?** [Four exterior readers](EXTERIOR.md) recover both full tables from three comparisons on A’s entrance dates, even with unknown weights across cycles.

**Does an ordinary cycle give the work comparison?** [Two consecutive receipts](LOCAL_RULE.md) diagnose the change in frequency needed at X. A supplied rule using 156 bits can reproduce the counts. On 18 cycles per placement any such rule must omit a neighbour triple.

**Which inlet samples both tables without choosing weights?** [Five inlet positions](INLETS.md) give the whole joint distribution on eight observers in one circuit. At 7 a change at observer 0 is [predictable three entrances ahead](FREE.md). At 1 a [285-bit feeder word and two final reports](REGISTRATION.md) recover the last 865 dates.

## An executable example

Take the first 156 receipts of the second cycle at X in Level 2 preparation $(0,0,0)$ below. The word predicts two intervening pairs at 38. After that, 38 pays 33. Observer 33 should hear from 38 and pay 96, hear from 96 and pay 38, then hear from 38 and pay 0.

```sh
python3 -IBS forecast.py 2 111001111101011011101111001111101011011101111001111001111011101111001011101111011101111001011101111011101011101011101011111001111101011101011111001111101011
```

The command returns all 216 pairs, with payer first. It also gives the nonzero conditional frequencies of Y's last payee given its three neighbours' numbered last doors. Each row lists the triple, payee and frequency. The frequencies use equal weights over a complete 865-entry cycle at position 1. They describe comparison counts in this preparation. The command builds the dictionary from the contact chart and finite rule. It needs no measured Y entries for the trial.

**What does the same preparation tell us about the work survey?** Under simultaneous conditional uniformity the [pair sums obey an exact linear relation](WEIGHTS.md). It holds across all 126 cycles with common weights. On bounded 202 the entropy ordering survives even when its size is uncertain.

## What the finite proof checks

1. Enumerate last doors on the [twelve-worker tree](../../../experiments/tidal_shape/reply_area/three/orbits.py). A path fails to reach collection exactly when two neighbours last paid each other. The enumerator retains all 108,990 admissible patterns per placement, including the distinct doors of a leaf.
2. Advance one grant at position 1. With a single moving unit the recipient issues through its next cyclic door. Continue to collection. The reader removes each visited pattern from the enumeration and checks return to the starting one. Exactly 126 cycles of length 865 exhaust the list. A cycle has 483 receipt and issue pairs at X, 216 at Y and 161 payments from X to Y.
3. For every cycle and each of the 483 starting positions on X's book, retain the 156 bits. Independently follow the first subsequent issue by X to Y. Count intervening pairs at X, align Y by directed ordinal and take 216 pairs there. Include Y's full conditional frequencies over the cycle as another prediction.
4. Group the answers by the bits alone, separately on each placement. There are **27,048 distinct words per placement**. For each word the delay in pairs, the whole signed Y sequence and all the conditional frequencies agree across every compatible start. This is a finite implication on the full stated domain.

If X is also given the histogram of its neighbours' last-door triples from the preceding cycle, **123 bits suffice**. The histogram uses positions 1, 2 and 3 in that order, just before each of the 865 admissions. With it the reader finds 40,572 distinct inputs and again only one answer per input. This extra comparison requires the three neighbours' records and the earlier entrance cuts.

## Native check and shorter windows

Start from the [archived work preparations](../../../experiments/tidal_shape/reply_area/three/books.json.gz), seed 1477, ordinary priority, two initial units per active worker. On copies after clearance grant $j$ units at position 7, $a$ at 4 and $b$ at 10, in that order, one at a time. Use $0\le j<14$ and $0\le a,b<3$. The 126 preparations $(j,a,b)$ reach different cycles. This follows by checking all 108,990 pre-grant patterns again in the measured books.

For each preparation fund four consecutive cycles at position 1, with no intervening reset. The first cycle supplies the optional histogram. Start X's window at each receipt of the second cycle. Later cycles supply the actual subsequent payments even across a boundary. The reader checks **121,716 forecasts per placement** including both window lengths. These are overlapping comparisons of deterministic records. The acquisition totals 871,920 primary grants across the placements.

For a tight lower bound, keep every payer and payee in X's window. Even then the following matched windows have different answers. Each code is $(j,a,b,k)$, with $k$ a zero-based receipt offset in cycle two. The last column is Y's conditional frequency of paying X when Y's three neighbours last used doors $(0,0,0)$. Door numbers in the preceding column are Y's first issue after receiving the identified payment.

| Placement | Pairs supplied at X | First preparation | Second preparation | First Y doors | Conditional frequencies |
|---|---:|---|---|---|---|
| Level 2 | 155 | (1,0,2,463) | (2,0,0,463) | 0 and 2 | 3/7 and 1/3 |
| Bounded 202 | 155 | (1,0,2,175) | (2,0,0,175) | 0 and 1 | 2/5 and 4/9 |
| Level 2 | 122 plus histogram | (8,1,0,230) | (8,1,1,62) | 2 and 0 | 5/9 and 5/8 |
| Bounded 202 | 122 plus histogram | (4,2,1,154) | (8,2,0,279) | 1 and 0 | 2/3 and 1/2 |

The 155-pair comparisons even have the same offset and prior number of payments to Y within the cycle. The 122-pair comparisons withhold absolute phase and prior directed ordinal. Taking a shorter suffix ending at the same observation preserves the ambiguity. The minima refer to consecutive windows with the stated information.

## A test without subsequent grants

We used the [moved feeder and fourteen phase controls](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md) on both placements and both inlet priorities. All funding is at opening. The prediction uses only the same binary word from receipts 501 through 656 at X. Translate inlet slots by sender. In **all 60 archived records** the number of intervening pairs and the next 216 signed pairs at Y agree with the forecast. Match instead to the next payment on that link and **all 60** disagree. In the original releases fed at position 7 the words at X receipts 101 through 256 fall outside the dictionary in all four cases. The rule can detect those incompatible inputs.

The archive check extends the particular forecast to the stated free records. It makes no assertion for every possible overlapping input. The forecast covers the specified 216 pairs.

## How much separation is needed for the signed prediction?

Cut the contact between the marked neighbour and X. On X's side keep eleven workers. A payment from position 1 to X admits one unit and a return from X to 1 ends its trip. Suppose the eleven start with rooted last doors and one resident each. Before the next admission into X all eleven must have cleared. Under those conditions the same 156-bit forecast of X's next payment and Y's signed sequence holds while the drive continues. Trips outside these eleven workers may overlap.

Indeed position 1 has one door to X and two others going to collection on the controlled chart. Immediately before a grant at 1 sends to X, its last door is the preceding collector door. Fixing that door extends every rooted pattern of the eleven workers uniquely to such a starting pattern. The subsequent trip on the eleven is identical. If X pays back, 1's next door ends that payment at collection. Until 1 pays X again, all intervening payments at 1 are invisible to the eleven. Thus any such sequence of separated admissions is reproduced by the controlled chart, with the same order on X and Y's books.

The reader checks all 43,092 extensions per placement in 126 cycles of 342 admissions at this cut. The cut argument transfers the signed sequence. It supplies no weights for sampling last doors at the original twelve-worker entrances. Alternation on a short X window alone need not establish separation of the eleven.

The [separate short-feeder tests](../../../experiments/tidal_shape/reply_area/three/FUTURE.md) give a control. With two to four feeder workers the forecast holds even when some trips overlap upstream. With one feeder worker there are two false forecasts among the dictionary hits. A matching word without the separation premise can fail.

## Which comparisons require an ordered record?

There are 81 distinct histograms at X and 56 distinct joint tables at Y on each placement. The histogram alone predicts which centre has larger conditional entropy. Y has the larger value in 12 of 126 cycles on Level 2 and 25 of 126 on bounded 202. The reader compares $\exp(865 H)$ exactly as a ratio of products of integer powers, using the histogram and the relevant joint counts. These counts of cycles do not specify their relative physical weights.

Three of the 81 histograms each allow two different Y tables. Keeping X's own joint counts as well leaves the same number of ambiguities. One extra bit from the ordered triples suffices. Count cyclically adjacent admissions at which Y's last payee was X on **both** readings. The parity of that count splits the three ambiguous classes and gives 84 inputs, each with a unique Y table. This uses the earlier triple stream. The receipt-only forecast above needs no entrance cuts at X.

These tests establish a comparison on the specified instruments and their ordering conventions. Selection of a physical sampling rule, identification of work with proper area, and a source-to-gravity prediction remain open.

## Reproduce

Run `python3 -IBS predict.py` from here. Run `python3 -IB acquire.py` with the repository environment, NumPy and a C compiler to regenerate the measured streams and compare the bytes. The compressed JSON has one row per preparation, ordered by placement and the three grant counts. After those four integers come the preparatory books and the four successive cycle books. Each list stores twelve local byte strings as hex in chart order, using the original issue and receipt codes.
