# Can an isolated sign reach nine links without an extra page?

**Janus Scatter · alternating turn control · 80 homes.** The signal reaches the far side of the contact chart. In all 480 single launches the tenth receipt was nine links from the first. In the matched Routed control no reading got farther than three links. Given only products of signs through receipt 6, two disjoint groups each predicted all six subsequent addresses in every case under both services.

The turn is a change to the law. Janus is the reference. The prediction concerns a prepared signal in the delivered records. A link count is a property of the contact chart. Proper time, spatial range, persistent identity in a reconstructed field and mass remain open. The final law has not been found.

[Plan](PLAN.md) · [Local operation](../law.py) · [Cost of retaining a tag](COST.md) · [Released counts](results.json) · [Checks](test_alternating.py)

[Two remote readers](PASSAGE.md) tried to detect the passage from their own angular correlations. Neither resolved it. A separate routing check missed one prediction in eight. A fresh repeat agreed with the original rate. The [bound on all direct messages](VISIBILITY.md) gives the best possible discrimination limit without forwarded openings.

The [Echo and Relay controls](echo/README.md) change how the directional turn is chosen. Two homes that previously had no information about the tag can now predict the last two reports for the tested source. The [chart comparison](echo/CHART.md) recovers the same contacts by two methods and gives a limit on ranging from a binary response.

On the [Agreement control](echo/RECEIPT.md), first responses [cannot certify movement](echo/BLIND.md). With one vacancy in a nearly full preparation, two readers can [time a return](returns/README.md) in local comparisons. A second vacancy can [fool both readers](returns/SECOND.md). The [correction](returns/CORRECTION.md) needs intermediate turns. An [event order comparison](returns/RACE.md) tests the two signals without it.

## 1 · What is changed?

The [nine-rule calculation](../motion/CLASS.md) gives a design constraint. To move an isolated negative indefinitely on a regular chart, a reversible turn using only its occupied contact needs at least two distinguishable versions. With exactly two, motion forces the tag to reverse and the turn to alternate left and right.

Test that change on the actual finite chart. For a negative opening use the first pulse sign as its tag. At each subsequent receipt rotate a lone negative by its incoming tag. When two or three arrive together turn them all back one slot as in Scatter. Negate the tags and write each one into the existing pair of pages that carries the new contact sign. Keep the [Routed](../repair/README.md) probes, sign vote, copying and coverage stop. The collision convention is a choice. On occupied outputs the new service gives up one fair mask choice apiece. That costs eleven bits for one launch, relative to the [specified refresh control](COST.md#full-record-comparison).

## 2a · What the receivers read

Put a single negative sign into each of the 240 incoming contacts in turn, once with each initial tag. Each case uses the [first matching opening draw](trial.py) in its own reserved block of seeds. The matched control keeps that opening but uses the ordinary Routed service, which ignores the tag. Count the minimum links between homes in the contact chart. Neither the reader nor the launch selector uses a simulator trajectory.

For booking 44330002 the first negative reaches home 0 from home 4. In order of local receipt number the homes with a negative input are

* **Alternating** — 0, 8, 11, 10, 34, 52, 55, 54, 74, 77, 79, 76.
* **Routed** — 0, 3, 1, 6, 7, 4, 0, 3, 1, 6, 7, 4.

Each home reads the word addressed to it from each contact and reconstructs the [three-sign product](../CAPACITY.md) for its own slot. Forwarded opening copies are excluded. The initial negative and the final one are distinct reports. They can be related by the public rule and the intervening comparisons.

| Service | Cases | Distinct homes | First return at receipt | Maximum links | Links at receipt 10 | Links at receipt 11 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Alternating | 240 | 12 | None | 9 | 9 | 8 |
| Alternating | 240 | 12 | None | 10 | 9 | 10 |
| Routed | 120 | 5 | 6 | 2 | 1 | 0 |
| Routed | 360 | 6 | 7 | 3 | 3 | 2 |

A further 240 launches put two negatives into the same home in all possible pairs of slots. Use their actual opening tags without selecting them. Both arrive again together at one home on receipt 7 in 10 cases, on 10 in 34, on 11 in 53 and on 12 in 41. Counts by receipt can overlap. All received addresses and tags agree with the specified collision rule. This checks its execution. It does not show that nature selects this interaction.

## 2b · Predictions without the tags

Each of the [two groups](../panels.py) of 40 homes records one bit per member per receipt, the product of the three signs addressed to it. Supply the chart and common local receipt indexing. Withhold the initial address, tag, rule, individual signs, copies and the entire second half of the record. The [reader](reader.py) considers all 480 alternating launches and all 240 distinct Routed paths. The two opening tags have the same path under Routed.

Each group's first six readings per home give 720 different patterns over those 720 possibilities. Each group separately identifies the turn rule, the incoming slot, the initial tag when it matters and the next six incoming addresses. These predictions matched the records in 480 of 480 alternating and 480 of 480 control settlements. The two groups share a preparation and parts of the communication history. These are exact checks over the chosen openings. They supply no independent estimate of a success rate outside this class.

What if either turn is possible at each passage? Even with the whole first six receipts there are at least 64 possible continuations. At each of the six remaining turns the two contacts differ. The first different turn changes the address sequence. No prefix chooses among them without a restriction on the service.

## Can they see motion without the pulse signs?

In a [second experiment](DIRECTIONS.md) each group sees only the directions of incoming and fresh replies. With 256 repeated releases per preparation, both groups identify all six withheld addresses for both initial tags at home 0 and for the control. The last directional input comes from entry 7. It lets the groups identify the arrival at that entry and predict the next five. A single release has a different limit. Even disclosing the later routes as well, the success probability for a uniformly unknown alternating launch is at most 0.661 when openings and the first comparison are withheld.

## How much information can be missing?

A follow-up [finite check](test_alternating.py) compares every two distinct possibilities within each group. Count the home and receipt positions where their bits differ. The two groups have the same minimum separation.

| Receipts read | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Minimum bit differences | 0 | 1 | 2 | 2 | 3 | 4 | 5 | 6 |

Six receipts are necessary for exact identification with this reader. A single altered product can then change one allowed history into another. At nine receipts a single incorrect product still leaves the true pattern uniquely nearest. At eleven receipts even two such errors can be corrected before predicting the last address. This is a bound on errors in the reader's copy. A changed sign inside the actual interaction can affect many later reports. Dropping receipt numbers and keeping only the set of homes that ever reported a negative in the first six leaves just 212 sets per group.

## Replay

Set `KERNEL` as in the [replay guide](../README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter.alternating
out=$(mktemp -d)
python -m "$m.trial" "$KERNEL" > "$out/paths.json"
python -m "$m.reader" "$out/paths.json"
python -m pytest -q model/candidate_laws/janus_scatter/alternating
~~~

Compare parsed JSON. The [trial](trial.py) checks all 1,200 complete Collider books against independent Python settlements in three ready orders selected by seed. The digests cover complete newline-delimited books, opening bytes in home order and compact JSON of the arrivals, each in booking order. The example gives pairs of incoming address $3h+k$ and tag on each receipt. Zero denotes an unused tag after the opening in Routed. Coverage rows list distinct homes, first return receipt (zero for none), maximum links, links at receipts 10 and 11 and count.
