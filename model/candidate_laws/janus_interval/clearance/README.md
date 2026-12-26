# Can a contact sometimes wait without losing a disagreement?

**A binary output cannot do this under the four requirements below.** Three output symbols suffice. A pair of Janus requests can report the three symbols without changing either requested axis. The endpoints recover every input with one later delivery. Even so, an observer farther away can miss four additional pulses.

This is a contact control of [Janus Interval](../README.md). Janus is the reference candidate and the final law is open. [Plan](PLAN.md) · [Rule](rule.py) · [Reader](trial.py) · [Counts and digests](results.json) · [Tests](test_clearance.py)

## 1 · An obstruction for any finite memory

Consider a deterministic contact with finitely many reachable conditions. At each position it consumes one bit, the disagreement, and writes one symbol. Its only auxiliary information is the current memory. Design for arbitrary binary streams, including consecutive disagreements.

1. At rest it reports the bit immediately. A zero leaves it at rest. Sustained zeros bring every condition to rest.
2. On any finite input from rest followed by zeros the total number of deliveries equals the number of input ones. Output zero means silence. Each other output symbol counts as one delivery.
3. Starting from rest the reader must recover any input bit by a bounded number $b$ of further outputs, even if inputs continue. It has only the output stream.
4. In some reachable condition the two possible inputs have identical current reports. The present report can then hide the onset of a difference.

These are restrictions on one contact as a communication channel. A particular law could permit fewer input streams, or the reader could receive other information. The [fixed lag](../shift/README.md) chooses the policy once at opening and need not return to a common immediately responding rest condition.

**Every binary string must occur somewhere as output.** In $N$ outputs from rest at least $2^{N-b}$ distinct words occur for $N>b$, by exact recovery. If a length-$m$ word were missing from every reachable start, at $N=jm$ the number of words would be at most $(2^m-1)^j$, eventually too small.

**Silence forces rest.** A cycle of zero outputs with a nonzero input could be repeated any number of times after reaching it. The same final flush would have to account for arbitrarily many disagreements, contradicting count conservation. A cycle using only zero inputs reaches rest by reset. Thus a silent path at least as long as the number of reachable conditions visits rest and remains there. It cannot leave on a silent report because at rest a one delivers immediately.

**Every binary string must therefore occur from rest.** Prepend a sufficiently long string of silent outputs to the desired word and apply the two results. At rest each possible first output selects exactly one input. Each successor must admit every suffix. Repeat from each such condition. Induction covers all reachable conditions. Every one has two distinct reports and reveals the present input, contradicting requirement four.

The [independent enumeration](test_clearance.py) labels the rest condition 0. For a fixed transition table with quiet reset the number owed at a condition is the number of deliveries on flushing it. The output count on each transition must equal the input plus the fall in this debt. This leaves 1, 2, 34 and 1,566 reachable labelled binary machines with one through four conditions respectively under requirements one and two. Of these 0, 0, 4 and 342 can hide the current input. For every such machine an ambiguous pair of successor conditions can follow a cycle with identical observations. The two streams cannot always be distinguished.

## A sharp construction

Use silence, immediate delivery and held delivery as three symbols, written 0, 1 and 2. Start at rest. In the table each entry gives the emitted symbol and the next condition.

| Before reading | Input 0 | Input 1 |
| --- | --- | --- |
| Rest | 0, rest | 1, pause |
| Pause | 0, rest | 0, pending |
| Pending | 2, rest | 2, pending |

The unpaid count is one in pending and zero elsewhere. Every zero resets the contact. An input was one exactly when its current symbol is 1 or the next symbol is 2. Check both statements on every transition and continuation. The final input may remain unresolved when a book ends.

Three conditions are necessary too. With only two, the first move from rest to the other condition must deliver a one immediately. Thus neither condition has any unpaid count. Count conservation after flushing forces a silent action on every zero and a delivery on every one. The fourth requirement fails regardless of how many delivery labels are allowed.

## 2a · What reaches a receiver

Both endpoints evaluate the table from their own earlier product and the direct report at that contact. On delivery reverse the previous target as in Interval. Select the short angular response on an odd number of deliveries. This is a new choice of policy. The earlier entropy, timing and location results do not transfer to it.

Use the sign of the dot product between the incoming signed direction and the request at that gateway. For silence require two negative signs across the contact. For an immediate delivery require two positive signs. For a held delivery require a positive sign at just the endpoint whose product was positive at the stored disagreement. Either observer can recover the pair from its own words and the words received directly.

Reversing the request preserves the absolute pole weights, reverses the second sign and verdict, and keeps the first sign and signed output direction. The choice of orientation carries information. Hence the proof concerns records that include the setting. The two requests are a designed apparatus. No extra effect on a single blind qubit has been inferred.

Across [170 settlements](results.json) the reader recovered all 261,120 directed input comparisons with an available next output. The two endpoints share a contact and each checks it. These counts do not represent independent trials.

## 2b · What can travel farther?

At home 16 take the products in its own replies and the complete direct reports of its neighbours. Count distinct product sequences among the 32 five-bit messages from 0. Then add the alignment of the requests in those same words. Each count gives the number of distinct joint records on this menu for the selected quantities. These quantities follow from the message and opening. They do not use the other random angles or sign labels.

| Homes | Opening | Products | With orientations | Exterior books changed by four extra pulses |
| ---: | --- | ---: | ---: | ---: |
| 20 | Empty | 3 | 3 | 0 of 10 |
| 20 | All marked | 3 | 3 | 0 of 10 |
| 80 | Empty | 30 | 32 | 0 of 70 |
| 80 | All marked | 30 | 30 | 0 of 70 |
| 80 | Fifteen marks | 32 | 32 | 51 of 70 |

The last column compares the entire journal at every home at least three contacts from 0. It uses two matched runs per opening, a pulse at position one against pulses at positions one through five. Home 16 is only two contacts from 0 on the 80-home chart. Complementing the empty opening removes its gain. The role assignment uses the sign convention. A claim of general recovery from one remote book fails. The contact theorem only ensures that the two participants can read what crossed their own contact.

Run the checks from the repository root with the [pinned environment and Collider](../README.md#replay).

~~~sh
python -B -m model.candidate_laws.janus_interval.clearance.trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/clearance
node model/candidate_laws/janus_interval/collider.mjs "$LDC/docs/kernel"
~~~
