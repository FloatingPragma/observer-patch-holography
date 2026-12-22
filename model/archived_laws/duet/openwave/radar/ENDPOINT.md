# First returns on the sender's full clock

**The sender can count every question and ready answer during a
trip and name the neighbour who brought the half back.** Learning
which way it left a remote home requires matching payment records.

[Endpoint rows](endpoint.json) · [Decoder](endpoint.py) ·
[Original summaries](records.json.gz) · [Fixed streams](generate.py)

## 2a · Two clocks at the sender

Use the [same four runs](PAIRED.md) on [Duet L0](../../SPEC.md).
All loads are single, all edges blank and all hands initially
$e_3$. Put one reserve half above the floor at sender $A$.
After each departure from $A$, close the trip on the first payment
back to $A$. Keep all 128 complete trips per stream, including
immediate reversals. The runs continue without resets.

Count strictly between the two payments on $A$'s own list.

* Count every ready answer, even when a partner waits.
* Separately count every question, including waits.

Both counts include load, face and reserve questions, including
failed transfers. They include shared questions once. The
[earlier sender clock](RESPONSE.md) counted only ready replies on
load and face questions. Zero ready answers here means receipt
on the next tick. To test receipt **by tick** $d$ after departure,
use $1+\text{ready}\le d$, since receipt itself requires readiness.

## 2b · Join the transfers

For each ordered pair, match successive successful reserve
transfers by occurrence number on both lists. Only the home with
the extra half can send it. Starting at $A$, follow each receipt to
the next outgoing payment on that home's list. Use the first such
departure from a designated home, even if the half visits it again.
An excursion that never visits the home remains in the file.
Disjoint questions need no common order or elapsed time.

The two designated homes are selected from the L0 contact map.
$B$ is the unique home five contacts away. $B_2$ is the least
numbered home exactly two contacts away. These are shortest
contact counts. No physical separation or propagation speed is
assigned.

| Sender $A$ | $B$ | Trips visiting $B$ | $B_2$ | Trips visiting $B_2$ |
|---|---|---:|---|---:|
| 0 | 13 | 32 | 2 | 42 |
| 13 | 0 | 43 | 8 | 55 |
| 5 | 17 | 42 | 0 | 47 |
| 19 | 7 | 40 | 1 | 52 |

In `rows`, each entry is `[A, B, j, h, ready, questions]`.
Here $j$ received the first payment out of $B$ on that trip
and $h$ paid the half back to $A$. The corresponding entry in
`near` is `[B2, j2]`. A destination of −1 means no visit.
The two lists use the same trips in stream and return order.
The ordinary lottery chose the outgoing directions.

## Replay

The old summaries omit some clock readings needed here. The
decoder replays the four original seeds with the same slot
projection and return stops. The projection works because all
hands remain in the upper pair and only a reserve transfer
can change a price. Every proposed question supplies a readiness
answer at every participating home. The decoder checks each
transfer against the donor's local balance and both replies.

It checks the [original digest](paired.json), every path,
the earlier restricted clocks and all relay summaries. The
first circuit of each stream also replays on the native
instrument against its recorded question count and digest.
The additional readings come from replay of the fixed streams.
No further trials enter.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.endpoint
~~~
