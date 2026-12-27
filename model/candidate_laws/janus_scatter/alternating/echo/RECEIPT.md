# The last receipt supplies the missing counts

**Janus Scatter · Agreement · 2a and 2b.** A home can recover all contact distances for the isolated launches, including to the antipode, from the same words as before. It needs to include what it heard. On multiple launches a home can hear a change well before its own turn changes. This distinction gives an exact arrival formula for ordinary preparations too. The final law remains open.

[Plan](RECEIPT_PLAN.md) · [Reader](receipt.py) · [Releases](receipt.json) · [Checks](test_receipt.py)

## What is measured?

On each receipt check whether the home published a negative turn or heard any negative turn directly from a neighbour. Count earlier receipts before the first such event. Retain the final receipt even though the home publishes nothing then. Report absence if there is no event. This uses no tags, individual pulse signs, opening copies, peer identities or external clock.

On every launch of the [earlier experiment](RANGE.md), the original reader omitted the antipode. Both screens were settled again. The full books matched the earlier digests, including the empty controls. With the new reader all six launches per home on both charts give the same distance to each receiver, including all 100 previously missing pairs. The counts agree under source and receiver exchange across the 400 and 6,400 ordered pairs. The two empty preparations give no event.

The observers compare counts after collection. The experiment supplies the preparation and correspondence of the same authors between releases. A contact distance is the minimum number of links on the chart inferred from count one.

## The exact implication

Number the first active publication by $t=0$. On these two charts there are $L=5$ or $11$ active publications and a last receipt at $t=L$. Call $(x,t)$ a source event when home $x$ receives an odd number of occupied inputs on an active entry. Let $d$ be contact distance. Form
$$
T(h)=\min_{(x,t)}(t+d(x,h)).
$$
The minimum of an empty set is infinite. The home reports $T(h)$ when it is at most $L$ and absence otherwise. This formula compares the aligned local orders of the released books. It gives no duration between entries.

**Lower bound.** Before $T(h)$, there has been no local odd input, and no neighbour could have sent a negative turn in time. Induct on the receipt index. Earlier own turns and all three heard turns are positive, so [Agreement](RANGE.md) leaves the home positive. This also covers a final receipt with no publication.

**A change cannot stop on the way.** For neighbouring homes, finite $T$ values differ by at most one. Suppose $T(h)=s<L$ and some neighbour has larger $T$. Then $h$ publishes a negative turn at $s$. To see this, induct on $s$. A local odd input suffices. Otherwise a shortest path from a minimizing event gives a neighbour with value $s-1$. That neighbour has $h$ as a later neighbour and hence published a negative turn by the induction hypothesis. The later neighbour of $h$ still sends a positive turn. The disagreement reverses the older own turn, which is positive. At $s=0$ only the local case is possible.

**At the receiver.** If the minimum comes from an event at $h$ itself, the odd input reverses the older turn. Otherwise a neighbour with value $T(h)-1$ has $h$ as a later neighbour. It publishes the negative turn just proved. The receiver hears it even at its final receipt. At a local maximum all three neighbours can send negative turns together. In that case the home can hear the change without reversing its own turn.

If every initially occupied home has odd occupation, the nearest such home already gives the minimum. The tagged transfer conserves the signals and moves each across one link per entry, even at collisions. Every later source event can be traced to a starting signal by a path of that length. The triangle inequality precludes an earlier arrival. With even initial occupations this simplification need not hold.

## Two sources

On 20 homes the test used all 190 distinct source pairs. On 80 homes it used 63 representatives of unordered pairs under oriented chart rotations. Each launched on local slot zero with four choices of tags. This does not exhaust all slot choices. Counts were compared with minimum distance to either source.

| Homes | Settlements | Comparisons | Wrong from own turn alone | Wrong including received turns |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 760 | 15,200 | 101 | 0 |
| 80 | 252 | 20,160 | 418 | 0 |

For example, prepare the first arrivals at homes 0 and 25 on the larger chart. Home 6 hears the change at count three in all four cases. With both tags negative its first negative publication is at count ten. With the second tag positive it never publishes one. Neither absence nor the extra seven publications indicates a greater distance.

## Ordinary openings

For 128 unmarked releases on each chart, compare with the full source list reconstructed from incoming contact signs. Keep the two reduced predictions separate.

| Homes | Readings | Full formula errors | Only initial odd sources | All initially occupied homes |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 2,560 | 0 | 89 | 997 |
| 80 | 10,240 | 0 | 332 | 3,940 |

The full formula uses later input comparisons. The following separate prediction withholds all those later comparisons.

## Withhold every later reading

[Forecast plan](FORECAST_PLAN.md) · [Reader](opening.py) · [Test counts](opening.json)

On Agreement's own ordinary preparations home 0 on the smaller chart learned all 27 triples of empty or tagged contact reports and their outgoing triples. On 80 homes the incoming and outgoing sequences matched across the 128 ordinary bookings. The resulting slot pairs gave the same neighbour sets as count one. These calibrations used only Agreement records. The method is shared with the [Echo comparison](CHART.md).

Freeze the dictionary, pairing and neighbour sets. Take 256 new ordinary 80-home releases. Give the analyst just the three incoming labels at each home on receipt 1. Predict all later contact labels, find the odd events on the predicted paths and use their minimum count. This uses the pooled first measurements. No single home is presumed to have all of them at the start.

| Opening information | Wrong later labels out of 675,840 | Wrong first counts out of 20,480 |
| --- | ---: | ---: |
| Occupation and tags | 0 | 0 |
| Replace every occupied tag by positive | 337,151 | 0 |

**The count failed to distinguish the two explanations.** The contact labels do distinguish them. The [fixed-turn test](BLIND.md) shows why even a model with the wrong movement can give the same first responses. The counts measure reach on a contact chart. They give no speed in proper units or mass.

## Replay

Set up the [Collider kernel](README.md#replay) and run

~~~sh
m=model.candidate_laws.janus_scatter.alternating.echo
python -B -m "$m.receipt" "$KERNEL"
python -B -m "$m.opening" "$KERNEL"
~~~

The witness rows give both tags, predicted count, first publication count and first receipt count. The ordinary error columns follow the table above. The opening comparison reports errors in later labels and counts for the two inputs in table order. Digests cover the complete books, including forwarded records withheld from the detector.
