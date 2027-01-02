# Two delivered marks suffice for both G decisions

**2a · V and P as designated readers, with local instruments at B and W.** [The C forecast](MARKS.md) used a different placement. Here the apparatus at each controller reads one locally held incoming clock field. The laboratory still supplies the opportunities to act.

On the [mix preparations](MIX.md) the signed B book can agree between FG
and TG through the G decision in command two while B's required replies differ.
There is exactly one source whose **latest delivered credit** breaks every
one of those ties. It is V. A second source P supplies W's missing bit.

This is a change of the two **designated reader placements** on the same
prepared contacts. B and W use the local maxima that [the service](../../service.c)
already stores at every receiver. Reading those fields at the buyer's cut
is a supplied local instrument. The archived ticket bytes do not contain
them. V and P need no direct contact or acknowledgement. This test uses
the two mark fields from the general opening. The default CLI uses a different pair.

## Native intervention

Follow [the command convention](ORDERS.md). P is the external payer at
2045 or 65157. Put V (1998 or 65166) in the first reader slot by exchanging
two whole home indices, including both lanes, names, graph rows and entries,
hands, holdings and priorities. Put P in the second slot. Mask all labels
off. Both placements and the requested command ordinal k are fixed before
the reading. The first command ends at S number 2.

At B write c for an issue to C, C for a receipt from C. Let X(i) be the number of C receipts strictly before the
ith c, plus 1 minus i. At the kth c read the largest delivered V credit, m. At W read the largest delivered P credit,
n, at the later of the kth C and kth D receipts.

| Buyer | Calculation from that buyer alone | Permission |
|---|---|---|
| B | x = X(k), y = 3k − 2 − X(2) − m | Pay exactly when x = y |
| W | x = (3k − 1 − n) / 3 | Pay exactly when x = 1 |

The B reading uses the [V mark on the route to C](MARKS.md) one
contact earlier. The issue to H carries V's credit
3k − 2 − X(2) − y. H relays it to B. At B's kth issue to C this latest
mark is the one C would receive, independent of which other reader we
designate. B has the information without waiting for a reply from C.
The replay pauses the mounted service immediately after that B issue,
uses B's current mark and signed prefix, and retains its permission
through S. The W formula uses a different route. In the
[seven-buyer report](orders.py), U pays C after the current P intake
for x = 0 and before it for x = 1. These two cases can relay different
P credits through C to W. The values and the absence of an overriding
mark along another path are tested directly on the full openings.

These finite rules were developed on one Level 5 priority and checked
on all six panels. The native replay [stamps.py](stamps.py) makes the
decisions before consulting the forecast or comparing with the archive.
For the 408 arms containing G it reproduces all fourteen signed books
through the archived end and every archived cut. All 432 G decisions
agree with the composition rule, 144 at S2, 216 at S3 and 72 at S4.
These are archive occurrences, with repeated prefixes. No extrapolation
to later commands is needed.

The mounted apparatus still sets permissions and releases the replies
at the appropriate stage. B can already have its final local entry before
the S service and receive nothing there. Knowing the permission does not
tell B that a silent service has finished. [Standing permission at H](TICKS.md) tests a different mounted release
using the counts of signed entries at the two ends. Other command types use their
previous mounted triggers. There is no elapsed time assigned to a lane.

## A sharp control on the placement

[envelopes.py](envelopes.py) replays the full native openings, including
the exterior, up to the S3 intake before the G replies. To reconstruct
the carried data, serialize each half in payer order and receiver
priority. Payers and receivers occupy disjoint lanes. The mounted two
payments, when enabled, follow in their own order. Compare the resulting
opcodes to the native books and the fourteen archived prefixes.

Propagate a set of source identities and a vector of credits at each
register. Initially the set contains that register and all credits are
zero. A receipt takes the union, the componentwise maximum and then
writes the receiver's own new credit in its component. By induction the
union gives the mask for **any** static five-bit assignment, and projecting
to any two components gives the carried marks for those designated
readers. This does not give buyers extra access to the other components.

Pair FG against TG on each of the four inputs and six panels. At every
B entry the same contact and source set occur. The only differing credit
component anywhere is V. Its first difference comes on H's payment to B.
The FG and TG values are respectively 6 and 5 on openings 1 and 14,
6 and 7 on 3 and 54. Thus every fixed pair excluding V, including the
default readers, fails on the mask and mark comparison alone.

## Pair pages change the answer

Keep the original reader placements. Give four opening registers the
following static labels, all others zero. These are declared probes.

| Label | Level 5 | Level 202 |
|---|---:|---:|
| 1 | 1610 | 65210 |
| 2 | 1998 | 65166 |
| 4 | 1974 | 62726 |
| 8 | 1744 | 64146 |

* In all 96 FG, TG, LG and JG preparations, W reads x = 1 exactly when
  the third receipt from C lacks label 8.
* In all 48 of these preparations with reversed receiver priority, B
  reads y = 1 exactly when the retained page for labels 1 and 2 was
  authored by H. Otherwise V wrote it. Together with X(3) this selects
  the two permissions without relocating the designated readers.
* In 18 of 24 matched FG and TG pairs the page for labels 2 and 4
  carried on the last H payment to B differs. B's retained page for
  labels 1 and 2 also differs in those same 18 pairs. A carried page
  and the one a receiver keeps need not coincide. With only two
  singleton source marks everywhere, B seals its own original before
  copying on first acquiring both. In that case equality of the B masks
  at every entry forces equality of B's retained pages.

The six exceptions, openings 3 and 54 in ordinary priority, are sharp
for **all** static label choices. For a given slot keep an ordered list
of candidate seals. At each receipt retain the old list, append the
receiver's candidate if its source set grew, then append the payer's
list. Drop later copies of the same candidate. A candidate is active
when the union mask on its new set equals that slot's pair and the old
mask differs. The first active candidate gives the held page by the
local-seal-before-copy rule. This induction works even for multiple
labels at one source.

At every B contact and at B's final cut these lists either agree or
differ only by one extra V credit 7 candidate in TG. In each difference
the replay verifies that H already lies in V's previous source set and
that the earlier H candidates run from H alone through exactly V's new
source set. If V's candidate is active, H cannot initially have both
labels and must have acquired exactly those two at some earlier H
candidate in the list. Thus V's extra candidate can never be the first
active one. All ten incoming and retained slots agree. This excludes
even arbitrary static pages generated by those masks, with empty pages
at enrollment, on those six pairs. It leaves the V mark test intact.

Run with Python, NumPy and the compiler used by the native service.

```sh
python3 -IB stamps.py
python3 -IB envelopes.py
```

Run `python3 -IBS readers.py` for the [independent comparison](readers.py) of the [controller readings](readers.json.gz) with the original signed records. Each row stores the panel, opening, program, command ordinal, B's prefix length and V mark, then W's prefix length and P mark. Native reacquisition compares 13,411 decompressed bytes with SHA-256 `6e77c9f7e0279fabb3ba040e7148972120d99ff9d12d8f032098bb07f49a99c3`.
