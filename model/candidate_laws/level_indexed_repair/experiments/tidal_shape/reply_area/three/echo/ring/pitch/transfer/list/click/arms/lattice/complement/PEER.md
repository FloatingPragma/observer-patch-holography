# Which excerpt goes with mine?

**2a and 2b · Bounded Level 202, seed 1486.** In the [alternating experiment](OFFSET.md) observers 19 and 40 each keep
ten receipts from a twenty-turn excerpt. Give them the excerpts in
different orders. Retain each receipt's own credit number and the latest
peer credit reported there. As in the earlier protocol, each sponsor keeps turns 25 through 44
of successive 64-turn blocks. Reset the turn display at each excerpt.
Which pair describes the same trial?

**Look up the peer credit on the fifth receipt.** Each peer credit belongs
to at most one retained excerpt. Ask the peer to do the same in reverse.
On the bounded Level 202 seed 1486 panel this pairs all 16,200 excerpts
at 19 with their partners at 40, in both directions. Every later receipt
also gives the same partner. Using the fourth alone leaves 56 gaps at 19
and 668 at 40. The scorer checks the original pairing only after the
lookup. The lookup uses only equality of credit names and survives any
consistent renaming. It needs no turn zero or conversion between clocks.
For the [five-window test](OFFSET.md), discard the names after matching
and give the order reader only the paired periods. This keeps its test of
which operation came first separate from any information in the names.

There is a direct check on causal order. In the sixth excerpt of the first
[offset release](offset.json.gz), 19's receipt 185 reports 40's 182.
That receipt reports 19's 181. Thus 40's 182 lies between 19's 181 and
185, eight turns apart on 19's own clock. All three survive the cut.
Following the tenth receipt this way gives brackets of **5 to 12 local
turns** across the panel, from either side. The seventh through tenth
always close within the excerpts. The sixth misses the earlier endpoint
522 times at 19 and 524 times at 40.

**What remains uncertain?** Even if we assume equal fixed rates and date
receipts by the local turn at 19 and the local turn plus *d* at 40,
report order alone leaves **−3 < d < 2** on every full release. A credit
of 40 at turn *s* reported at 19's turn *t* needs *s + d < t*. The reverse
report gives the lower bound. All four integer offsets satisfy those
comparisons. The pairing needs the retained cuts and credit identities.
It does not find the cuts in an unmarked stream, establish a physical
second or determine one-way travel times.

## Reproduce

Run `python3 -IBS peer.py` for a replay of the [sweep](books.json.gz) and [offset](offset.json.gz) panels
using the [carried reports](../../echo.py). Run `python3 -IB peer.py --native`
for the follow-up with [19 and 40 registered](../../register.py). The
archives saved the eight signed books and grant logs. The new registration
checks the reports directly on both traversals of the 160 sweep releases
and two offset releases. It preserves every signed book and grant log and
reproduces every calculated peer report. The window rule was checked
retrospectively.
