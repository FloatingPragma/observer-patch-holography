# One reply and two local comparisons test direct delivery

**2a and 2b · OW-26 and OW-27 · bounded Level 202, seed 1486.**
Observer 19 pays relay 8 three times. Between the first and second
payments 8 replies. The next two gaps on 19's book each contain
the same three issues. Relay 8 books the second payment just one
entry after replying. More entries separate the next two arrivals.

**If the two three-issue gaps take equal time and the single booking
takes no longer than the longer word, the third direct delivery takes
more than twice as long as the second.** The same comparison works
at 40 and 23. The records alone allow equal delivery times.

[Data and preparation](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/LIMIT.md)
· [All 256 histories](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/limit.json.gz)
· [Earlier end-to-end test](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/CLOCK_MIX.md)
· [Replay](turnaround.py)

## Compare the intervals on each observer's own book

Use the trials with the last pulse at receipt 315. Match every
issue and receipt by direction and ordinal. At either pair write H
for 19 or 40 and R for its working neighbour 8 or 23. The following
example uses setting 20, first priority, choice 0 and two switches.
These are local entry numbers, starting at one.

| Pair | First payment H → R | Reply R → H | Second H → R | Third H → R |
|---|---|---|---|---|
| 19, 8 | 718 → 618 | 619 → 719 | 722 → 620 | 725 → 622 |
| 40, 23 | 714 → 615 | 616 → 715 | 718 → 617 | 721 → 621 |

Count a word after its starting entry through its ending entry.

* H records the reply, then issues through doors 0, 1 and 2 twice.
  Write $A_1,A_2$ for those durations.
* R replies, then receives the second payment as its very next
  entry. Write $Z_1$ for this single gap. Write $Z_2$ for the
  interval from that receipt to the third. It ends on the same
  incoming door and contains at least one extra entry.
* The handling at R from the first receipt through the reply is
  outside both comparisons. Its signed word has one, two or three
  entries across these trials. No time price is assigned to it.

The retrospective reader takes the first matching exchange starting
on H's working issue 203 through 206. For **each pair** the four
start counts are 100, 92, 36 and 28 across the 256 histories. Every
selected comparison uses direct tickets. No choice among relay
copies of the same report enters.

## A delay bound without a synchronized origin

Consider any translation to comparable durations respecting the
signed orders. Let $E$ be the positive issue-to-receipt duration of
the reply and $D_1,D_2$ those of the second and third payments.
Starting from R's reply gives $Z_1=E+A_1+D_1$. Starting from
H's second issue gives $D_1+Z_2=A_2+D_2$. Hence

$$
D_2-2D_1-E=(Z_2-Z_1)+(A_1-A_2).
$$

It suffices that $A_1\ge A_2$ and $Z_2\ge Z_1$. These **two local
comparisons** are invariant under independent constant changes of
unit at H and R. Any fixed nonnegative increment per door and
direction would give both signs. The test needs them only here.

Equal spacing of H’s issues to R would instead imply $A_1<A_2$.
The reply arrives strictly after the first issue to R. Thus the
first gap starts partway through an issue interval and the second
covers a full one. The two assumptions cannot be combined.

With equal forward delays and equal H gaps instead, the single
entry must take **longer** than the multi-entry word by $D_1+E$.
This is a way to test the conversion independently on R's own
book. The direction of the discrepancy is forced even if the
reply delay differs from every forward delay.

The durations end when the recipient writes the credit. For a
hypothesized common flight time $f>0$ and nonnegative additional
delay before each booking, the two local signs require at least
$2f$ of additional delay on the third booking. They cannot tell
which part of that delay occurred in transit.

## Two controls on every complete set of books

The replay assigns comparison dates to every signed event on all
eight books. It checks every local inequality and all ticket
matches. Each control extends one selected comparison at a time,
without giving any grant a measured date. Both set $A_1=A_2=100$
in arbitrary units.

| Possible translation | $D_1$ | $E$ | $D_2$ | $Z_1$ | $Z_2$ |
|---|---:|---:|---:|---:|---:|
| Every delivery costs one | 1 | 1 | 1 | 102 | 100 |
| Only the third delivery differs | 1 | 1 | 23 | 102 | 122 |

In the second control the final entry of $Z_2$ costs 102, just like
$Z_1$. A unit flight plus 22 units before booking also gives that
translation. These controls establish feasibility for the indicated
local gaps. They do not impose a fixed price for each symbol across
the rest of a book. An independent measurement of the two local
comparisons and separation of booking from propagation remain open.

Run `python3 -IBS turnaround.py` for the archive, including both
controls on each of the 512 comparisons.
