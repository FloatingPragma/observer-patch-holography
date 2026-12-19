# Did the hand travel between the two clocks?

**1 · 2a · 2b. No hand leaving either clock reached the other before
its next read or the end of repair.** This holds for all 443 active
closes at each clock on L3-1663001. Four of the six
[clock comparisons](../clock_past/fresh/CLOCK.md) allow contact
paths. None of those four carries the source hand all the way.
This test leaves open responses through changed offers, fields,
appointment priorities or combinations of successive carriers.

[Complete receipt](lineage.json) · [Reader](lineage.py)
· [Independent controls](test_lineage.py) · [Separate preparations](PLAN.md)

## The six actual hand histories

Take A = 0, B = 1279. The ordinary settlement reached consent at
443 with 183 strict repairs. A and B have the same active records at
their separate seals 491 and 487. The full archive check verifies
both copies including all slot identities, words and active signs.
The [manifest](../clock_past/fresh/view/manifest.json) digest and
the two receipts are in [lineage.json](lineage.json). Each home
counts π/(6 log 3) per active write on the reference clock. Labels
on different clocks supply no synchronization.

Start just **after** the named local close. If a sign was read there,
the hand is now freshly prepared. A dash in the sign column means
no read. The first opportunity is the earliest appointment at
the opposite home reachable along ordered contacts, including
unchanged loads. The next column gives that home's first hand
reading at or after this opportunity. The last column gives the
actual first read of the hand we followed.

| Source | Sign | Opposite deadline | First opportunity (write, slot) | First available opposite sign | Source hand first read (home, write, sign) |
|---|---|---|---|---|---|
| A 6 | — | B 15 | 15, 0 | 15 − | 64, 25 − |
| A 8 | — | B 16 | 16, 2 | 18 − | 64, 25 − |
| B 109 | — | A 119 | 119, 0 | 125 − | 1159, 394 − |
| B 110 | − | A 121 | 121, 0 | 125 − | 1278, 122 − |
| B 15 | − | A 25 | 26, 1 | 30 + | 1273, 16 − |
| A 101 | − | B 110 | 111, 1 | 122 − | 3, 115 − |

Only three of the six source closes have a hand outcome. Every
source has a committed journal entry. Slots are zero-based. The
[planned intervention](PLAN.md) on the following write selects the
moving odd split if present and otherwise the first appointment.
The ordinary local words there, in table order, are 40, 40, 68,
40, 52 and 40. Word 40 compares two singles. An offer reversal
there preserves the immediate split but can change the pulse.
This table uses the original delivery alone.

### The two missing links

* At B 15 the reset hand steps on 16 through 1278 to 1273. Both
  outgoing words are 52 and both reversed words 68. It is read
  there immediately. The actual minus at A 25 belongs to a hand
  last reset at home 3 on 5.
* At A 101 the reset hand stays through 114. On 115 the 28/12
  comparison with 3 carries the hand to 3 for a minus reading.
  The actual minus at B 110 belongs to a hand last reset at 1276
  on 108.

“Opposite” denotes the other receiver. The signs alone cannot
identify a route. For each marked target and the first available
opposite sign, the reader walks the permutation back to its last
preparation and verifies a forward return to the same read.

## How a trajectory is identified

The [Thread trigger](../law.py) reads after a changed home ends
on a single. The [hand interaction](../../unison_loom/law.py)
exchanges hands precisely for a moving odd split. These are words
12, 28, 52 and 68. Follow the same hand to the next slot at its
new home. At each close stop at the first recorded read, or at
consent if no further active read is made. The
[re-preparation](../../unison_weave/law.py) is the same for both signs.
The reading can depend on earlier rotations and links. The outgoing
hand at a reset carries no copy of the preceding sign. No simulator
hand vector or latent identity enters the reader.

A single hand stays paired with a single load through any such
exchange. Upon its first swap it must be read by that write's end.
Indeed any further swaps carry it to a changed home ending on a
single, and remaining contacts there without a swap keep it single.
It may move through several slots in that write. An initial vacancy
or double can carry a hand across writes. Stop attributing a unique
material identity at a meeting of equal deviations or a cancellation.
Neither meeting swaps the hands. For instance B 109 starts with a
double. Its first 11 transfers precede an equal meeting on 117 at
1267 with 1264. The hand continues through 415 transfers in total.
Only the hand assignment persists through that meeting.

## All active source closes and alternatives

| Origin | Closes | Opposite opportunity before stop | With a subsequent or same-write opposite sign | Hand reaches a read anywhere | Hand contacts opposite home | Two successive hand legs back to origin | Distinct material departures returning |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 443 | 434 | 302 | 420 | 0 | 12 | 6 |
| B | 443 | 432 | 416 | 310 | 0 | 10 | 5 |

These are retrospective counts. The same hand can occur at several
source closes, as at A 6 and A 8. The material counts group identical
departures and use the first return before ambiguity. A return can
occur inside a write even if the home sends the deviation onward.
The hand pairs require a sharp source, the first release at another
home and the next first release back at the origin. The release at
the partner starts a different prepared hand.

* A 101 − to 3 on 115 − and back to A on 136 + gives two timed hand
  legs across one seam. The second leg starts at the intermediate
  reset. This is no echo of the original sign.
* The same B–1276 seam has an uninterrupted double out on 62 and
  back on 63, and a second out on 309 and back on 311. On 310
  home 1276 keeps the double all three contacts. A vacancy also
  goes A to 64 on 406 and back on 407. These offer matching
  material comparisons with observed waits. A changed relay offer
  on a moving odd split would change the immediate partner word.
  Independent control of a signal and a clock calibration would
  still be needed for a propagation speed.

In the JSON a crossing is [write, origin, slot, word, destination,
reverse slot]. A release is [write, home, sign]. Reset pairs give
the initial write, the two release triples, and the two crossing
counts. The complete traces are reproducible from the compact
receipts. The reader retains per-origin digests instead of repeating
all overlapping visits.

## What is copied and when

At an active [version commit](../../unison/versions.py) every home
references its own and its three neighbours' previous roots.
Inductively the source close t first enters the opposite root's
ancestry at t + 26 while repair is still active. The two sites are
26 edges apart. A test propagates the latest source index directly
through all 443 commits. For B 15 this gives A 41. For A 101 it
gives B 127. These are dependency horizons. A reference alone
does not show that the remote bit was decoded then.

At consent, actual [terminal delivery](../receipt_ring/README.md)
passes origin handles. Both opposite handles arrive on local
delivery write 469. The full replay checks the sets of handles,
their receipt writes and each local seal chain. Both complete
active histories are available for the present comparisons at seal.
Neither terminal delivery nor a prior root reference establishes a
light path between the earlier hand readings.

## Replay

From the repository root in the [Thread environment](../REPLAY.md),
the first two commands use the compact records. The last also
checks both inboxes and terminal chains from the original archive.

~~~sh
d=model/candidate_laws/unison_thread/signal_clock
p=model.candidate_laws.unison_thread.signal_clock
python -m "$p.lineage" | cmp - "$d/lineage.json"
python -m pytest -q "$d/test_lineage.py"
python -m "$p.lineage" ../runs/thread-clock-past-166 | cmp - "$d/lineage.json"
~~~
