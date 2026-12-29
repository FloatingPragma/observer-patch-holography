# Which readings survive a change of apparatus?

**Two contacts and the outside receipts tell the observers which half
of a six-station ring received a grant.** Three alternating contacts and
six local clock phases recover its exact entry and the six tick counts.
On a complete Level 1 sphere this worked on all 72 further releases,
including 482 receipts inside the ring. A clock conversion that fit
the earlier observations failed on that same continuation.

These are experiments on **level-indexed repair v0.1**. The calibrated
entry sign names a source group. Its electric interpretation, a proper
time standard and a mass measurement remain open. The final law has
yet to be found.

On a separate preparation, [two clocks](pilots/README.md) give the
same extra mark for a turnaround. A [delayed launch](../../return_clock/two_products/order_balance/after_capture/README.md)
changes which reference pairs with an already captured deposit.
That limits what the pairing can say about the incoming mass.

## 2a · What the clocks distinguish

Keep the [continuing chamber](../../return_clock/continuing_calibration/README.md)
running. One grant enters the ring after the preceding flight clears.
The laboratory supplies the cuts. The ordinary repair chooses all paid
contacts. An empty catcher can fill, spend and later send a payment
back. Each working register counts its own receipts, including returns.
The source is hidden on releases 49–72. In this experiment a positive
entry means one of positions 0–2 and a negative entry means 3–5,
following the earlier signed calibration. On Level 1 these are the
corresponding **positions**, with no independent calibration in task units.

| Position | Bounded Level 202 | Its catcher | Whole Level 1 | Its catcher |
|---|---:|---:|---:|---:|
| 0 | 32670721 | 32670726 | 0 | 17 |
| 1 | 33358336 | 33358343 | 7 | 4 |
| 2 | 33363969 | 33363974 | 2 | 41 |
| 3 | 33360896 | 33360903 | 13 | 48 |
| 4 | 32674305 | 32674310 | 14 | 11 |
| 5 | 32676864 | 32676871 | 9 | 24 |

Test every one of the 729 initial door settings. Follow the single extra
unit inside, and consume the next local entry at every outside station
it reaches. Reject a mismatch or any unused exterior words. After seven
known launches only one **current** setting remains on both mountings.
The possible counts on successive cuts were 82, 82, 28, 28, 2, 2, 1
at Level 202 and 82, 82, 28, 2, 2, 1, 1 at Level 1.
Different openings can reach the same cut.

Given the next source, the calibrated doors predict the catcher and
all six clock increments through the first outward payment. In the last
24 releases those predictions covered 60 ticks at Level 202 and 46
at Level 1. Completing the reconstruction with the outer books gave
156 and 128 respectively. We checked each flight against both ends
of every transfer. This known-source test reuses an existing recording
at Level 202. [Plan](SERIAL_PLAN.md) · [Reader](continuing.py)

Now hide **all 24 sources at once**. Starting from the cut after 48,
try six possible entries at every release. Sum the number of paths to
each surviving setting. Every path consumes exactly the recorded exterior
words, so the outside stocks and doors agree at each clearance. No
hidden outside state has to be chosen anew. Work backwards to discard
partial paths without a complete continuation.

| Reports added to the exterior books at every cut | Level 202 histories | Level 1 histories |
|---|---:|---:|
| None | 36,043,976 | 25,441,044 |
| Clock phases at positions 0, 3, 5 | 2 | 768 |
| Also position 4 | 1 | 256 |
| Full credit increments at all six | 1 | 2 |

All 64 fixed clock subsets were tested. At Level 202 the three named
phases suffice for all 24 signs, and those four for the entry sites.
The same minima hold for receipt parity. On Level 1 even six full clocks
leave two signs unsettled. On releases 60 and 61, interchange the grants
at 14 and 2. Observer 13 receives from 14 then 2, or from 2 then 14.
Its clock advances once in each case on each release. All six increments
and every exterior word agree. **Reading the payer at 13 breaks the tie.**
The reversed flights finish with the same six ready doors. On Level 202
interchanging entries 68 and 69 preserves every exterior word while
changing the individual inner clock increments.

## 1 and 2a · Why the contact test works

Throughout, each ring member starts and finishes with one resident.
All grants enter on the ring. The following two detectors use the
[contact reader](contact.py) and the outside counts for each release.

**Sign without a clock.** Sum the stock balance over positions 3–5
modulo two. Internal transfers cancel. Every payment across its boundary
contributes one in either direction. Count the payments to and from
those three catchers and the parity of the contacts 2–3 and 5–0.
The result is one precisely for a grant to this half. Both contacts
are necessary among fixed individual edge parities with only exterior
books. For each there is a pair of recorded shots with opposite signs
and identical reports on every other available edge.

**Exact tick counts from phase.** Know the ready doors at the preceding
cut. If a station's radial door is offset d = 0, 1 or 2 from ready and
the catcher received e payments, its total issues lie between
max(0, 3e+d−2) and 3e+d inclusive. One complete turn would pay the
catcher again. For each of its two neighbours the possible incoming
count therefore has width at most one. A station adds those two lower
bounds to its known returns from its catcher. Its actual tick count lies
at that sum or one or two above. Change of phase modulo three selects
the exact value. No duration per tick enters the calculation.

**Exact entry.** A proposed source must pay one more time than it was
credited. Every other member pays exactly its credit count. Check these
prefixes against the six catchers and the receipt counts. If two proposed
sources still tie, their issue lists differ only by a final payment at
each of the two sources. Those two payments must reach the same inside
recipient to preserve all counts. Their edges are adjacent. Either
alternating triple of ring edges includes exactly one of them, so its
contact parity resolves the tie. Advance every ready door by the
recovered number of issues and repeat.

The [4,374 whole-sphere shots](../levels/README.md) include a tie for
every adjacent pair of edges when both parities are withheld, even
with the full tick counts. A fixed set of edge parities must therefore
meet every adjacent pair. Three alternating edges attain this minimum.
The bound concerns this class of reports.

The [registered continuation](CLOCK_PLAN.md) adds 72 grants on the
same Level 1 apparatus. The first 72 frames match the shorter recording
byte for byte. Both detectors pass on all 72 new releases. They read
contact counts and phases after clearance. This is a reconstruction of
a hidden input, separate from a forecast before launch.

## 2b · A failed time conversion

[The clock comparison](CLOCKS.md) gives the measured order, the short
clock rules it excludes and exact witnesses for the earlier fits.
[The batch comparison](BATCHES.md) tests reversible inputs, paid
returns and a proposed energy reading on matched continuations.

## Replay

From this folder run `python -IBS verify.py` for the continuous series,
the contact census, the exchanged sources and the timing witnesses.
[Whole Level 1 and exchanged grants](serial.json.gz) ·
[Extended series](long.json.gz) · [Verification](verify.py)

Run `python -IB replay.py` with NumPy and a C compiler to reacquire the
[ordinary service](replay.py) on the complete Level 1 sphere and on
Level 202 collars of widths 10 and 14. The latter are sparse preparations
on the registered chart. These experiments use no Level 202 production
archive. Compact words carry no source labels. The conclusions apply
to the named reports, including the supplied clearance windows.
