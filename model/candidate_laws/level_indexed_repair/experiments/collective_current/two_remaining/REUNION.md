# Can an outside reader tell which route changed?

**Register 129330 can.** Its 40th receipt from 123597
arrived at credit 120 when the laboratory filled the right
gap early. Moving that grant forward one payment on the
same route moved the receipt to credit 121. The outside
reader was never funded. It needs only its own ordered
book to read this difference between copies.

This is [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](REUNION_PLAN.md) ·
[Selection](MOMENTS.md) · [Grants](reunion_run.py) ·
[Records](reunion.json.gz) · [Check](reunion.py)

## 2a · The earlier encounter

On the ordinary Level 202 opening with seed 86103, 123598
(X) has two missing payments at credit 95. The gaps leave
by different contacts.

* Left goes through 123595, 123610, 123615 and 123608.
* Right goes through 123597 (Y), X, 123593 and X.

They meet at Y, which takes just one receipt at credit 114.
The left and right names identify routes. They imply no
particle labels. Other traffic also crosses this region.

Use the [cuts in the plan](REUNION_PLAN.md). Supply one
external unit per selected branch, first at the two stations
just after the split, then on separate copies one payment
farther along. A third comparison supplies the same total at
the meeting. Reuse the ordinary copy and the single late
grant for either arm. No observer has access to other copies
in one run.

Y has doors 0, 1, 2 to 129330, X and 123608. At its first
visit on the right route Y pays 20, then 120 on the next
departure. Here 20 means side 2 followed by side 0. An early
right grant changes these to 201 and 201. This puts side 2
first instead of 1 at the meeting. Later grants leave 1 first.

## 2b · Testing both contacts and later replies

The three strings give Y's issues on the departure after
the reunion and on its next two departures. The last column
gives the outside reader's credit for ticket 40.

| Grant | At reunion | Next | Third | Credit |
| --- | --- | --- | --- | ---: |
| None | 1 | 201 | 201 | 121 |
| Early left | 12 | 01 | 201 | 121 |
| Early right | 20 | 12 | 012 | 120 |
| Early both | 201 | 20 | 12 | 120 |
| Next left | 12 | 012 | 012 | 121 |
| Next right | 12 | 01 | 201 | 121 |
| Next both | 120 | 12 | 012 | 120 |
| Late one | 12 | 012 | 012 | 121 |
| Late two | 120 | 120 | 120 | 120 |

On the first departure each of the three receivers gives one
bit for a receipt from Y. Take both minus left minus right
plus neither, in door order. The early contrast is $(0,1,-1)$.
Both other contrasts are $(1,0,-1)$. The planned predictions
matched. A nonzero difference persists even for two grants
made at Y after the transit. The difference alone cannot
establish an interaction between travelling particles.

## 1 · What explains the replies?

After seeing the replies we checked the entire response.
Start with just the ordinary books and the grants. Track
cumulative differences relative to ordinary traffic. At a
sending visit write e for earlier extra issues, g for grants
plus extra receipts so far, n for the ordinary issue count
on this visit and r for the ordinary surplus above the parked
unit just after paying. Compute r as three plus receipts
minus issues to date. The new cumulative difference is

$$
e'=\min(e+3-n,\ g+r).
$$

The first bound comes from capacity, the second from supply.
The rule pays up to the smaller bound. The funded copy pays
$n+e'-e$ times, starting e doors later in cyclic order than
the ordinary ready side. The ordinary last paid side before
the visit fixes that side even for a silent visit. Compare
the resulting contact lists and update each neighbour's
receipt difference. Include contacts lost as well as gained.
The cumulative difference on each directed contact stays
nonnegative by induction, since a longer cyclic prefix
contains the shorter one.

These difference equations reproduce all 3,096 entries across
16 registers, nine settings and nine consecutive half-services,
including the ordinary control. They use the unassisted
records over the whole comparison interval. This is a
calculation across copies. The initial test of the receiver
bits used the plan. There is no residual in this panel
requiring an extra binding mechanism. The experiment leaves
open a larger collective mode, charge, spin and rest energy.
Receipt numbers supply no independent physical duration.

## Replay

Run `python -IBS reunion.py` here with Python 3.11 or later.
With NumPy and a C compiler, run `python -IB reunion_run.py`.
The uncompressed archive has SHA-256
`89773fff1c6d2a6e7d068c9a515662304fc93121bf03941a2f92b2fde838a9bb`.

The laboratory used placement one, stock four and ascending
priority. It settled regions of radii 96 and 98 centred at
home 61798, reversing independent work on the larger one.
Both yielded the same local words. The ordinary prefix matched
the [earlier acquisition](moments.json.gz). The last comparison
was at half-service 86 within the certified common neighbourhood.
Only the prefixes transfer to matching openings on Levels 9
through 202. The funding and record cuts are supplied, and
the opening was selected for its observed reunion.
