# An order reading changes at fixed ticket exposure

On the held Level 202 opening, observers 45 and 66 date pulses 8 and 9
at credits 1932 and 1935, and 1963 and 1966, respectively. The eight
source placements all give those same four readings. Switching the grant
between homes 0 and 3 preserves every ticket inside this interval on four
paired comparisons. In three pairs it changes which tickets precede which.
The difference survives relabelling the tickets. [Pulse preparation and
consensus order](../README.md) · [Exact readings](results.json)

**2b · Shared order.** Each pooled event is a paid ticket matched in the
books of both parties. Count one strict precedence relation for each pair
of distinct tickets connected by a directed path. The width is the
largest number of mutually unordered tickets. The replay certifies each
width with an incomparable set and a partition of all tickets into that
many ordered chains. Each such set can take at most one member per chain.

| Source masks, seed 1501 | Identical tickets, including pulses | Strict relations | Relations that change | Width | Tickets whose dates change |
|---|---:|---:|---:|---:|---:|
| 2 → 3 | 599 | 131,798 → 131,798 | 0 | 3 → 3 | 0 |
| 6 → 7 | 354 | 50,397 → 50,414 | 159 | 4 → 4 | 8 |
| 10 → 11 | 596 | 130,064 → 129,815 | 251 | 3 → 3 | 2 |
| 14 → 15 | 357 | 51,596 → 51,545 | 299 | 5 → 5 | 11 |

Each ticket's dates include entry and credit at both endpoints. For
example, ticket (371,2,688) precedes (381,1,683) on placement 10. That
precedence disappears on placement 11. These comparisons pool the local
books after clearance. Observer 434 can also read a reversal of two
positive entries directly on placements 10 and 11. The same detector
was then tested unchanged on four fresh openings. [Local reading](local_order/README.md) · [Held openings](local_order/holdout/README.md)

**Same source, fixed exposure.** Before the probe the eight source homes
can compare fresh issues less receipts at each home across the source
clearing. In pair order (0,3), (2,9), (4,13), (6,1),
the comparison identifies placement 11 when homes 3, 9, 4 and 1 report
one grant each. This is the same funding question picked on seed 1500.
Here the answer comes from the source homes' own books. The separately
tested distant detector at homes 45 and 66 has a different response on
seed 1501. [Source protocol and held detector control](../../../cut_variance/entropy_volume/material_probe/README.md)

Use the original exposure weights `(1 + tχ)/8`, where χ is the parity
sign of the three variable switches and −1 ≤ t ≤ 1. The two settings in
each table row have opposite parity. Each row therefore retains total
weight 1/4 throughout. The full probability distribution of ticket
identities in the selected region is fixed, as is the distribution of
any fixed function of that member set and of the measured widths. The
chance of the source answer “placement 11” is (1+t)/8. Its binary record
entropy increases at rate ln(7)/8 nats at t=0. The mean number of strict
relations in the later pulse record is **(727,427 − 181t)/8**. Only the
exposure weights are supplied in this calculation. The response for each
placement is read from the paired books. This establishes a source and
order comparison under exact exposure matching. Giving it a response in
units of area requires an independent geometric calibration. Identifying
this binary entropy with the matter entropy in a gravity theorem also
requires a physical implication.

**A fixed-entropy control.** Start from equal exposure to all eight
settings. Move probability δ from 6 to 7, with |δ| ≤ 1/8. The member-set
distribution, width distribution and chance of the earlier placement-11
answer all stay fixed. The mean strict-relation count shifts by 17δ. A
transfer from 14 to 15 gives −51δ. Combining transfers 6→7 and 15→14
gives **68δ** while preserving every individual grant probability. Of the
pairwise switch distributions only that of the first and fourth changes.

Suppose these transfers preserve proper spatial volume and are admissible
variations of the proposed gravity theorem. Take the source entropy to
be that binary reading's entropy and mean boundary area to be the mean
of a fixed strictly monotone function f of the strict-relation count.
For the 6→7 transfer, the area derivative would be
f(50,414) − f(50,397), which is nonzero, while the entropy derivative is
zero. Therefore no equation of the form dS + λ d⟨A⟩ = 0 with nonzero λ
can use those two readers for all those variations. The combined
transfer gives the same obstruction even with each individual grant
probability held fixed. A theorem requiring all pairwise source
marginals fixed permits the parity variation above and can exclude
these transfers. A different source entropy, area reader or
proper-volume control calls for its own test.

## Can the ticket count itself calibrate a 3+1 diamond?

For a straight timelike separation of duration T in flat 3+1 spacetime
with light speed one, the spatial slices of a causal diamond are balls
of radius min(t,T−t). Integrating their volumes gives four-volume πT⁴/24.
The widest slice has boundary area πT². Test the proposed calibration in
which the number N of strict interior tickets is proportional to the
diamond four-volume. Only this test excludes both boundary tickets.

Take any intermediate ticket x with positive child counts N₁,N₂. Write
the three counts as Nᵢ=kᵢTᵢ⁴, including the parent. Write D for the
ratio of the largest to smallest kᵢ. Any Lorentzian time separations
assigned to the three diamonds satisfy T ≥ T₁+T₂ by concatenation of
causal curves. Hence

    (N₁^(1/4) + N₂^(1/4))⁴ ≤ max(kᵢ) (T₁+T₂)⁴ ≤ D N.

This finite necessary test uses no clock rate, clock origin or length
unit. In a flat control with endpoints at times 0 and 4 in the same
place, the midpoint gives exact counts proportional to 16, 16 and 256,
so D=1 suffices. Taking endpoints at 0 and 5 and a middle event at
time 2.5 and radius 1.5 keeps both child proper times at 2. The parent
then has count proportional to 625 and also passes.

| Opening, placement, pulses | Strict child counts | Strict parent count | Required spread of N/T⁴ |
|---|---:|---:|---:|
| 1500, 11, 7–8 | 136 and 33 | 192 | >5.94 |
| 1500, 11, 8–9 | 256 and 83 | 341 | >7.11 |
| 1500, 6, 8–9 | 189 and 188 | 392 | >7.69 |
| 1501, 11, 8–9 | 330 and 201 | 594 | >6.99 |

Each of the 32 registered regions contains a split requiring D>3.95
with at least 32 tickets in each child. The strongest split has at least
128 in each child. On that split any common conversion allowing
symmetric fractional count error needs more than 76.99% tolerance,
since D ≤ (1+ε)/(1−ε). A fourth-root enclosure with integer arithmetic
certifies the inequalities. The receipt includes the witness ticket,
raw counts, and bounds at each [registered size cut](PLAN.md). The
reader independently repeats the selected counts on the unrestricted
ticket graph.

Event density, sampling error and curved diamond shape can all affect
this ratio. The test excludes exact homogeneous counting in flat
diamonds of matched tickets. It does not estimate curvature or exclude
a stochastic sampling model. Even a calibrated causal four-volume
would leave the gravity theorem's fixed **spatial** volume and waist
area to establish. A distinguishing next measurement is to range to
several directions on the same cut, compare independently dated radar
returns and transverse separations, and bound the spatial volume and
boundary area on both source exposures. The response would have to
survive matching that measured spatial volume and ordinary-source
calibration. OW-19 and OW-26 remain open on these premises.

Run `python3 -I -S -B check.py` with Python 3.10 or later. It checks the
archived law outputs and reproduces the receipt. [Reader](check.py)

A [shared three-ticket cross-section](volume_matching/README.md) keeps the same past and future membership while equal-date nested regions change by up to 50 tickets. It gives a named region for an independent volume calibration.
