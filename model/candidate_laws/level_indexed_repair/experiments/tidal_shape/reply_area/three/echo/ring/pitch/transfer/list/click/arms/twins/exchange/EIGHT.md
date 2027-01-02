# Eight payments separate two assumptions about time

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Observer 19 pays 8 directly. They agree on which payments went out, which arrived and where a reply fits. Could every payment to 8 have taken the same time, including handling?

* **No**, if each observer adds a fixed nonnegative amount to its own clock for each kind of entry, even if the observers then use different fixed modular intervals to compare dates. Eight payments suffice.
* **Yes**, if they time entries by their places in a group. Two assignments then give a reply at 19 after **10 or 12** units for the same turn of 100. Both fit all eight books. The offset 8 used below is supplied. These are examples in a wider range.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=eight-payments) · [Exact check](eight.py) · [Preparation and controls](QUESTION.md) · [Other openings](SWITCH.md) · [Later pulse](LIMIT.md)

## What the two neighbours compare

Number issues from 19 to 8 and the corresponding receipts at 8 in order, starting at one. Call these tickets. At 19 a triple of issues ends with a ticket. The first two go to the collector. The following lists start just **after** one ticket and include the next. An arrow points in the direction of the payment relative to the reader.

| Reader | From ticket 4 to 5 | From ticket 5 to 6 |
|---|---|---|
| 19 | triple | ←8, triple |
| 8, ordinary priority | ←21, →21, →3, ←3, ←19 | →19, →21, ←19 |
| 8, reversed priority | →21, →3, ←19 | ←3, →19, →21, ←19 |

At each end there is just one earlier reply through ticket 5. So →19 and ←8 in the last column are the same second reply. This table and the counts below hold in all 224 [probe and control histories](QUESTION.md#predictions-and-controls), before any of the late probes.

### What a constant delivery time would imply

Allow a different price for each door and direction at each observer. Read the cumulative price immediately after each entry. Compare dates in any proposed optical description where 19's send dates plus a constant $D\ge0$ equal 8's receipt dates. Replies can take different times. Require positive total travel and handling on the round trip of ticket 5 and the second reply.

Measure each observer's prices in units of the price of its own block from ticket 2 to 6. The next section proves that these units exist and that the **normalized prices** at the tickets must agree, even with the allowed nonlinear clocks.

* At 19 let $J$ price a triple and $K$ price a receipt from 8.
* At 8 let $B$ price the last two entries →21, ←19 in the last column. Let $V$ price the preceding part of that column through sending the reply.

The middle column at 8 contains both entries of $B$, in either priority. Thus $J\ge B$. The last column gives $K+J=V+B$, so **$K\le V$**. From ticket 5, the price up to receiving the reply at 19 is at most the price up to sending it at 8. In the aligned dates this puts the receipt **plus** $D$ no later than the send. That contradicts a positive round trip.

### Why different clock rates cannot rescue those prices

For each of the blocks 2→6, 3→7 and 4→8 the door counts at 19 are $(4,4,4,2)$, in issue order 0, 1, 2 then receipt. At 8 the counts are $(2,2,2,1,4,1)$, in issue order then receipt slot order. Each observer therefore adds the same amount in each of its three blocks.

Zero prices do not evade the test. If a triple costs zero then 4 and 5 coincide, so both entries of $B$ cost zero. The reply is then dated at ticket 6 at both ends, impossible for a positive round trip. Hence a triple has positive price. The gaps at 19 from 2 to 3 and 3 to 4 cost a triple and a triple plus a receipt. Tickets 2, 3 and 4 have distinct dates. Both block prices are positive.

Normalize each observer's block price to one and put its price origin at ticket 2. Write $X$ for 19's optical date shifted by $D$, and $Y$ for 8's date. Suppose $X'=P(X)$ and $Y'=Q(Y)$ with positive rates on the ranges used and polynomials of degree at most two. This covers affine clocks and the [modular flow on one interval](https://github.com/FloatingPragma/observer-patch-holography/blob/f9bc104fd408642981531d9e0f34af9b6b1c4e68/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2180). Translation and normalization preserve the class. No common clock origin, interval or rate is assumed.

For $P(x)=ax^2+bx+c$, form

$$
A=\begin{pmatrix}b/2 & c\\-a & -b/2\end{pmatrix}.
$$

For a vector evolving by $u'=Au$ the ratio $u_1/u_2$ obeys the required scalar equation. Advancing one unit of price therefore acts by the fractional linear map of $\exp A$. The two unit maps agree on three distinct inputs, the dates of tickets 2, 3 and 4, with outputs at 6, 7 and 8. Hence the maps agree and their matrices are proportional.

Since $A^2$ is scalar, $\exp A=mI+nA$. Its trace-free part is nonzero because the map moves ticket 2. Taking trace-free parts therefore makes the two generators proportional. Integrating the reciprocal rates over the common dates 2 to 6 gives one for both, so the rates coincide. Starting at the same date at ticket 2 they give the same strictly increasing function. Equal dates at 4, 5 and 6 now force equal normalized prices, as used above. This uses the same rate class as [the crossing test at 7 and 18](https://github.com/FloatingPragma/observer-patch-holography/blob/f9bc104fd408642981531d9e0f34af9b6b1c4e68/model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/THIRD.md).

## An assignment that survives every matched payment

Keep the books fixed. The following numbers specify a possible interpretation. The experiment supplies the priority and who was funded first. Each sponsor and relay needs only its own entries to read intervals.

1. **19 and 40.** At each sponsor put working issues at multiples of 100 from its own origin. Put the preceding issues one and two units earlier. If a return follows the working issue, date it $8+2d$ later. Take either $d=1$ or $d=2$ throughout.
2. **8 and 23.** Start a new intake at the first receipt, a receipt after an issue or a receipt whose slot does not strictly increase. For intake $k$ set the sponsor slot at $100k+d$ from the corresponding sponsor origin. Other receipts differ by their slot difference. Date issues through doors 1, 2 and 0 at offsets 4, 6 and 8 from that sponsor slot. Add 8 to offsets for doors 1 and 2 if door 0 was already used in this intake. Door 0 pays the sponsor.
3. **Compare the pairs.** In ordinary priority place 40's origin 97 units after 19's if 19 leads, 3 before if 40 leads. With reversed priority use 3 after or 97 before. This alignment is supplied. Changing just the offset to 50 on the histories led by 19 in QUESTION breaks the combined test on 98 of 224 histories. An offset of −50 fails on all 224.
4. **21, 38, 10 and 3.** Leave their dates free subject to strict local order. Match all payments to the eight readers by directed door and ordinal. A receipt is its issue plus the same $d$ everywhere. The collector has no book here. A grant recorded at a local cut has no separate measured duration.

This explains how the assignments pass [the independent test of alternating durations](https://github.com/FloatingPragma/observer-patch-holography/blob/e231a241d0506fa5c258bd0b14719991f516eedc/model/candidate_laws/level_indexed_repair/openRSI/switch/transit/intake/dial/radar/inquiry/arrival/RATIO.md). When a reply at 8 immediately precedes the next ticket, its final receipt step costs 92 and the triple at 19 following that reply costs $92-2d$. With no reply and extra entries at 8, that final step costs less than 100 and the triple costs 100. The ratio crosses one because the reader remembers the intake.

The [check](eight.py) uses one variable per issue. Each neighbouring pair of entries gives a lower bound on the second issue date in terms of the first, correcting for the receipt offsets. In these acyclic graphs propagate the largest bounds in order and test every fixed date. The strict margin of a millionth is sufficient since each path has fewer than a million edges and fixed dates and delays are integers. The two complete sponsor report lists are recovered separately from the matched books.

| Archive | Histories passing for both delays |
|---|---:|
| [Question](QUESTION.md) | 224 |
| [Later pulse](LIMIT.md) | 256 |
| [Switch](SWITCH.md) | 2,880 |
| [Restore and omit](SWITCH.md) | 256 + 256 |

Run `python3 -IBS eight.py` here. The rule was developed using Question and checked on samples of Later pulse and Switch. Both fits were predicted before applying this rule to Restore and Omit. These are related archived schedules. Summing common initial entries separately at each observer, the restored books share 82–90% of their entries with the matching later-pulse books and the omission controls share 55–60% ([check](phase_clock.py)). The test covers 4,803,976 matched payments, counting repetitions across schedules. Since the bounds and four local assignments are affine in $d$, interpolation gives witnesses throughout $1\le d\le2$.

## How much can the reply fraction change?

With free relay and worker dates, **every fraction strictly between zero and one** is possible on the 224 Question histories. Keep equally spaced working issues at both sponsors and one common positive delay per payment. The checker first constructs two limiting assignments using weak order and zero delay. Collapse all three issues to the same date in each turn. Put every reply at its working issue in one assignment and at the next turn in the other. Both assignments pass the whole order graph.

Interpolate either limit with the strict $d=1$ assignment above. Every positive weight on that strict assignment restores strict order and a positive common delay. The turn remains 100, so the same weight gives the same fraction across all trials. An arbitrary interior fraction follows by choosing the endpoint on its side of 0.10. This is an existence argument with free dates. It gives no single local rule for the other six readers. The [nine-schedule comparison](PHASE_CLOCK.md) tests precisely the added requirement of transferring interval ratios at 38.

**What would decide it?** At 19 compare the interval from ticket 5 to receipt of the second reply with the interval from ticket 5 to 6, using an independently calibrated process on that observer. The two assignments predict ratios 0.10 and 0.12. A change of units preserves this ratio. A count derived from those same triples cannot decide between them. These books alone establish neither an independent duration nor how much of delivery is travel. The four free worker histories supply order witnesses only. No universal timing rule for those workers, spatial metric or excitation energy follows.
