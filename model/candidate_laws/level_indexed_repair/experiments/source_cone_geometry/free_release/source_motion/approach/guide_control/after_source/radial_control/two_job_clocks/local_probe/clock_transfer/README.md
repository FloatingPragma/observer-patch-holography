# Two observers compare their clocks using four round trips

**Y counts 153 incoming credits between two requests. O can place those same two events exactly 83 of its incoming credits apart.** O sends each request directly to Y. Y receives it and pays a reply back to O. The reply is O's very next incoming credit after the request. The intervening Y event therefore has a unique date on O's whole-credit count, even when outward and return delays differ.

Both observers stay active for all 153 pilot turns. O (…788060) addresses payments 14, 22, 86 and 94 to Y (…788051) after the registered near-probe experiment. Y accepts each identified deposit, and work paid at Y carries its native three-door sequence through an actual reply to O. K (…788063) independently pays marks to O; F (…788054) independently pays marks to Y. Each observer can read all its incoming credits or just its named pilot. [Registered forecasts](PLAN.md) · [Complete paid tickets and bids](books.json.gz)

| Between Y's receipts of requests 14 and 86 | Original O grant pattern 2,3,3 | Positive control 2,2,2 |
|---|---:|---:|
| Y, all incoming credits | 153 | 180 |
| Same events, bracketed on O's whole-credit count | 83 | 110 |
| Y, counting only F receipts | 81 | 108 |
| Same events, bracketed on O's K-receipt count | 81 | 108 |
| Continuous O-credit interval allowed for the Y span | 82 to 84 | 109 to 111 |
| Continuous K-credit interval allowed for the Y span | 80 to 82 | 107 to 109 |

Moving the comparison to 22→94 reproduces the table. Moving one endpoint forward by eight requests adds nine K receipts in the original and twelve in the positive control, as predicted before acquisition. At fixed apparatus, loading C or leaving it vacant gives the same spans on both guides and both collar widths. Each C holding retains its original one- or two-grant bid.

## How two local receipts bound a remote event

For each of the two events *i*, O records a send and the matching return. The agreed tickets order **O sends → Y receives → Y pays → O receives**. If the Y event falls between O dates *aᵢ* and *bᵢ*, the span between remote events 1 and 2 lies between *a₂−b₁* and *b₂−a₁*. Each induction step is just an inequality of recorded order. It uses no estimated midpoint, echo symmetry or common start time.

In the ordinary runs O sends at whole-credit count *s*, and the reply itself is its next credit, *s+1*. A strictly intervening event has whole-credit count *s* in every order compatible with the tickets. On a continuous credit graduation the event can lie anywhere between *s* and *s+1*. Both ends of every prompt round trip also fall between the same consecutive K marks at O. A continuous graduation of *that* stream accordingly leaves one bin of uncertainty at each remote event. Each request is itself a full credit at Y.

Changing only the number of grants O receives per K mark gives a resolving control. Y's total credits per K credit move from **17/9 to 5/3**; F marks per K mark remain one for these windows. Even on a continuous K graduation the Y/K ranges **153/82 to 153/80** and **180/109 to 180/107** are disjoint. The 14→94 window gives 170 Y credits per 93 O credits, or 200 per 123 in the positive control. With separate fractional dates in the two C holdings, their mean Y/O gains can differ by a factor at most 94/92 or 124/122, respectively. The whole-credit gains agree exactly.

## Make the reply deliberately late

At request 86, let the incoming unit pay Y's first side door. Withhold the two remaining local grants until five further F marks reach Y, then release them. O's request, Y's receipt and both source bids are unchanged. The return now arrives **five K marks later**. On the original ring the vacant O send and return read 96 and 101 K marks. Occupied O reads 97 and 102. With immediate replies the respective pairs were 96/96 and 97/97. All per-payer, per-receiver and per-payload ticket totals match on each preparation, and request 94 recovers the prompt bracket. Using the designated 14 and 86 round trips alone, the whole K-count enclosure widens from 81 to **81–86** in the original apparatus and from 108 to **108–113** in the positive control. The delayed response makes the loss of precision measurable. [Asymmetric-return records](late.json.gz)

In a second control Y retires the 86th deposit and receives the same scheduled supplementary grants. Its first two side payments occur, but the designated 86th return disappears. The other three round trips remain available. All controls keep the clock motors running.

These results calibrate finite spans of named observers' records under the given source and pilot preparations. Comparing those spans as physical proper-time rates still requires a calibration from the recorded ticks to proper time. The known change of grant pattern shows that a change in the total-credit rate can come from the instrument itself.

The [earlier K–O comparison](prior_meter/README.md) identifies the individual extra payments behind a one-tick source contrast. The [all-receipt check](affine/README.md) determines exactly which clock readings admit a constant relative rate, with a separate origin on each run.

Run `python3 -IBS read.py` to verify the two archives. In the reference simulator environment, `python3 -IB acquire.py` and `python3 -IB acquire.py --late` reproduce them.

[One deposit at 15](beat/README.md) produces a finite signal even with the meter motors off. [Independent F and K pilot readings](weights/README.md) admit a common one-to-one transfer under both funding patterns.

[Two successive releases](flight_pair/README.md) are separated by 38 source marks. The landing separation changes from 34 to 42 marks when the second release takes the detour instead of the first. Paid calibrations suffice to determine the sign of the duration change with a bound on clock drift.
