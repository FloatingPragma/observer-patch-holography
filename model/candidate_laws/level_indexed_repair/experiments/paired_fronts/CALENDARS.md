# Can one clock rate explain both directions on the same contact?

On level-indexed repair v0.1, the [comparison by 57 and 34](../cut_variance/nested_sources/annular_balance/shell_transits/clock_trains/README.md)
left three full single-admission receipt histories compatible with
its pairwise bounds. All three admit ordered event times under its
closed tick windows. Two require coincidences at window boundaries.
Replacing receipts with the blocks from our signal experiment gives
only one compatible history, on a different preparation.

## 2a · What the local clocks count

Use the original 64 bounded Level 202 preparations and both ordinary
drives, with the original contact order, directed ordinals and payloads.
We knew the earlier results before doing this comparison. The new
clock alternatives are exploratory. Each clock starts its local
counts at admission. For raw credits we keep the original start
values since changing a clock origin is free.

| Reading at each direct ticket | Single admission out of 64 | Eight instalments out of 64 |
| --- | ---: | ---: |
| Receipt count | 3 | 0 |
| Number of incoming blocks begun | 1 | 0 |
| Largest incoming count on any one door | 64 | 64 |
| Largest incoming count excluding the measured door | 29 | 2 |

The third line looks ideal. At **every one of the 10,984 direct
tickets** each endpoint's largest count equals its count of receipts
on the tested contact itself. Thus the apparent agreement can be
obtained by counting that very exchange. The last line removes this
shortcut. Even there the other two doors can respond to the same
grants. A compatible history alone gives no independent measurement
of a physical propagation time. The final law remains open.

## 2b · An exact test of the two calendars

Match each original ticket and check that both stations put the
tickets in the same order. For an event let p and q be its two
clock readings. Allow the time at 57 to be anywhere in [p,p+1]
and the scaled time at 34 anywhere in [rq,r(q+1)] with rate r>0.
Allow ties and require time to be nondecreasing in each book.
Call the event times a and b. With i = 1 for 57 paying 34 and
i = 0 for 34 paying 57, constant one-way delays imply

    b − a = h + i T.

Here h includes the unknown clock offset and T>0 is the round
trip without local waiting. Conversely one may split T equally
between the two directions and absorb the remaining difference in
the origin. The test allows a different offset and rate for each
history and uses no delay setting from a different preparation.

Count switches from 1 to 0 up to the current event by k, and put
j = k+i. The two event times can be written

    a = w + k T
    b = w + j T + h.

Both books are ordered exactly when the successive w values are
nondecreasing. At a 1 to 0 switch, b enforces the condition. At a
0 to 1 switch, a enforces it. The allowed windows for w are

    [p − k T, p+1 − k T]
    [rq − j T − h, r(q+1) − j T − h].

A nondecreasing choice exists exactly when every lower endpoint
so far fits below both current upper endpoints, including equality.
Taking the largest lower endpoint so far gives a witness. Comparing
endpoints from opposite books bounds h from each side. All lower
bounds on h must fit below all upper bounds.

[The exact reader](calendars.py) clips a polygon in r and T. A
same-direction pair spanning at least two ticks at 34 bounds r
above by the full width of the 57 book. Each switch type occurs,
so the round trip is bounded by the width of each scaled book.
At a vertex with largest T, a failed comparison supplies a linear
inequality satisfied by every solution. Each cut removes that
vertex, and only finitely many endpoint comparisons exist. A
positive solution gives an explicit second check by constructing
both calendars in the original coordinates. This is a feasibility
test on the direct tickets with the chosen tick uncertainty.

The single-admission cases 1507/4/0 and 1508/1/0 force r = 1.
For each direction the largest and smallest q−p differ by two.
The admissible offset collapses to a point, using both extremes of
the closed windows. A half-open convention would lose these two
cases. The remaining case 1507/2/0 permits, for example,
r = 211/210, T = 17/30 and h = 4981/420 with the original credit
origins. The block clock permits 1507/7/3.

Run `python3 -IBS calendars.py`. Counts refer only to these books.
The [earlier silent interval](SILENCE.md) and this drive use
different preparations. Neither supplies a rate for the other.
