# Three receivers can distinguish a change of origin

At Level 3 start with A at 2302, B at 2274 and C at 2276. On
the forward opening the four marked bursts are dated 6 at A,
9 at B, 11 at C and 12 back at A. Each date counts that
observer's own receipts. On the first receiving order the first
payment reporting each date gives the following table.

| Receiver | A | B | C | A again |
| --- | ---: | ---: | ---: | ---: |
| 2299 | 8 | 14 | 14 | 14 |
| 2229 | 10 | 10 | 16 | 16 |
| 2187 | 12 | 12 | 12 | 18 |

The last row means that 2187 first learns all three dates on
one and the same ticket. The source of that ticket is C. In
the native instrument one remote counter is visible at a time.
This comparison uses repeated placements, verified by tracing
all three reports on the same set of paid books. A, B and C
are separate stations on a linked circuit. The markers do not
establish one travelling body.

## 2a · A forecast and its limit

The [forecast](PLAN.md) is for the next even receipt at or
after confirmation. Reversing the receiving order can move the
raw reading earlier by one. On the whole Levels 3 and 4 and
the bounded Level 202 chart, all four laps in both preparations
satisfied the table, the exact date test and the ticket links.
That is 192 overlapping windows on 48 preparations. It includes
the 48 windows on the new Level 4 opening. In all 528 successive
three-event comparisons the common receiver first learned the
three dates on a single receipt, even before rounding. Following
the increasing site numbers and then the exterior contact
reaches the exact native receipt without a skipped group in
all 1,872 comparisons. The route takes one, three or five
contacts. An alternative path could arrive just as early.

On whole Level 2 the table, dates and links all held in **28
of 48** windows, including all 24 of the first two laps. Twice
the table passed when the links and dates did not. The radius
of the prepared region here is eight contacts. These are
failures of the forecast on this opening. They do not establish
a minimum size of universe.

## 2b · Excluding a fixed origin

In each preparation collect all 13 positive marks per source
in the fixed window. Compare all 78 pairs at each station.
For the blank and both circulating openings of the three larger
domains, the maximum spread of elapsed counts among the three
receivers is four. Each of the 72 preparations reaches four.
Between the first three columns of the table every pair has
spread six. Even if the source dates are chosen freely, assigning
three columns to just two of those stations must repeat a station.
That would violate the measured bound. This test on the even
closes needs no common zero of the receiver clocks. It uses
their stated count units and the prescribed pairing of receipts.

The bound fails in 14 of 18 such preparations on Level 2.
In phase 2 with ordinary priority, A and C alone cover all
four **close vectors** of the second lap in either cycle. This
is a tie when using the vectors alone. The extra choices need
not supply linked triple bursts. Even on the larger domains a
single adjustment can give spread six. None of those four
controls covers a complete four-column forecast with at most
two origins there. The exclusion concerns the measured origins,
window, schedules and detectors.

## What a direct signal would require

Suppose these linked events are emissions at repeated positions
A, B and C in a stationary chart. Write consecutive emission
gaps as x, y, z for A to B to C to A. Take a symmetric distance
in signal time units. The traveller cannot outrun the signal.
At each receiver let the arrival time be emission time plus
direct distance plus a delay whose range at that receiver is
at most W over the compared events.

If the reports of A and C arrive together, the triangle
inequality gives x + y ≤ d(A,C) + W ≤ z + W. At the receiver
that gets B through the next A together, y + z ≤ d(B,A) + W
≤ x + W. Adding gives y ≤ W. If each pair is resolved only
to a time window of width ε, then y ≤ W + ε. These are bounds
on the entire reporting process, including any time spent
waiting for a report to be relayed.

Slide the argument along the sequence. Each of the three
gaps of an interior lap is a middle gap, so **W + ε ≥ T/3**
for that lap of duration T. No equality of successive lap times
or conversion between clock units is needed. A single native
receipt is one event for delivery. It supplies no bound on
the width of an earlier unrecorded arrival window.

The exact-delivery bound is sharp for this coincidence pattern.
Space the three positions equally at distance s, the emission
gaps also s, and put each receiver a common additional branch
length beyond its corresponding position in this distance
graph. For the receiver at C, the emissions A, B, C incur
delays s, 0, 0 respectively. They arrive together. Rotate the
assignment for the other receivers. It costs W = s = T/3.
These delays may even be fixed per source and receiver. In
particular, the test rules out one common constant delay at
each receiver under those assumptions. It leaves directed
transport, differing routes and stationary relays available.

[Inside clock test](README.md) · [Reader](read.py) ·
[Measured tickets](panels.json.gz)
