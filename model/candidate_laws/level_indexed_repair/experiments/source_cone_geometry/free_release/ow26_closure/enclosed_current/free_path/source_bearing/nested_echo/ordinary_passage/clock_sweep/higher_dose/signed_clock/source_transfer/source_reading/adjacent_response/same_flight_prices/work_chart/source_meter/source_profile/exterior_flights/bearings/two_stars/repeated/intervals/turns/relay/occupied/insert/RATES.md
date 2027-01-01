# The response to funding fixes a clock comparison

**2a and 2b · Bounded Level 202 q97, seed 1477.** From 16's replies
across paired releases, observer 7 recovers **86 relative receipt
counts at 33**. The same response that predicts how a payment changes
later reports also constrains timing. A shared duration per receipt
fails here, even allowing half a tick of error per reading at the
end of each intake.

## Recover a neighbouring clock from replies

On each [funding setting](README.md) k at 33, compare the two sequences
of credits delivered directly from 16 to 7. Let L(k) count the initial
run of unequal replies. We [reserved 29 additional settings](BIDS.md)
on each short source to complete k = 0 through 38. All 58 new forecasts
passed, covering 11,164 paired direct replies through settlement.
We had inspected the target books to derive the inversion.

Let K(i) be the least k with L(k) > i. Number the first 86 receipts
from 16 at 33 starting at j = 0. Each begins an intake. Compute
the change in credit since j = 0 at the first receipt or the close
of each intake, using the same convention at both ends.

    first(j) = 3j + K(1) − K(j+1)
    close(j) = 3j + K(2) − K(j+2)

The [reader](bids.py) computes both lists from 7's direct marks and
the settings alone. Then it checks every value against 33's book on
the 48-unit release, on Early and Late for each source.

**Why it works.** K(i) buys i complete triples at 33 after its opening
payments on Early. The [shortage test](README.md#predict-the-duration-of-the-difference-in-direct-replies)
checks that the incoming stream persists through this purchase.
Each triple costs three and at most three receipts precede it.
So the accumulated shortfall never decreases. Subtracting two
shortfalls recovers the difference between purchases and receipts.
The first selected intake follows one triple. At each close the
next triple's incoming funds are already counted. Late changes the
issue order while preserving the relative counts.

K(1) and K(2) are 2. K(86) and K(87) are 38. Both readings give
**255 − 36 = 219** gaps overall. The 36 is the drop in local stock
while 33 pays 255 units. No grant enters between those closes.
At j = 30 the two readings differ, with 75 gaps at the first receipt
and 74 at the close. The inversion at the closes extends the original
forecast, which specified the first receipt.

## An independent check by 16

Immediately after a closing receipt Uⱼ at 16, it pays 33.
At 33 the payment begins the intake closing at Vⱼ. The response
to 16 ends its next intake at Uⱼ₊₁. The matches give a chain of
87 closes at 16 and 86 at 33, with Uⱼ < Vⱼ < Uⱼ₊₁ throughout.
Consecutive U marks differ by three receipts.

Here are the endpoint checks on Early. Dots separate readers from
their operation numbers after the cut. Arrows are matched payments.

    16.7 < 16.8 → 33.7 < 33.9 < 33.12 → 16.13
    16.517 < 16.518 → 33.481 < 33.483 < 33.486 → 16.523

On Late subtract one from each number after a dot except for the
issues from 33, which occur earlier in their triples at 33.9 and
33.483. All six interval endpoints have receipt code 5.
Thus **219 gaps at 33 contain 252 at 16 and lie inside 258**.
A common rate within half a tick per date would need 220 > 251.
No timing inside an intake enters that contradiction.

## Which rates fit?

Use the selected closes. Give each reader an equally spaced receipt
scale with arbitrary origin. Write r for the duration per receipt at
33 divided by that at 16. Allow each close to miss its nominal place
by at most e of **its own** ticks. At e = 1/2 the exact range is

    176/153 < r < 217/185     (about 1.150 to 1.173).

In 16's units the nominal dates are 3j and b + r mⱼ, with mⱼ = close(j).
Put zⱼ = 3j − r mⱼ. The offset b must satisfy

    zⱼ − (1+r)e < b < zⱼ + 3 + (1+r)e    for every j.

These inequalities suffice. Every earlier window must start before
every later window ends. Within each book the centres increase,
so only adjacent cross-book comparisons can bind. For a finite chain
choose the dates at the running maximum of the lower endpoints with
sufficiently small strict increments. The remaining operations fit
between the marks in any compatible order. Flight times are free.

For each i < j let n = 3(j−i) and s = mⱼ−mᵢ. Intersecting the
intervals for b requires

    (n−3−2e)/(s+2e) < r < (n+3+2e)/(s−2e)

with the upper bound used only for s > 2e. The replay checks all
3,655 pairs. At half a tick the binding pairs are (0,60) and (14,85).
At the least error in the limit they are (0,30) and (30,85).

    (87−2e)/(74+2e) = (168+2e)/(145−2e)

They meet at **e = 61/316** and **r = 85/73**. Strict order requires
slightly more error. The limiting ratio is exactly the 255 payments
per 219 receipts measured at 33. This equality concerns this choice
of marks and the smallest maximum error. The first receipt of each
intake gives a different limiting ratio of 246/211 at e = 153/914.
Both choices exclude a common rate.

## Does each code have a fixed phase?

Suppose each fully occupied turn at 16 costs one period. The 85 gaps
between the first receipts at 33 fit inside 86 such turns at 16.
Every gap includes the three issues in order 201 on Early and 120
on Late. Relative to receipt code 3, at least one of those orders
needs two or more periods per gap if 33 assigns the same phase to
each code across copies. Even allowing silent turns at 33, its period
on that arm must be less than 43/85 of 16's.

Early alone also tests equal periods. At 33.7 and 33.641 the words
are 3452013 and 3450123. The first lies inside 16.7 to 16.19,
the second inside 16.682 to 16.694. Each enclosing span is two
occupied turns. With equal periods each inner word must fit in
one turn between appearances of code 3. Their issue orders disagree.
A phase depending on local history or issue position remains possible.

This comparison calibrates relative rates on a measured window.
The [two possible flight times](README.md#how-much-time-did-that-tick-take)
still fit the operation orders. To obtain a gravitational reading we
need a link to source energy and independent ranging on these records.

Run `python3 -IBS bids.py` for the [new measurements](bids.json.gz)
and previous settings. It replays 3,938,848 working deliveries on the
new copies. Run `python3 -IB sweep.py --bids` in the native environment
to regenerate them in both sender orders. [First series](README.md#replay)

[Impose the two comparisons together](JOINT.md) and both earlier
flight times fail under the half-tick and steady-reply assumptions.
