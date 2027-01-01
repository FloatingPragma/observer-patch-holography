# Can 75 subtract the extra ticks?

**2b · q97.** At 75, start just after its 45th payment through
door 2 to 48. Stop on the first receipt with a mark of 16 at
least 247. This is the return via 48 in the [earlier comparison](../RETURN.md).
Five, six or seven receipts elapse. In all 144 original returns
and [48 further trials](../SIDE.md) exactly two of those receipts
come from 54. Each interval has three occupied receipt groups.
A group here is a run of receipts uninterrupted by a local issue.
Observer 75 can make both counts from its own journal.

## Two paths on the same record

In 64 of the 144 original trials, 75 also sends to 54 two issues
after its launch to 48. Each leg below uses the first issue to the
next observer after hearing the preceding one. The [reader](routes.py)
matches the directed ordinals. Both outward payments reach 16
in one intake and both responses reach 75 in one intake.

    75 → 48 → 29 → 16 → 29 → 48 → 75
    75 → 54 → 33 → 16 → 33 → 54 → 75

The answer via 54 comes one receipt after the answer via 48.
A retained maximum alone would not show which path carried the
mark. Both paths are verified using the issues at 16. Counting
occupied groups gives three for each path. Counting receipts
from 54 alone gives two and three.

Suppose the first path should take a common interval across
these trials. Price each of the six local operation types at
75 by a fixed number. Sum after the outgoing issue through the
return receipt. Across the 192 first paths, seven different
vectors of operation counts occur. Their differences have rank
five. The only surviving price is for receipts from 54, since
that count stays two. Requiring the second path to have the
same interval adds one receipt from 54 and removes issues to
104 and 54. The difference rank becomes six. Only a zero
price vector satisfies both conditions.

Even for one path the apparent two-count standard fails on
a subsequent contact. On the earlier k = 48 Early preparation
with s = m = z = 0, follow each first subsequent issue along
the first route. At 75 payment 45 reaches return 59 and payment
46 reaches return 61. Both spans contain five credits and
three occupied groups. The number from 54 falls from two to
one. The spans overlap. This later check establishes contact
order only. No additional returned payload is inferred.

Equal duration across these routes is a hypothesis. Three
occupied groups give a useful local comparison here, with
no claim about empty opportunities, duration per group or
a distance per contact. Run `python3 -IBS routes.py`.
