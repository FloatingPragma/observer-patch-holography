# Which clock settings can a direct signal rule out?

**2a and 2b · Bounded Level 202.** The [proposed pointer](../../midpoint/README.md)
at B can miss a whole turn between readings. Seven payments can distinguish
some of those turns. B can do the test on **one preparation at a time**.
It needs no alignment of the starts of two trials.

## Does the direct route take longer than a detour?

Take mask 28, decreasing priority. Dates below label receipts. An arrow
starts from an issue after that receipt and before the next. Call the wait
at B from 21 until its first issue a, and from 27 until its third issue b.
The latter is the ninth payment to U, operation 54.

    A21 → Y21 → Z19 < Z21 ← B21 + a
                       Z21 → B22
    B27 + b → U25 < U26 → V25 < V26 → A27

Add the flight times on B→U→V→A and A→Y→Z to get F. These are two recorded
pieces of a possible route. The readings at A occur in the opposite
order to that required for one continuous relay. Let H be the direct B→Z
flight and R the sum of the two flights B→Z→B. Subtract the dates along
the two pieces, keeping all other waits positive. In any proposed common
units,

    a − b + (A27 − A21) − (B27 − B21) > F − H
    a + R < B22 − B21.

The first test needs just **H ≤ F** and the stated A span no longer than
B’s to force **a > b**. For example, H ≤ F follows if a prompt B→Z signal
takes the least possible time and the five legs are available in sequence
with stationary travel costs and no intervening service costs in the
comparison. Directional costs can differ. A queued delivery to Z could
violate the inequality. A physical light signal and a stationary travel
rule are both hypotheses here.

One fixed positive duration per outgoing door at B would make b longer.
The third issue’s block pays all three doors including the first block’s
Z door. This excludes that clock under the comparison above. The same
test holds on each of the [four openings](../README.md). Replace the
two starting credits 21 at A and B by c and the later ones by c+6.
At Y and Z replace 21 by z, at U and V use z+4 and z+5.

| Mask | c | z | Third issue at B, operation |
|---|---:|---:|---:|
| 19 | 3 | 4 | 18 |
| 22 | 6 | 7 | 24 |
| 25 | 12 | 12 | 36 |
| 28 | 21 | 21 | 54 |

## What would a measured lower limit buy?

Take equal gaps δ at B and the pointer’s specified sample positions.
In hundredths of δ, a can be 1, 49 or 97 and b can be 3, 51 or 99.
If **R ≥ 3% of δ**, the return before B’s next credit excludes 97 for a.
With a > b this leaves **a = 49% and b = 3%**. This uses a bound on the
two flights alone. Measuring the whole round trip would include Z’s wait.

For equal flight d on all internal payments, both inequalities tighten.
In units of δ, 4d < a − b and 2d < 1 − a. The following limits are sharp
for the four original 85-reader panels with uniform gaps at A, B and C,
their dates kept across trials, and twelve gaps taking 12δ at every reader.

| Wait b | Possible common d |
|---|---|
| 3% | 0 < d < 11.5% of δ |
| 51% | 0 < d < 1.5% of δ |
| 99% | None |

The [integer check](optical.py) tests all 8,436 internal payments, 116
issues at B and both registrations. For either alternative one rule at
B works across all four trials. Start each wait at one hundredth per
issue since the last receipt. If the block starts on door 1, add one
whole turn to each wait in the early account and two in the late one.
Otherwise add one turn only at rank three in the late account. Each
turn takes 48 hundredths. Equal issue phases have equal doors and waits.
The replay constructs dates allowing equality at each endpoint and
strict dates inside. Interpolating the dates and d with positive weight
on the strict assignment covers every interior value.

Run `python -IBS optical.py`. [Adding the other journals](EXTERIOR.md)
preserves the limits when outside flights are free. These are possible
assignments to the short records. Neither δ nor the flight fraction has
been physically calibrated. [Changing one receiver’s priority](RETURNS.md)
tests the additional assumption that travel ends at the ordered receipt.
