# How much waiting can explain all the returns?

**2b · Both probes and all controls.** One constant flight plus variable
recording waits can account for all 360,986 working transfers. The marks
and dispatches put an exact lower bound on how variable the waits must
be **in units of the price assigned to one issue** in this family.
The same records allow arbitrarily different flight durations.

## Which clock is under test?

Each reader dates its own entries after release by

    T = o + L G + t r + k,     L = (p−t)/2.

Here o is one offset for that reader across all releases, r its own
receipt count, and k its issue count since its last receipt, zero on
a receipt. The unit is one more issue within the same visit. G counts
opportunities reconstructed by [following the signed payments](ledger.py)
under ordinary alternating service. Each matched issue and receipt
advances G by one. The opening fixes the issuing lane. G is a shared
ordinal of half services reconstructed from the books. By itself it
gives every transfer the same increment and can tie local entries.
Pricing those entries separately produces the bound below. Only
the observers’ own readings are measured. Extending these dates
over a larger collar checks compatibility of the construction.

For a transfer u to v let δ be v’s credit at recording minus
u’s receipt count at issue. Try one positive common flight d and a
nonnegative wait w before recording, allowed to vary per payment.

    d + w = o_v − o_u + L + t δ − k.

This is a test of explanations for the two readers’ books. No free
parameter changes a book or which issue reached which reader.

## A direct test that fails

The [eight matched releases](PRICES.md) allow p = 8 and t = 1/3.
That price fails elsewhere, even allowing new offsets on each release.
For example, leave the deposits untouched after NNNN at (0,0), first
mount, ordinary priority. Use X = 32670744 and Y = 32670723.

| Payment | k | δ |
|---|---:|---:|
| X to Y | 6 | 3 |
| Y to X | 2 | −2 |

Adding cancels the origins. The two positive delays must sum to
2L + t − 8 = p − 8. So **p must exceed eight** at any t. In 346
releases a reciprocal pair has this same rank sum and δ sum. These
pairs are inequalities on opposite payments. They need not be the
outward and return legs of a single echo.

## A sharp bound when offsets transfer

For 0 < t ≤ 1/3, a positive common flight is possible exactly when
L > 4. The largest is L−4. The smallest possible upper bound on the
waits, allowing d to be chosen, is

    max(5, 4+4t) issue units.

These two optima can be attained together. Three comparisons suffice
for necessity. Keep the deposits, first mount and ordinary priority.

* At (0,2) with NNNN, X to Y has (k,δ) = (6,2). At (0,0) with NNNN,
  Y to X has (2,−2). Thus 2d ≤ 2L−8.
* The same X to Y also has (1,2) at (2,1) with PNNW. These two waits
  on one directed contact differ by five issue units for every allowed L and t.
* At (0,0) with PNNW, X to 32670751 has (5,2) when X gets the pulse
  and (1,6) when 32670748 gets it. The difference is 4+4t.

Even with separate offsets in each trial, the second mounting at
(2,2), NNNN, reversed priority, gives (5,2) and (1,2) on that last
contact in **one** release. Four issue units of variation remain.

For sufficiency, set d = L−4. For each payment require

    k − t δ − 4 ≤ o_v − o_u ≤ k − t δ − 4 + max(5,4+4t).

The [checker](waits.py) constructs offsets for all 105 addresses and
checks both inequalities on all 204 directed contacts in twelfths of
an issue. It also checks successive local dates. The constraints are
linear between t = 0, 1/4 and 1/3. Interpolating the offsets on each
interval proves feasibility throughout. At zero the limiting dates
can tie. Every positive t in the interval gives strict local order.
Increasing L and d together preserves all the waits.

## What if an issue count resets on each visit?

Only a reader with more than three spendable units can issue on two
visits with no receipt between. Such a reader must have sent three
on the first visit. Thus the within-visit rank is 1 + ((k−1) mod 3)
on issues. This alternative clock changes the duration across those
visits without changing any observer’s order. The two clocks agree on
the earlier [small opening](../intake_clock/README.md).

At p = 8 and t = 1/3 the reset clock fits every release with a common
flight of **1/2** and waits from zero to **4**. These are again sharp
with transferable offsets. Observer 32670726 pays Y with pairs (3,−1)
and (1,5), giving a spread of four. Its opposite payment with (2,−4)
bounds twice the flight by 2L−20/3 = 1. The checker constructs the
matching offsets.

The next distinguishing comparison is local. On the [matched X
book](PRICES.md) issues 9 and 10 have no receipt in between. For
the same p and t their gap is p−t+1 or p−t−2 in the two conventions.
An independent duration standard or a bound on recording waits could
test that difference. Counting these same issues again would select a
clock by convention. The present comparison establishes neither a
physical speed nor a gravitational delay.

## Could Y time the gap with a second reply?

Find X’s third and sixth issues since its last receipt. Both reach
the same reader by cyclic service. If Y had replied after the first
of these and before receiving the second, that payment would have
reached X before the sixth issue. It would split the burst. The two
requests therefore carry the same X credit and share their first
possible direct reply. Independent funding can split the burst but
cannot insert a reply into an unbroken one.

The [two-book reader](burst.py) finds this case once in each of the
1,584 releases, at X issues 9 and 12 or 6 and 9. All have the same
mark and the same first direct reply within the pair. Of 8,232 other
successive requests to Y with a new X credit, 5,446 have separate
replies. This distinguishes visits without fixing their duration.
