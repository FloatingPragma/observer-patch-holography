# Can three observers agree without assigning a time to each step?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202.**
Observers 4300, 5170 and 4720 each compare two intervals
on their own clock. Matching parts of the trips lets two
observers predict how the third comparison changes. This
requires stable durations for the matched parts. The
records establish the matches. They leave the timing open.
The final law remains open.

[Exact replay](turns.py) · [Clock alternatives and archive hashes](PRICES.md)
· [The original relay comparison](../../openRSI/thermal/shells/REPEAT_LEGS.md)

## A shared prediction

Use the single releases on opening 1477 after joint clearance.
Count new receipts locally from one. Each observer divides
the duration from receipt three to four by that from two
to three. Call the result $R_v(h)$ at observer v on release h.
A constant clock gain cancels even if it changes between
releases. Compare within each of the following sets,
selected after reading the archive.

| Releases | Payments from receipt two to three at 4300, 5170, 4720 |
|---|---|
| 3321, 3506, 3697 | 2, 4, 34 |
| 3142, 3323, 3508, 3699 | 2, 6, 30 |
| 4085, 4290 | 2, 4, 34 |

On each set each observer's own signed entries and incoming
packets in the archive are identical across releases, checked
in both priorities. Use the other payees' original entries
to compare the intervening chains. The three numerator
intervals overlap. Mark the latest of their starts and the
earliest of their ends in payment order. Between these
events is **one common stretch**. At each observer the
denominator trip and the two pieces of the numerator
outside that stretch are unchanged throughout the set.
The replay compares their ordered payees, including the
incoming payer at each start.

Suppose the three comparisons admit additive elapsed
readings in common comparison units on each release.
Within one set let each denominator have fixed duration
$D_v>0$ and let the two outside pieces together have
fixed duration $F_v$. The common stretch may take any
duration $X_h$. The comparison then gives

$$
R_v(h)=(F_v+X_h)/D_v.
$$

All three observers must order the releases alike,
including ties. Even the size of a change is constrained.
For two releases i and j with distinct ratios and a third
release k in the same set, observers u and v must find

$$
R_v(k)=R_v(i)+[R_v(j)-R_v(i)]
\frac{R_u(k)-R_u(i)}{R_u(j)-R_u(i)}.
$$

Thus time two releases at both observers and reserve the
third reading at v. For finite errors use the cross product
of differences. Reject if its two sides have disjoint
intervals. If the calibration difference includes zero,
avoid dividing by it. Matching the paths does not itself
exclude a change in their waiting times.

## Two clocks that the same comparisons can separate

A fixed duration for each directed contact predicts equal
ratios across **3321 and 3506** and across **4085 and
4290**. At each observer both intervals match contact by
contact in counts. Directional biases of any size cancel
in comparing the two releases.

Here is another local proposal. On each release a worker
remembers its first outgoing door. Between a receipt and
the next receipt down the chain, charge one plus k if
the payer, next payee and remembered neighbour are three
different stations. Charge one otherwise. Use $k>-1$.
This is a calculation on the combined originals. It takes
no elapsed reading from the scheduler.

A first issue never incurs the extra charge. Neither does
an immediate return to the payer. The rule is therefore
invisible on those steps of a fresh [echo](../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/PLAN.md).
A test of later processing is needed before carrying those
prices to repeated visits. Here we price only single chains.
We assume no extension to simultaneous issues.

All three repeated legs on each of the 43 releases keep
their respective equal durations. For each of the two
pairs above, take the first release minus the second.
There are two more charged turns in each numerator and
no change in each denominator. The predicted differences
in R are

| Observer | Difference for either pair |
|---|---|
| 4300 | $k$ |
| 5170 | $2k/(4+2k)$ |
| 4720 | $2k/(34+7k)$ |

One difference at 4300 thus predicts five other readings
of differences. No orientation of the three doors and
no common clock origin enter. A deterministic timer
using only the unchanged local books cannot detect any
of these differences. A comparison needs independent
timing or additional records.

At 4720 use the separate ratios r and s from the
[six comparisons](PRICES.md). Counting the turns gives

$$
r=\frac{142+42k}{74+16k},\qquad s=\frac{44+8k}{62+18k}.
$$

Now r increases and s decreases with k. Under the gap
charge in that test both move together. The curves meet
only at $r=71/37,\ s=22/31$. Hence a resolved shift on
one release gives opposite directions to test on the other.

A [four-reading calibration](CALIBRATION.md) permits
different charges for all five ways these three neighbours
can coincide. It gives a prediction at 4720 from ratios at
4300 without choosing k or a price per return.

## A separate bound on complete Level 4

Use the [two sizes at 4468](RING.md) and their monotone
response premise. Count the same turns on each variable
serial route. The loop has one. The long trees have 225
and 329, the short trees one and two. Keeping a fixed
switch delay h requires $|h+mk|<2$ for m equal to 224,
328, 0 and 1. The extreme pair gives **$|k|<1/82$**.
Choosing $h=-164k$ proves sufficiency. This bound applies
to the proposed scores on that apparatus. Applying it
to Level 202 would require an additional transfer premise.

A second cost can hide the effect. Each tree has one
more immediate return to the payer than charged turns.
The loops have no immediate return and one charged turn.
Adding u per immediate return replaces $mk+h$ by
$m(k+u)+h+2u$. The same experiment now bounds $k+u$.
For example $k=1/5$, $u=-1/5$ and $h=2/5$ give the
original answers at both sizes.

Run `python -IBS turns.py` here. The replay uses the
original [single releases](LOOPS.md), [packets](PRICES.md)
and [switch records](RING.md) with their separate hashes.
