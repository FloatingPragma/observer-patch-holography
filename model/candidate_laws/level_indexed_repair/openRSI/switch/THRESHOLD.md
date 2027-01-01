# How much time can the 28 links take?

**2b · Full Level 4, stock four, seed 20270131.** On the
[ten intake books](../../experiments/particle_identification/echo_comparison/rounds/CALENDARS.md),
an additive dating that respects all orders exists **exactly when**
the allowed longest-to-shortest tick ratio on each book exceeds
the positive root $s$ of

$$
x^6+3x^5-11x^4-58x^3-124x^2-136x-64=0.
$$

Here $4.389141635660029 < s < 4.389141635660030$. Just eight
observers and 28 distinct reported arrows already force this
threshold. It is an infimum. Attaining it would identify the
dates at the two ends of **every one** of these strict arrows.

There is a separate measurable cost to approaching this limit.
Use the eight loops in the linked experiment. Sum the translated
durations of forward local gaps within each loop, calling the
sum $L_i$. Let $B_i$ be the unsigned sum of backward local gaps.
Then $B_i-L_i$ is the total elapsed time on the reported arrows
in that loop. A reported arrow can cover many payments.

For the positive weights $w_i$ in [the replay](threshold.py),
every dated reconstruction with spread at most F satisfies

$$
0 < \frac{\sum_i w_i(B_i-L_i)}{\sum_i w_i B_i}
   \le 1-\frac{s}{F}.
$$

The fraction uses only translated **local intervals**. It is
unchanged by any common rescaling or choice of clock origins.
At F = 4.39 the upper bound is below 0.000196. Conversely, an
independent lower bound of one percent on this fraction would
require F above 4.43347. No such latency or allowed spread is
assumed measured here.

## Proof

Let p collect the minimum tick durations of the eight observers
in order 194, 50, 0, 25, 7, 8, 32, 200. Let A and C count the
forward and backward ticks of each loop separately. Then
$Ap\le L < B\le F Cp$. The positive row vector w satisfies
$wA=s wC$. Consequently $wL\ge s wCp\ge (s/F)wB$, proving
the fraction bound and excluding $F\le s$. The replay reads the
arrows, verifies both null vectors and brackets the root using
integers. The coefficient list has exactly one change of sign.

For the upper bound the replay constructs a **weak** dating at s.
It uses the positive solution of $Ap=sCp$ and adds periods for
151 and 781 of 1.952358 and 3.473510 times the period of 25.
Write one date per intake close. Require each local increment
to lie between its period and s times that period. At each
increase of a reported mark require the reader's date to be at
least the author's. Repeated marks then follow by local order.
The replay checks 95,189 inequalities on 12,722 closes. It
calculates in integer polynomials reduced modulo the sextic.
Every nonzero sign used is certified throughout the displayed
root bracket.

The local forward steps and report arrows have a linear
extension, checked by deleting vertices with no remaining
predecessor. Add $\epsilon$ times the rank in that extension
to each weak date. Every arrow is strict, every local minimum is
preserved or increased, and each increment grows by at most
$12722\epsilon$. For any $F>s$ choose $\epsilon>0$ below
$(F-s)\min p/12722$, including all ten periods in this minimum.
The rank perturbation enforces the strict order. It supplies no
physical time.

## Which clock comparisons become fixed?

Normalize the eight minimum periods to sum to one. Along any
sequence of fits with $F\downarrow s$, every limit point satisfies
$(A-sC)p=0$. Indeed the limiting inequalities are all nonpositive
and their positive weighted sum vanishes. The kernel is
one-dimensional. A vector there with coordinate 194 zero also
has 200, 50 and 32 zero by rows 1, 2 and 8. Rows 4, 5 and 3
then make 25, 7 and 0 positive multiples of 8. Row 7 forces all
four to vanish. Thus all eight relative minimum periods converge
to the displayed positive solution in the replay.

Every forward tick in the loops tends to its minimum and every
backward tick to s times its minimum. All intervening report
durations tend to zero in these units. In particular, on 0’s
receipt counter the duration 3425–3428 divided by 3425–3426
tends to $1+2/s$, about 1.455670. Neither choosing the least
spread nor permitting negligible elapsed time for those 28
links follows from the receipts. An independent delay bound
would test both choices on the same records.

Run `python3 -IBS threshold.py`. The reader reuses the
[verified columns and loops](../../experiments/particle_identification/echo_comparison/rounds/calendars.py)
without a numerical solver.
