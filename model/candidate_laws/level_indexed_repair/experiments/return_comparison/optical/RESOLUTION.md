# How much delay can the receiver miss?

**At 32670726 the first payer changes with inlet priority at
all 25 matching settings.** Either adjacent setting gives
a stable first payer. From these orders one can bound the
ratio of two added delays without assigning a duration to a
receipt. The bound depends on which properties of the
instrument transfer between settings.

## 2a · What the receiver and relays measured

Start the [optical comparison](README.md) with one compensating
round trip on direct and none on return. Put the compensation
first before and then after the section of interest. In that
section, 32674310 can send one surplus through a growing tree.
Each branch starts with one resident. On receiving an extra
unit a relay can pay a child and get a unit back before its
next payment. Its outgoing doors visit the children in reverse
order of addition and finally pay the parent. Induction from
the leaves gives two directed payments per branch. No relay
needs a clock instruction. Match each payment on both books.

Call the number of branches m and the independent reference
setting n. On each launch, for both optical senses, science
arrives first at m = n−1 and reference first at m = n+1.
At m = n the order reverses with priority. Of 73 comparisons
per launch, only 26 enter the first bound below. Those are
the endpoint ties and the two strict readings at every odd n.
The remaining 47 agree with the forecast. Diverting the deposit
gives only the reference at all three tested settings.

## 2b · A bound without a supplied detector resolution

Let D_m and F_m be arrival coordinates for direct and return
respectively. They include launch and response delays. Each
must be independent of n. Define A = D_24 − D_0 and
B = F_24 − F_0. Require positive increments. Any fixed
origin per launch cancels.

For direct suppose a tie places D_m in an interval of width
w_D at reference n. Science first on both priorities places
it below the interval, reference first above. Allow arbitrary
locations of the intervals but the same width within a launch.
Use analogous intervals of width w_F for return. Require their
lower endpoints to move by the same amount U from n = 0 to 24.
This permits separate offsets and widths. The earlier reference
settings need no known durations.

At each odd n the pair D_{n−1}, D_{n+1} spans the whole
width. Summing the twelve differences cancels every interior
term. Repeating for return and applying the two endpoint ties
gives

$$
12 w_D ≤ A, \quad 12 w_F ≤ B, \quad
|A-U| ≤ w_D, \quad |B-U| ≤ w_F.
$$

Hence 12 |B−A| ≤ A+B and **11/13 ≤ B/A ≤ 13/11**.
If the two reference increments can differ by d, add 12d
to the right of the inequality. No threshold in seconds
has been supplied.

### Two refinements using the other comparisons

These are retrospective deductions. For each odd m keep
science fixed and compare guides m−1 and m+1. Their lower
endpoints must also span a width. Summing now gives
12 w_F ≤ U. Together with 12 w_D ≤ A this gives
B ≤ (13/12) U ≤ (13/12)² A. Exchanging the launches gives
**144/169 ≤ B/A ≤ 169/144**.

One more comparison suffices for **6/7 ≤ B/A ≤ 7/6**, even
with different detector widths. Let V be the change in lower
endpoint from guide 1 to guide 23. Suppose this too agrees
on the two launches. At the two extremes D_0 is below the
first interval and D_24 above the last. Thus A ≥ V + w_D.
At each even m from 2 through 22 the two neighbouring
reference settings straddle F_m, so V ≥ 11 w_F. Hence

$$
B-A ≤ w_D+w_F ≤ (10 w_D+A)/11 ≤ A/6.
$$

Exchange the launches again. If the two V readings differ
by at most e and the U readings by at most d, the upper
bound becomes B ≤ 7A/6 + d + e/11. One common width
also suffices for the exact bound without comparing V.

Both strengthened limits are sharp for these threshold
models. The [reader](resolution.py) constructs rational
examples. For positive δ set the direct lower endpoints
to 0, (i+1)/2 + iδ at i from 1 to 23, and U = 13 + 24δ.
Use width 1 and direct arrivals 1 and U at the ends. For
return use either the same intervals or uniformly spaced
lower endpoints iU/24 with width 13/12. Take the earliest
and latest allowed return arrivals at the two ends. All
interior arrivals are at their interval centres. Every
adjacent comparison is strict and the two ratios approach
7/6 and 169/144 respectively as δ tends to zero.

## 2b · A second bound that lets the detector width change

Leave seventeen branches in place. Seven terminal visits can
be switched independently. Here A and B refer to the increment
from those seventeen to all twenty-four. Use only the priority
which puts science first on a tie. For each of guides 17 and
23 suppose one threshold compares both launches. These two
thresholds can differ arbitrarily. Keep the arrivals for any
science setting independent of the reference. Write D(S) and
F(S) for those readings on a set S of switches, and L for all
seven.

For each i, guide 17 puts D(∅) before F({i}). Guide 23 puts
F(L∖{i}) before D(L). Thus

$$
\sum_i [F(L∖\{i\})-F(\{i\})] ≤ 7A.
$$

If the switch increments add, each occurs six times positively
and once negatively. The left side is 5B. Exchanging the
launches gives 5A ≤ 7B and **5/7 ≤ B/A ≤ 7/5**. More
generally a discrepancy of at most b from 5B gives
5B ≤ 7A+b. Use the corresponding direct discrepancy for
the other side. The two- and three-switch settings all gave
the predicted ties. Those tests check order and cannot by
themselves establish additive durations.

## A counterexample and the mass question

Let a ≥ 1 and choose b > a. Assign D_m = b^m and F_m = a b^m.
Place the tie interval at [b^n, a b^n] for both launches.
All observed orders on both tests follow, even for an
arbitrarily large ratio a. For a > 1 the width changes and
the switch delays depend on the other switches. This is a
counterexample to inferring the duration ratio from the
orders alone. It makes no claim to a second repair history.

The [elastic scattering formula](../../particle_identification/joint/pair_line/return_scan/speed/README.md)
illustrates the required sensitivity. Suppose independently
that the returned energy fraction is 1/3 and that the measured
increment ratio equals the ratio of times for the same free
distance. Then the first upper limit gives projectile squared
rest energy at most 6/175 of squared incident energy and
target rest energy at least 6/7 of incident energy. The
second bound gives 3/52 and 3/4 respectively. Either would
separate the competing projectile of rest energy E/4.
Here the registered bounds refer to different extensions.
These are conditional instrument requirements. The relays
turn the signal repeatedly. A free recoil, energy fraction,
identity of a common carrier and calibration of those turns
are missing. Assigning a conserved additive charge to stock
and hands [gives every unit the same price](../../particle_identification/charge/CLASSIFICATION.md).

The [two-grating experiment](../../particle_identification/energy/rest_pair/isotope/spatial/README.md)
gives a useful check on the distinction. Its
[installed generator](../../energy_closure/acquire.py) uses
spacing h = 1/16 and off-diagonal entry −1/(2h²). Thus
K = 1/h² and 1/(Kh²) is exactly one in the apparatus.
The two observers' interval 0.99989856 to 1.00011099
recovers that coefficient. The grating receives a prepared
radial packet. Neither X's returned payment nor its diverted
control is an input to that packet measurement. To transfer
the coefficient, first show that the freely released signal
itself produces the measured impulse response with the pump
held fixed. Check the absent return and replacement separately.

The two arms use prepared instruments on bounded Level 202
charts under level-indexed repair v0.1. The final law remains
open. For each launch and source sense the archive contains
161 priority comparisons, including two repetitions of full
tree settings. The reader checks equality on those repetitions.
The two collar widths are controls on the same measurement.

The first acquisition failed a byte comparison between widths.
We reran both and retained both charts. Thirteen stations gain
a neighbour at width 9. Seven use a different local slot for a
payment in these trials. For example, 32677083 receives from
32677076 in the first slot on width 8 and the second on width 9.
The new first slot is 32677066. Check both raw records using
their own slot orders, including any reversal at T. Require
the same funding, identical physical contacts in the same local
order through settlement and matching records at both ends.
No payment to or from an extra neighbour is allowed.

[Resolution plan](RESOLUTION_PLAN.md) · [Switch plan](SWITCH_PLAN.md) ·
[Chart](guides.txt) · [Books](extended.json.gz) · [Reader](resolution.py)
