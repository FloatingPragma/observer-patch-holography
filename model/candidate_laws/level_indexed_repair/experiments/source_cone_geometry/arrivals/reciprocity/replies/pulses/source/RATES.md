# Can an extra grant change the rate of a clock?

**At 516 and 530 an extra grant can move the missing payment by 55 places while leaving the spacing at exactly 144.** Even before the periodic pattern begins, up to two extra grants anywhere on this path can put either counter at most one payment ahead of its original reading. This bound holds for every prefix with the same supplies. The two clocks here measure payments against other payments.

This is level-indexed repair v0.1. The final law remains open. [Source experiment](README.md) · [Reader](rates.py) · [Proof of the terminal period](../TERMINAL.md)

## 2a · What the two observers read

At 516, find the first 360 intakes containing a ticket from 519. At 530 use 397. At each intake record whether 541 also paid. Both references pay on every visit in the exposure. The receiver makes three issues after each intake. This supplies a separator visible in each book.

Use intakes 73 through 216 to predict intakes 217 through 360 in the same book, position by position. All **48,384** predictions hold at the two receivers over the 168 openings of the [two-unit comparison](PAIR_PLAN.md). Each window contains exactly one omission. This is a retrospective check of two disjoint windows. The periodic pattern makes the 144 comparisons within each window dependent.

Now compare preparations with the same directions, supplies and priority, with and without the extra units. In all 320 nonempty comparisons the omission moves by the predicted weight modulo 144. At every one of the 115,200 pairs of prefixes the count of payments from 541 is either equal or one higher. Each comparison realizes both differences. A reader who sees just one extra payment in the chosen interval could infer a higher rate. A reader who measures the next separation sees why the inference fails.

## 1 · A bound through every transient

Here is a test for a whole class of clocks. Take a finite region of working sites with the same cyclic doors, opening hands, service opportunities and outside inputs in two preparations. Keep one resident at each site. Give the second preparation an additional \(b_u\ge0\) spendable units at u. Write \(A_{uv}\) for the number of internal doors **from v to u**. Choose nonnegative integers \(z_u\) with

\[
       3z_u\ \ge\ b_u+\sum_v A_{uv}z_v .
\]

At any matched service prefix **each outgoing door of u has paid between zero and \(z_u\) additional times**. This includes doors facing out of the region. There is no assumption of periodicity.

To prove this, let D be the site's cumulative issues before a visit and F all its spendable funding to date, including initial stock above the resident. After the visit its cumulative issues are \(\min(D+3,F)\). Assume the previous issue differences are between zero and \(3z_u\) and each door obeys its bound. The funding difference at u is between zero and the right side above. The minimum preserves these bounds on the issue difference. Continuing the same cyclic list for at most \(3z_u\) additional entries advances any one door by at most \(z_u\). This proves the induction from zero. The visit index matches opportunities in the construction. The observers compare the actual reference tickets.

On a reciprocal finite region with an exit in each connected component, such integers always exist. For \(L=3I-A\), the quadratic form sums squared differences along internal edges and one square at the incident site per exit. Thus L is invertible. Solve \(Lx=b\). A negative minimum would have to spread unchanged to all neighbours and could never reach an exit, a contradiction. Hence x is nonnegative. Clearing denominators by a positive integer gives the required z. This existence argument can give a loose bound.

On the five-site path take every z equal to one. Each interior site can then accommodate one extra unit and each end can accommodate two. For two units at one interior site raise only its z to two. The inequalities still hold at both neighbours. Thus \(z_{541}=1\) throughout the menu. Subtract the prefix differences at the ends of **any** interval of N reference payments. The two measured rates on either terminal contact differ by at most \(1/N\), including during startup. The measured extremes make the one-count allowance sharp.

## 2b · What could distinguish a rate change?

The bound rules out a sustained difference in payments per reference ticket from this finite change alone under continued matched supply. A measured lead of two at either receiver would already violate a premise on this finite preparation. A changed supply, service pattern, door rule or instrument would require its own test.

Even a fixed rule that reads the last several yes-or-no responses of one terminal gives the same number of positive reports per full period once its entire window is periodic. Translating a periodic word permutes its cyclic windows. In contrast a coincidence detector comparing that terminal with another clock can change its count. A change in the relative phase suffices. Distinguish a displaced omission from a changing separation before using a clock to test a source.

The books establish a rate against the chosen references. A common change in physical duration per reference payment is invisible to this test. The [elapsed-time ambiguity](../../crossing/TIME.md) therefore remains relevant. No gravitational clock shift, physical time unit or particle mass follows from a shift in the count at 516 or 530.
