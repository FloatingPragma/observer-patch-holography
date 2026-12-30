# Can the two jobs carry the entire sign away?

**The two jobs can leave. They cannot take every signed change with
them.** This holds for the [two catches at each fixed receiver](APERTURE.md)
under level-indexed repair v0.1. The final law remains open.

Here is a test with no bound on flight duration. Start at the original
two grants. Make no further grants and keep both jobs payable. At any
later comparison after the catch, if both jobs have left the region
below, at least one signed reading inside still differs from its cold
value.

| Launch | Region around D | Opening information used |
| --- | ---: | --- |
| Split | Three contacts | Only first doors used by the catch |
| Double | Four contacts | Includes prepared doors unused at the catch |
| Double | Six contacts | Only first doors used by the catch |

The radius counts working contacts. Outside the region allow arbitrary
opening doors, zero or one resident per register and any later traffic
consistent with the catch and the law. This even allows returns through
D. For the last row, the [integer check](residue.py) frees every
unused first door. The first two rows also have the short proof below.

This excludes an intact transfer of both jobs and **all** local changes
to a disjoint region. A moving excitation could leave a trail. Neither
a different meter nor a different preparation is excluded.

## 2a and 2b · What the receivers actually see

At each of 32676953, 32670721 and 32674381 both launches make the
next two jobs free on the measured copies. After D pays, the split
release puts one job each at Q and T. They go on to V and 32676955
on the first mounting. P, Q and T still have the same three changes
as immediately after D paid. On the double release D pays P and Q.
P's next payment fills a vacancy at 32676935 and only one job remains
available. Through clearance the observers find at least three changed
readings within two contacts of D in both experiments under both
priorities. The comparison uses [bilateral payments and separate
price measurements](aperture.json.gz).

The theorem concerns only comparisons with both jobs still available.
Clearance observations are separate. No scheduler interval is used
as a clock.

## 1 · Local proof

Assume both jobs are outside and all signed changes inside have
vanished. A payment to a vacancy or collector would have consumed
one job, since an ordinary payment cannot create a new excess unit.
Holdings inside are therefore back to their opening values. At each
inside station, total payments equal receipts plus the original grants.

Use the [calibrated ternary profile](../../particle_identification/charge/README.md).
A payment to a register of stock price q moves exactly q to it.
The next door advances cyclically. These facts give three counting
rules.

1. A priced station pays only zero-price neighbours. Its signed change
   is its own price times its number of receipts and grants combined.
   To clear it must therefore pay a multiple of three times, equally
   through all doors.
2. An unpriced station with two oppositely priced neighbours pays
   both equally. The counts agree modulo three and differ by at most
   one. At D all three neighbours have the same nonzero price. D must
   also pay all three equally.
3. At a station facing a collector a full turn is impossible. A priced
   station there must remain unused.

### The contacts that constrain the counts

Numbers below are the last four digits after 3267 on the first mounting.
The [opening](aperture.py) gives the other two by cyclic contact order.
P, Q and T have price −1. X, Y and G have price +1. All other named
stations below have price zero. The orders shown begin with the
prepared door. The split proof will leave K and the last four rows
free where their doors have yet to be used.

| Station | Registers paid in turn |
| --- | --- |
| D 6953 | P 6930, Q 6940, T 6958 |
| P 6930 | D, 6935, K 4341 |
| Q 6940 | D, V 4355, R 6943 |
| T 6958 | D, N 6955, 6957 |
| K 4341 | X 4364, P, 4342 |
| N 6955 | T, Y 6938, 6948 |
| V 4355 | C 4358, Q, X |
| R 6943 | Y, Q, B 6936 |
| B 6936 | O 6977, R, J 4353 |
| C 4358 | V, Z 4357, J |
| Z 4357 | C first |
| J 4353 | B, C, 4400 |
| O 6977 | B first |

G = 6932 faces a collector. It receives nothing. Its neighbours
6935 and 6957 must therefore also pay nothing to P and T respectively
by rule 2. Each can pay its third door at most once.

Let D pay each neighbour m times. It must pay at least once to release
the two jobs, so \(m\ge1\). P and T each receive from D and must each
make a full turn. They can make only one, because 6935 and 6957 can
accept at most one payment apiece. Let Q pay each door n times.
Counting receipts at D gives \(n=3m-2\).

Let K and N each send c payments to each of their two priced neighbours.
Counting at P and T gives \(c=3-m\). Let R pay Y and Q a times each
and V pay X and Q b times each. Counting at Q gives
\(a+b=3n-m=8m-6\). Let x and y count the full turns at X and Y.
Their receipts from K, N, V and R, plus at least one grant there, give

\[
  3(x+y)\ge 2c+a+b+1=6m+1 .
\]

In particular \(x+y>2m\). Since \(c\ge0\), only m = 1, 2 or 3
could work. If m = 3, K and N each pay at most once, already used
up by their receipts from P and T. Then \(x=y=0\). If m = 2,
\(c=1\). In the double experiment K and N each pay their neutral
door last, so each pays at most three times. Subtract the receipt
from P or T to get \(x+y\le4\). In the split experiment we can leave
K's opening free, giving \(x\le3\). N can still pay at most three
times, and already received from 6948 as well as T, giving \(y\le1\).
Both cases contradict the inequality.

### The last possibility

Now \(m=n=1\), \(c=2\) and \(a+b=2\). X and Y each make at least
one turn, since K and N have paid them. V receives from X and Q,
R from Y and Q. Each must pay at least twice and therefore use
a priced door. This forces \(a=b=1\).

**Split.** Y gets a grant and receives two from N and one from R,
so \(y\ge2\). R has received from B in the original catch and must
also receive from Q and at least twice from Y. But R starts with Y
and Q. With \(a=1\) it can pay at most three times.

**Double.** X gets two grants and receives two from K and one from V,
so \(x\ge2\). V starts by paying C and can pay at most four times
with \(b=1\). C must pay V back at least once. Counting that return,
the payment from Q and at least two from X exhausts all four issues
at V. C receives twice from V and pays V exactly once.

C therefore pays Z, which pays C first. These three receipts force C
to pay J as well, but it cannot pay a fourth time without paying V
again. J cannot pay C. J must pay B first and cannot receive from B,
since its second payment would go to C. B now has to pay O, which
returns to B. B must pay R and cannot accept a third receipt, since
its third payment would go to J. Yet R receives from B, Q and Y and
must pay B on its third issue. This is the contradiction.

### Independent check

`python -IBS residue.py` builds inequalities directly from the
working contacts. It equates the counts required by the three rules,
enforces local payment balance and lower bounds from the measured
catch, and leaves incoming counts from external workers unrestricted.
A used door order constrains a later door to have no more payments
than an earlier one. At a free opening any two counts can differ by
at most one.

Each count starts at zero with no upper bound. An inequality tightens
one end of a count's interval using the least possible contribution
from every other term. The checker branches only over bounded integer
intervals. A surviving unresolved case fails the exclusion. All 18
checks close. As a control it pins the actual counts, allows the
measured signed changes and retains the measured jobs. All 78 such
checks pass, including the double records checked at both radii.
