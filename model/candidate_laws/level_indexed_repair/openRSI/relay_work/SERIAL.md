# How long must observer 38 spend on intake?

**2b · OW-27 calibration · Bounded Level 202 · seed 1486.**
Suppose each observer can transmit one payment at a time and take in
one at a time. The two operations may run together. On the
[tight timing control](CYCLE.md#a-line-can-fail-even-without-mixed-intervals),
a static line then requires a specific overlap at observer 38.
At local entry 9 it issues a payment to collector 42. At entry 10
it books its sixth receipt. In every line fit, intake for that receipt
must already have begun when 38 makes the issue.

| Intervals held fixed at each observer | Intake duration $B$ at 38 | How long before entry 9 must intake for entry 10 begin? |
|---|---:|---:|
| Every local interval | $[7,14]$ | $[6,13]$ |
| Issue gaps and receipt gaps separately, with the same interleaving | $(3,18)$ | $(3,16)$ |

Each column gives the **exact range** in fine units. A local record
of arrival before booking could test either prediction. For example,
a lead of three units or less would exclude the line in both cases.
The two columns are linked by the gap at 38 between entries 9 and 10.

Use the [level-indexed repair v0.1](../../SPEC.md) preparation of
[SPANS](SPANS.md) with 40 first, 21 occupied and 38 empty. The
[archive](spans.json.gz) covers 168 settings and 72 distinct sets of
eight signed books. Each book gives local order and matching tickets.
The within-list intervals are supplied by [CYCLE](CYCLE.md), including
200,000 fine units per receipt gap at 38. Neither those durations nor
a serial device follow from payment order. The final law has not been found. The result tests a proposed
calibration and detector. It gives no physical dimension or gravity
measurement.

## What each list bounds

Use the [endpoint model](BOOKING.md). A transfer from $i$ to $j$
takes $a_i+\ell_{ij}+b_j$. Dispatch starts at the issue and lasts
$a_i$. Intake starts on arrival and lasts $b_j$, ending at the
receipt. Both are nonnegative and repeat at each home independently
of the other endpoint. The flight time $\ell_{ij}$ is the distance
on a static line at unit speed. Addressed signals may pass other
observers.

Require successive dispatches at a home to have disjoint interiors,
including payments to 42. Do the same for successive intakes. The
[check](serial.py) finds that every home on the circuit has two
issues one unit apart. All except 38 also have two receipts one unit
apart. For example, 23 and 10 have working issues at entries 7 and 8.
At 10 the close receipt pair is at entries 5 and 6. Its location
at 23 varies. Thus every circuit $a_i\le1$ and every circuit
$b_i\le1$ except $B=b_{38}$. This rules out the example in BOOKING
with dispatch and intake both taking 2.5 at 23 and 10. A different
line survives.

## Why both ends of each range are necessary

Follow the circuit in order $38,23,10,3,8,21,38$. Write $d_{ij}$
for the original half round trip, 40,010 on the first edge and 40,000
elsewhere. Let $2h_i$ be the shift of the receipt list relative to
the issue list. With every local interval fixed, $h_i=0$. With
separate lists the two opposite one-unit gaps in CYCLE give
$|h_i|<1/2$. From BOOKING,
$$
 t_i=a_i+b_i-2h_i,\qquad
 \ell_{ij}=d_{ij}-(t_i+t_j)/2.
$$
Off 38 the $t_i$ lie in $[0,2]$ or $(-1,3)$ respectively.

A line requires signs on the six lengths giving a sum of zero.
First determine the signs without assuming $B$ is small.

* The two edges at 38 differ by $10+(t_{21}-t_{23})/2$, strictly
  between 8 and 12. Their sum is greater than 8 and less than 80,012.
* The four remaining lengths lie strictly between 39,997 and 40,001.
  With two signs of each kind their signed sum has magnitude less
  than 6. Indeed the coefficients of the five $t_i$ sum to zero.
  Each end has coefficient of magnitude $1/2$, and among the three
  interior vertices there is at most one coefficient $+1$ and one
  $-1$. The positive coefficients sum to at most $3/2$ and the
  range of the five $t_i$ has width less than four. With unbalanced
  signs the magnitude exceeds 79,980, and with four equal signs it
  exceeds 159,980.

Thus the two edges at 38 must have the same sign. Take both positive.
Exactly one of the other four must be positive. Let $P$ be the
vertices other than 38 between two positive edges, and $N$ the
vertices between two negative edges. Then $|P|\le1$ and
$|N|=|P|+1$. Writing $u=B-2h_{38}$, closure gives
$$
 10=u+a_{38}+\sum_{i\in P}t_i-\sum_{i\in N}t_i.
$$
With all intervals fixed this gives $7\le u\le14$. With separate
lists it gives $4<u<17$. The issue at entry 9 precedes entry 10
by $1+2h_{38}$. Hence the lead of the signal is $u-1$, and
$B=u+2h_{38}$. These are the stated bounds.

## Lines attaining the ranges

With all intervals fixed take $0\le k\le1$, $p=0$ and $h_{38}=0$.
With separate lists take $0<k<1$, $p=1/2-k$ and **any**
$|h_{38}|<1/2$. Choose $u=7+7k-6p$. This covers $[7,14]$
in the first case and $(4,17)$ in the second. In the second case
the independent offset at 38 gives all $3<B<18$.

| Observer | $a$ | $b$ | $h$ |
|---|---:|---:|---:|
| 38 | $1-k$ | $u+2h_{38}$ | $h_{38}$ |
| 23 | $1-k$ | $1-k$ | $-p$ |
| 3 and 8 | $k$ | $k$ | $p$ |
| 10 and 21 | 0 | 0 | 0 |
| 40 and 19 | 1 | 1 | 0 |

Put $r=k-p$. Place the circuit in the following order of labels.

| Observer | 38 | 23 | 10 | 3 | 8 | 21 |
|---|---:|---:|---:|---:|---:|---:|
| Position | 0 | $40005-2r$ | $80004-r$ | 40004 | $4+2r$ | $-39996+3r$ |

Put 40 one unit to the left of 10 and 19 one unit to the right of 21.
The only coincidence occurs at $k=1/2$. There use $a=b=1/4$
at 3 and $a=b=3/4$ at 8 and move both left by $1/4$.
The distances then agree with the flight formula on all eight links,
with circuit signs $++---+$.

Translate the whole book at $i$ by $(b_i-a_i)/2$, its issues by a
further $-h_i$ and receipts by a further $+h_i$. Every issue and
receipt gap within its own list stays fixed. Adjacent unlike entries
keep their order since their original gap is at least one. The
resulting receipt date minus issue date on every matched ticket is
exactly $a_i+\ell_{ij}+b_j$. The separate service times fit their
respective gaps, including at both branches.

## Control with a separate transmitter for collector payments

Let payments to 42 use a separate transmitter with zero delay.
Observer 3 has at least 80,003 units between successive working
issues on these dates. Use $a_3=10$ and set every other circuit cost to zero,
including $B$. Keep the branch costs at one and all $h_i=0$.
Use the same whole-book translations. In the circuit order above
put the six observers at $0,40010,10,40005,80000,40000$.
Put 40 at 80,009 and 19 at 40,001. All local intervals survive.
The changed service assumption alone now permits zero intake at 38.

Run `python3 -IBS serial.py` in this folder. The checker uses
[the original dates](replies.py), tests all 64 sign choices and
checks 166,152 matched transfers on each of ten lines. The controls
include the closed endpoints, points near both open boundaries,
independent changes to the offset at 38, the coincidence correction
and the separate collector transmitter.
