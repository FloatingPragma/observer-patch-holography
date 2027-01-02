# Can a payment count serve as a clock?

**1, 2a and 2b · Level-indexed repair v0.1 · bounded Level 202, opening 1486 · OW-27 calibration.**
Two sponsors buy exactly the same amounts in three arrangements.
In one arrangement the relative pace of their receipts rises, falls and rises again.
Reversing which relay receives the first block reverses the pattern.
One common period for outgoing work still fits the signed order in all 96 trials.

This separates two proposed clocks. Either could depend on how the experiment is funded.
There is a flat, stationary explanation of the order with waiting.
The records alone give no proper period, acceleration or particle mass.
The final law remains open.

The comparison also puts a restriction on a proposed physical detector.
If 19 has an independent upper bound $P$ on its intervals, two disjoint runs at 8 give
$\bar E_8 P/\hbar\ge4\pi/3$ under the [motion and detector hypotheses](ENERGY.md).
There is a [separate bound on durations at seven sites](DURATION.md)
that requires no clock at those sites.

On the separate [six-purchase archive](CHAINS.md), a causal chain test removes
the need for a static comparison if both observers maximize proper time.

## 1 · Preparation and replay

Use the [two-sponsor preparation](../../../reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/three_probes.py)
on the [eight sites](../../../reply_area/three/echo/ring/pitch/transfer/list/click/arms/plan.py).
The six interior sites form the two routes
$8,21,38,23$ and $8,3,10,23$ between the sponsors 19 and 40.
Site 42 denotes exits from the apparatus.
Each trial starts from the prepared settlement. Buy 600 units each at 19 and 40,
with 19 first. Each makes 200 triples. These are bounded follow-up books
through the prescribed stop. No claim concerns a cleared final sphere.

Vary both intake priorities, shift $s=1,2,3,4$, initial extra unit at 10 or 3
($a=0,1$), and split switch $c=0,1$. Use the base purchase of
$1,1,1,1,1+d,1-d$ in order $8,21,38,23,10,3$, with $d=(2a-1)c$.
The local receipt thresholds are $30+3s$, doubled at 8 and 23.
For $j=0,\ldots,59$ add one unit at threshold $80+6s+3j$ at the designated site.
The controller checks after intake so a count can pass a threshold.
These settings are inputs. No service turn supplies a duration.

| Assignment | Extra units at 8 and 23 | Trials |
|---|---|---:|
| Alternating | 8 for even j, 23 for odd j | 32 |
| 8 first | 8 for the first and last 15, 23 for the middle 30 | 32 |
| 23 first | 23 for the first and last 15, 8 for the middle 30 | 32 |

The [reader](read.py) checks [the archive](swing.json.gz) against SHA-256
`a480660073ceabd0d23242b1028c27a3ad6d7d37e651d3aaa7a80f1954203dbd`
of its decompressed bytes. Each row gives the priority, shift, a, c, base probe
parameter 2, assignment (0 means alternating), grant log and eight hexadecimal books.
Acquisition used commit `7a1788ce623b17459c8c5038a27c73d2367206e8`.
A fresh replay at `17996cd6cabc0f9ad6c2855f5d626deb6c6050b4` reproduced every
retained entry and grant position, with both traversal orders in each trial.

From this directory run `python -IBS read.py`. In the native law environment
use `python -IB read.py --native` to repeat the purchases as well.
The first command needs only the Python standard library and the site's code table.
The second compares the log and books before reading them. The 96 settings
are the entire finite menu, not a random sample.

## 2a · What 19 and 40 can compare

Decode outgoing doors and incoming slots with the declared intake priority.
Preserve the order in each book. Match the nth payment on each directed link
to its nth receipt. The reader checks all matches and acyclicity.
For any entry at 40, find the latest receipt at 19 that precedes it and the
earliest there that follows it, by all directed paths. Call their indices a bracket.
This uses the pooled books. It does not require prompt registration or let 40
read an undelivered entry at 19.

At 40 select zero-based receipts $14,44,74,104$ plus $2s$ each.
Subtract $2s$ from both endpoints at 19 for display.
Here $a_i,b_i$ are the lower and upper endpoints in column i, starting at zero.
After six pilot releases the predictions for this new menu were
$b_0\le16,a_1\ge46,b_2\le72,a_3\ge101$ for 8 first and
$a_0\ge10,b_1\le41,a_2\ge76,b_3\le107$ for 23 first.
For alternating grants the prediction was that $j-1$ lies strictly inside each
bracket for displayed index j. Equal periods of the sponsors' working issues
were also predicted to fit in all three arrangements.
All predictions hold. The tighter numbers and subsequent tests came from the replay.

| Assignment | 14 | 44 | 74 | 104 |
|---|---|---|---|---|
| Alternating | 11–15 | 42–47 | 72–77 | 102–106 |
| 8 first | 11–15 | 47–50 or 47–51 | 67–71 | 102–106 |
| 23 first | 11–15 | 36–39 or 36–40 | 76–81 or 77–82 | 102–106 |

In the last row $a_2-b_1=37$ **in each book**.
For the alternating trials assigning receipt i at 19 date i and receipt j at 40
date $j-1$ extends strictly to every signed entry.

### Control by accounting

19 receives 115 payments and 40 receives 116 every time.
For target 19 put weights $18,7,3,2,3,7$ on $8,21,38,23,10,3$.
For target 40 use $2,3,7,18,7,3$.
Give the target weight 40 and the other sponsor and exits zero.
Each interior weight h is the average over the three doors.

Start with the weight of the destination of every sponsor payment plus the
weight of every grant to the six sites. Add $h(v)-h(u)$ for each interior issue
$u\to v$. Full turns cancel, leaving only partial turns. Subtract the sum over
interior sites of h times receipts plus grants less issues at that site.
Cancellation on matched links leaves exactly 40 times target receipts.
The last correction at 19 is 12 or 16 and at 40 it is 24 or 28.
Thus $18/40$ and $2/40$ are the weights of grants at the near and far relays.
A single grant need not change an integer reading by either amount.
The grant log enters this control only.

## 2b · Which clocks can agree?

A working issue means the payment to 8 or 23 at the end of each sponsor triple.
With equal periods of one, the full open interval for phase 40 minus phase 19
is $(-2,3)$ in every book. Indeed, each two-sided bracket gives
$a_j-j<\mathrm{phase}<b_j-j$, with only the available inequality at either end.
Intersect all of them. These constraints suffice because the only fixed dates
are on the two ordered lists. Propagate earliest dates on the remaining finite
order, subdividing each positive gap to leave room for every entry.

The half-period shift already follows the alternating service of the two funded
sponsors. The reader constructs strictly increasing dates for that choice.
Put the eight sites at rest in a flat region smaller than the minimum positive
transfer interval, and allow processing or registration to take the remaining time.
This realizes the observed order without acceleration. Many other dates work.

For a second comparison mark the first issue after an intake, the first issue
in the book, and another issue whenever three have been made since the last
mark without a new intake. Call these **burst starts**.
There are 200, 200, 199 and 200 at 19, 8, 23 and 40 respectively.
Period one and phases $0,1/4,1/4,0$ extend jointly to every signed order.
At each of 21, 38, 10 and 3 even a separate period and origin fail against 19.
For two starts $i<j$ with brackets in 19 starts, the period must be between
$(a_j-b_i)/(j-i)$ and $(b_j-a_i)/(j-i)$. The largest lower limit exceeds
the smallest upper limit in each case. This excludes affine dating in a
common order coordinate. Relative motion or variable clock rates remain open.

### What equal receipt periods would cost

Consider the [plane comparison](../../../../../openRSI/clock/returns/IMPULSE.md)
$ds^2=F(u)^{-2}(-du\,dv+dX^2)$ with $F>0$ smooth and causal signals.
Put $J'=1/F^2$. Both worldlines are timelike and future directed.
Match equal J, writing the corresponding reading on 19 as a function of 40's.
The brackets bound this increasing function even for signals travelling along
a null coordinate and with arbitrary nonnegative delays.

Suppose **each** sponsor's receipt intervals are equal in its proper time.
The two periods need not coincide. In 19 units the three increments over
equal spans of 30 receipts at 40 are at least 32, at most 24, at least 31
for 8 first. For 23 first the middle increment is at least 37 and the outer
two total at most $106-11-37=58$, with individual upper bounds 29 and 30.
Neither pattern admits a convex or concave conversion.

In particular two free observers have constant $dJ/ds$ on each worldline.
Two supported observers at fixed spatial coordinates have the same $dJ/ds=1/F$
at equal u. If F is nondecreasing the mixed pair has monotone rate ratio.
These joint hypotheses with the receipt clocks all fail in the two block orders.

More generally $K=\partial_v$ is null Killing and $dJ/ds=-2g(K,U)$ for
unit tangent U. Differentiating and projecting K into the rest space gives
$|d\log(dJ/ds)/ds|\le |a|$, where a is proper acceleration.
Apply the mean value theorem in each of the three spans. The total variation
of the log rate ratio dominates the two successive log changes of these secants.
It is bounded above by the sum of the two integrated acceleration magnitudes
on the matched intervals. Thus that sum must reach at least
$\log(32\cdot31/24^2)=\log(31/18)$ or $\log(37^2/29^2)$ respectively.
The latter uses the product bound for two positive numbers of sum at most 58.
For variable periods of maximum to minimum ratios $K_{19},K_{40}$ over all
involved gaps, subtract $2\log(K_{19}K_{40})$ from each log bound, flooring at zero.
Each adjacent slope ratio can lose at most a factor $K_{19}K_{40}$.

This is a test of a clock assumption. Choosing receipt periods does not
measure an acceleration. An independent comparison must separate the effect
of funding and service from a clock carried by each observer.
