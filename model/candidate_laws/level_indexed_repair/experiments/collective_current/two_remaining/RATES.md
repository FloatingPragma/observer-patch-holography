# Can the two receipt clocks keep a constant rate against each other?

**Three reports exclude it.** Observer A at 123592 and observer B at 123599 each count incoming payments. In each of 36 preparations of [level-indexed repair v0.1](../../../SPEC.md), no choice of origin and positive constant rate for each count can respect the reported order. The conclusion needs no bound on travel time or on delays at a station.

This is a test of the two raw receipt counts. A varying relative rate, a different local instrument and a conversion based on the received traffic all remain possible. No proper time, gravitational cause or final law follows.

[Original comparison](PREFIX.md) · [Native replay](prefix_run.py) · [24 openings](stamps.json.gz) · [12 controls](stamps_controls.json.gz) · [Calculation](rates.py) · [Tests](../../../test_reader_exchange.py)

[Predicting the other reader's clock](PAIR_TIME.md) uses the credit reports themselves. [Including all three neighbours](NEARBY.md) tests whether that choice of clock transfers to other readers.

## 2a · What the readers compare

Use the [paired reader preparation](EXCHANGE.md) on seed 86068. Each reader advances its own credit by one on receipt. Every payment carries the greatest credit of each reader that the payer has learned. The [service rule](../../../service.c) takes the larger mark at delivery. Induction on the payments gives the following implication. If A has learned mark \(j>0\) of B by receipt \(i\), then B's receipt \(j\) precedes A's receipt \(i\) along a chain of local entries and payments. A zero mark gives no common origin.

The [prefix replay](prefix_run.py) saves these marks during a window on Level 202 and runs the two finite interiors to settlement. The two traversals agree. The window lies inside the [certified contact region](joint_sphere.py). No service number enters the comparison. The first 12 settings run at both reader priorities. Twelve additional controls use the original priority. The selection of three reports was retrospective.

| Receipt | Learned from the other reader | Consequence in every opening |
| --- | ---: | --- |
| A number 3 | 3 | \(B_3<A_3\) |
| B number 63 | 56 | \(A_{56}<B_{63}\) |
| A number 90 | 102 in 22 openings and 103 in 14 | \(B_{102}<A_{90}\) |

## 2b · The rate obstruction

Try assigning \(B_j=j\) and \(A_i=s+ri\) with \(r>0\). This only chooses units and an origin for the proposed comparison. Subtract the first report from the second and the second from the third. The same \(r\) must satisfy

\[
 53r<60,\qquad 34r>39 .
\]

But \(60/53<39/34\). Even allowing equality at delivery would fail. Each opening fails individually, including if its conversion is selected after reading all the marks. There is no assumption of a common rate across preparations.

Allow either count to depart from its proposed straight line by at most \(E_A,E_B\) respectively, measured in nominal B periods. Write \(E=E_A+E_B\). Each report can relax by at most \(E\). Thus \(53r<60+2E\) and \(34r>39-2E\), requiring \(E>9/58\). The error here is an accumulated displacement of a reading from the line. It is not a fractional error per payment.

### How strong is the exclusion using all 90 receipts?

For A receipt \(i\), let \(L_i\) be its B mark and \(H_i\) the first B receipt reporting at least \(i\). Omit the lower inequality when \(L_i=0\). Every upper witness exists in the saved window. Compatibility requires

\[
 L_i-E<s+ri<H_i+E.
\]

For each positive gap \(p\) form \(l_p=\max_i (L_{i+p}-H_i)\). For \(q>0\) form \(u_q=\min_i (H_{i+q}-L_i)\). Use only pairs with a positive lower witness. Then \(pr>l_p-2E\) and \(qr<u_q+2E\). Eliminating the rate gives

\[
 E>\max_{p,q}\frac{q l_p-p u_q}{2(p+q)} .
\]

The [checker](rates.py) finds a maximizing pair and verifies a positive rate and a phase satisfying every closed inequality at that limit. This proves sharpness for the two sequences of marks. To see sufficiency with any larger allowance, leave B exact and clip the limiting line to each closed bracket. The result is nondecreasing because both bracket ends are nondecreasing. Mix in an arbitrarily small proportion of a strictly increasing sequence inside the open brackets. Such a sequence exists by choosing in order, always above the previous choice and below the current upper bound. This gives strict order and fits inside the larger allowance assigned to A. This construction places no bounds on travel or handling, and says nothing about a prescribed split of the error between the readers.

Across the 36 openings the limits range from \(41/170\) to \(81/34\) B periods. On the original pair of openings with matching [payment prefixes](PREFIX.md), the limits are \(24/11\) and \(40/19\). For the first opening alone the three A receipts 1, 33 and 89 suffice. The lower reports at 1 and 89 are 3 and 103. The upper witness at 33 is B receipt 35. Hence \(32r<32+2E\) and \(56r>68-2E\). At the closed limit \(r=25/22\) and \(s=-7/22\) satisfy all 90 brackets.

## How much must the receipt intervals vary?

**In 24 openings at least one reader needs a longest interval more than twice its shortest.** Consider any common assignment of dates to A's first 90 receipts and B's recorded receipts that respects their local order and these reports. A period here is the positive difference between two consecutive dates on one reader. It includes no interval from a shared opening. Let \(K_A\) and \(K_B\) each be that reader's longest period divided by its shortest.

For the first opening, \(A_{88}<B_{100}<B_{103}<A_{89}\). One A period contains three B periods. Also \(B_3<A_1<A_3<B_4\). One B period contains two A periods. Multiplying gives \(K_A K_B>6\). The dates can use any increasing scale. This obstruction survives changing the scale for both readers together.

### Exact limit for these reports

For the brackets above take
\[
 \ell=\max_{i<k,\ L_k>0}\frac{L_k-H_i}{k-i},
 \qquad u=\min_{i<k,\ L_i>0}\frac{H_k-L_i}{k-i}.
\]
All 36 openings have \(\ell>u>0\). Write \(m_A,M_A\) for the shortest and longest A periods, likewise for B. Comparing nested intervals gives \(M_A/m_B>\ell\) and \(m_A/M_B<u\). Thus
\[
 K_A K_B>\ell/u,\qquad \max(K_A,K_B)>\sqrt{\ell/u}.
\]

Both limits are sharp for these comparisons. Give B unit periods. Choose \(0<a<u\) and \(b>\ell\). Put
\[
 t_i=\max_{h:\ L_h>0}\{L_h+\min(a(i-h),b(i-h))\}.
\]
Every function in the maximum advances by between \(a\) and \(b\) per step, so the maximum does too. The term at \(h=i\) ensures \(t_i\ge L_i\) for each positive lower mark. Every term is strictly below \(H_i\). For \(h<i\) this follows from \(a<u\), for \(h>i\) from \(b>\ell\), and at equality from \(L_i<H_i\). Shift all A dates up by half the smallest remaining upper slack. This fits every strict comparison. The product approaches its limit as \(a\) approaches \(u\) and \(b\) approaches \(\ell\).

To share the variation, change **all** dates by the same continuous increasing function. On each A interval of length \(d\) choose slope \(1/\sqrt d\). Extend beyond the end intervals with their respective slopes. A periods become \(\sqrt d\). Every B period lies between \(1/\sqrt b\) and \(1/\sqrt a\), even across a change of slope. Both ratios are now at most \(\sqrt{b/a}\), proving the second limit.

| Infimum of the product | 1961/1920 | 53/51 | 689/660 | 4 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Openings | 4 | 3 | 5 | 16 | 8 |

The [calculation](rates.py) uses rational arithmetic. The [test](../../../test_reader_exchange.py) constructs strict dates near the limit and checks the raw reports in both directions. These dates fit the marks alone. Other restrictions on handling or motion may further constrain them. The result limits a common dating of receipt counts. It establishes neither a rate of proper time nor its gravitational variation.

## Does the choice of tick explain the effect?

**Much of it.** A receiver can book three payments in a single intake. In the first example \(A_1,A_2,A_3\) belong to one intake. Giving them separate positive periods makes the booking order matter. The [law](../../../SPEC.md) supplies no physical duration between them.

Reverse the local priority in the twelve paired settings. At both readers the intake sizes and outgoing doors agree. The product limits for single receipts change from 4 or 6 to less than 1.05. Now count each nonempty intake once. In these preparations each intake funds at least one issue, so a run of receipts identifies an intake. Each positive foreign mark points to the end of an intake at its owner. Take the last mark of each run and the first remote intake reporting that run. This gives the same brackets in intake units for both priorities. Omit a missing upper witness at the end of the record. There is still no reading for a visit with no receipt.

For intake counts a constant conversion exists exactly when \(\ell<u\) on these panels. In that case choose any rate strictly between them and use it for **both** slopes in the construction above. All 36 first windows end at an intake boundary at A's receipt 90. Keep B's reports throughout.

| Windows excluding every constant rate | A through receipt 90 | Both entire retained books |
| --- | ---: | ---: |
| Twelve paired settings, ordinary priority | 0 | 4 |
| Same settings, reversed priority | 0 | 4 |
| Twelve further controls | 2 | 11 |

One assignment \(B_j=j,\ A_i=73/152+77i/76\) works on all 24 short paired windows. This is a retrospective fit. In controls \((2,1)\) and \((2,2)\) the upper rate bound is \(28/27\) and the lower bounds are \(12/11\) and \(4/3\), respectively. The [check](../../../test_reader_exchange.py) tests the proposed dates against the original reports even within intakes. Counting intakes removes a dependence on booking order here. A fixed rate still fails in 19 longer windows, counting the two priorities separately. The remaining 17 allow such a rate. These counts do not measure silent intervals.

### Why checking longer blocks separately can mislead

Count B receipts before A's receipts 9, 36, 63 and 90 in an ordering consistent with the two sets of marks. The first opening allows respectively 9, 40, 71 to 72 and 103 to 105. The three successive blocks of 27 A receipts separately allow 31, 31 to 32 and 31 to 34 B receipts. All three ranges contain 31. Yet their sum is at least \(103-9=94\), while \(3\cdot31=93\). The shared cuts matter.

For a cut at \(i\), the possible counts are \(L_i\) through \(H_i-1\), including zero if no B receipt is known. Carry the last count and the shortest and longest block so far. Extend with every nondecreasing count at the next cut. This enumerates the possible spreads exactly for those marks. Each such assignment extends to the intervening cuts by monotonicity of the bounds. Merging the two ordered lists at those counts respects all reported comparisons.

| Block length in A receipts, from 9 to 90 | Smallest possible longest minus shortest block in B receipts | Openings at each value |
| ---: | --- | --- |
| 9 | 1, 3, 4, 5 | 12, 3, 16, 5 |
| 27 | 0, 1, 2 | 24, 9, 3 |

Equal longer blocks are compatible with 24 openings. All 12 reversed cases admit both equality and a spread of 11. Agreement to one tick is therefore unestablished. Choosing an ordering compatible with the marks is a calculation on those records. Neither reader has observed a remote clock between messages.

Run `python -IBS rates.py` here. For fresh records use the two reader replays described in [the exchange](EXCHANGE.md#replay).
