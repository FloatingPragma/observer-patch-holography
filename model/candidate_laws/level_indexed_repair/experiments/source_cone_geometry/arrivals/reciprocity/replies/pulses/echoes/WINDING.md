# Can a receipt have one common duration?

**Even a clock that varies its pace with every phase fails this test.** On a longer opening of level-indexed repair v0.1, the common scale would make the interval between two marks at 197 longer than 425 credits and shorter than 422. The test allows unknown travel and handling times, provided every recorded cause precedes its effect. It concerns a common dating of specified events. Proper clocks on different paths need not admit that dating. The final law remains open.

[First prediction](WINDING_PLAN.md) · [Test with unequal steps](PHASE_PLAN.md) · [What the original clocks read](README.md) · [Order and calibration](BOUNDS.md) · [A possible modular clock and its cost](MODULAR.md) · [What if the credits measure proper time?](GEOMETRY.md)

## 2a · What the two observers read

At 197 and 774 take the first issue of dispatch 120 as local mark zero. Learn the two words in the preceding 110 gaps as in the [shorter exposure](README.md). Each gap includes the receipts leading to its closing dispatch. The third payer pays once per gap. Count all receipts from mark zero, keeping the complete turns of the [supplied three-sector dial](../../../../../../../../../../paper/executable_observer_construction.tex) as well as its sector. Its reference and increment are given in the paper under “The clock of a register”.

| Reader | Input periods | Joint period in gaps | Receipts in any complete period | Sector change | First return of both phases and sector |
|---|---|---:|---:|---:|---:|
| 197 | 8, 21 | 168 | 433 | 1 | 504 |
| 774 | 3, 55 | 165 | 431 | 2 | 495 |

All four 560-gap forecasts and both 720-gap forecasts pass at both ends. Both priorities use the same starting hands within each seed. The two measured words and the third payer give the advance sequence \(c_i\). For a cycle of \(p\) gaps with \(C\) receipts, the unwrapped receipt count \(R_i\) has an exact correction
\[
 h_0=0,\qquad h_{i+1}-h_i=C-pc_i,\qquad
 pR_i+h_{i\bmod p}=Ci.
\]
It is periodic since the increments sum to zero. This uses the local input phases to spread the count equally over the gaps. Any correction depending only on those phases has to leave the full total unchanged. Thus the mean \(C/p\) is forced if corrected credits advance uniformly. The correction is then unique up to a constant.

The sector alone cannot be corrected to turn an equal integer number of sectors per gap by adding a function of the two phases. Both periods are multiples of three, while neither total is. Retaining the phases together with the sector gives a clock with three times the range. One repeat of the phases changes the sector. Three repeats restore it. This is a finite reading. Interpreting its motion between marks requires more information.

## 2b · The first lost comparison

Let \(A_i,B_j\) be candidate dates for the two sets of marks. We ask for dates increasing in both books and strictly from each issue to its receipt. No starting offset is prescribed. For each starting mark, match the first reachable mark at the other end. Within the dated windows the strongest comparisons are
\[
 A_i<B_{i+4},\qquad B_j<A_{j+3}.
\]
The two ends identify each direct ticket with the six stations between them. Propagating the latest preceding marks along every retained entry gives the same comparisons. The [unique shortest path](BOUNDS.md) and complete service of every exit on it exclude an earlier chain elsewhere on the sphere. The numbers 4 and 3 record this order. They do not measure one-way flight times.

Suppose first that both clocks give equal steps locally. Use \(A_i=i\) and \(B_j=c+bj\). Equal duration per corrected credit forces
\[
 b=\frac{431/165}{433/168}=\frac{24136}{23815}.
\]
With \(N\) gaps the two extreme comparisons \(A_0<B_4\) and \(B_{N-3}<A_N\) require \(-4b<c<N-(N-3)b\). For this \(b>1\) every other comparison is weaker. The available width is \(106/23815\) at 526 gaps and \(-215/23815\) at 527. The reverse ratio also ceases to fit at 527. Equal **steps** at the two stations fit throughout, by allowing the duration per **credit** to differ.

## 2b · Remove the equal-step premise

Allow arbitrary positive step lengths. Require only that every consecutive 168 gaps at 197 last \(a\), and every consecutive 165 at 774 last \(d\). This allows a different correction at every joint phase. The common scale gives \(a=433,\ d=431\) in credit units. The first 716 gaps suffice to exclude it.

Start at \(A_i\), go out to \(B_{i+4}\), take \(k\) whole cycles there and return to the corresponding mark at 197. The comparison gives
\[
 A_i+kd<A_{i+7+165k}.
\]

1. At \(i=0,k=4\), the right side is \(A_{667}=A_{163}+3a\). Hence \(A_{163}-A_0>4d-3a=425\).
2. For \(k=4,\ i\ge5\), subtract four A cycles. This gives \(A_i-A_{i-5}<4(a-d)=8\). Take \(i=5,10,\ldots,45\), then 49. Since \(A_{44}<A_{45}\), these ten bounds give \(A_{49}-A_0<80\). The last uses precisely mark 716.
3. For \(k=3\) the bound is \(A_i-A_{i-2}<3(a-d)=6\). Take the 57 odd indices 51 through 163. Adding gives \(A_{163}-A_{49}<342\).

The same interval must therefore be shorter than 422. This rules out a common unwrapped credit unit with repeatable cycle totals. It makes no assumption that a payment traverses opposite directions at equal speed.

**Why 715 gaps are insufficient.** In units of \(1/138\) credit, start A at 1651 and B at zero. Repeat the following gap lists.

* For A take nine copies of (1, 825, 1, 1, 274), sixty copies of (1, 825), then (1, 1, 274).
* For B take (1, 825, 1, 825), then the first 161 entries of A's gap list.

The totals are exactly \(138a\) and \(138d\). Checking every local step and every directed comparison through mark 715 gives a minimum separation of one in these units. Every other entry can be inserted [in its recorded order](BOUNDS.md). No interpretation of these uneven gaps as measured durations is needed. They exhibit an alternative.

This minimum separation is optimal among the local marks and the stated cross comparisons. Stop the four-cycle comparisons at 45 and take the three-cycle ones from 47 through 163. The interval lies between 425 and 426. The bounds use 138 strict transfers altogether. Their combined margin fits inside one credit.

## 2b · How far can either clock move?

For arbitrary phase lengths the exact open intervals for \(d/a\) are

| Gaps used | Lower limit | Upper limit |
|---:|---:|---:|
| 715 | 509/525 | 216/217 |
| 716 | 509/525 | 214/215 |
| 720 | 414/427 | 212/213 |

The [checker](phases.py) gives a finite proof of both limits. Write each mark as a phase date plus a whole multiple of its own period. Each comparison becomes an edge between two of 333 phase dates with a lower limit on their difference. At each listed endpoint the checker constructs dates satisfying all weak inequalities and finds a directed cycle of equalities. Adding the corresponding strict inequalities is impossible. The dates \(A_i=i,\ B_j=j\) work strictly at \(d/a=165/168\). Scale all assignments to \(a=1\). Mixing a strict assignment with either weak one gives every interior ratio. Any strict solution beyond a limit could be mixed with the interior solution to give a strict solution at the limit, a contradiction.

**Allowing measurement error matters.** Even if cycle lengths vary, suppose every A cycle differs from 433 by at most \(e\) and every B cycle differs from 431 by at most \(e\). At 716 replace A totals by their upper bound and B totals by their lower bound in the three steps above. A necessary condition is
\[
 215(431-e)<214(433+e),\qquad e>1/143.
\]
This threshold is sharp. A slightly larger allowance lets constant totals enter the open interval in the table. At 720 use four-cycle starts through 50 and then 53, followed by three-cycle starts at 55 through 163. The corresponding sharp threshold is \(7/425\) credit per cycle. The payment counts themselves are exact. No physical precision of this order is supplied.

## 1 · Replay

Complete Level 3, placement one, both priorities and five opening marks. The first four settlements use seeds 55733 and 56503, stock 22,950 and 680 funded visits. The two longer ones use seed 57241, stock 28,050 and 840 visits. The [acquisition](longer.py) keeps eight books from each opening and checks the fingerprint of the complete settlement against reversed traversal. The openings and reserve allocation are supplied.

| Record | SHA-256 |
|---|---|
| [First four](winding.json.gz) | `3d08d460e8aa4af9c7ce8a73fcaf918888100acddb51c67c04db1bdb3871f72a` |
| [Longer pair](phases.json.gz) | `87db93d06ff5c6b7c5ea71a0fd0ca69f451f65bedadcce66697ebed9101ace35` |

Run `python -IB longer.py` with the native law dependencies. Run `python -IBS winding.py` and `python -IBS phases.py` to check the records with the standard library.
