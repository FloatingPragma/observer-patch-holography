# Two exact block comparisons for the rim

The [measured reference](../README.md) gives three possible neighbour
answers for even parity and two for odd parity. Every joint letter
has probability $1/5$. The two alphabets therefore contribute
$\log 3$ and $\log 2$ nats of conditional entropy per parity outcome.

[Lean proof](Sandwich.lean) · [Reference counts](../readings.json)

## How large a gain forces a smaller boundary?

At the same proper volume, suppose the reference leaves at most $d_0$ unused
and the second preparation can exceed the common ceiling by at most $d_1$.
Eliminating the ceiling gives
$\eta(A_0-A_1)\ge S_1-S_0-d_0-d_1$.
A measured entropy gain larger than the combined allowance therefore
forces contraction. At equality, a fixed area and a smaller area can both
satisfy the bound. [Finite proof and control](Ceiling.lean)

## What follows from a physical coding order?

Let $a>0$ be the surplus proper area for a binary patch and $b$ that
for a ternary patch. Subtract the calibrated empty interface and any
volume term before comparing them. At equal volume these common terms
cancel in the single-patch difference.

The following are **physical hypotheses**.

* Independent completion interfaces can be joined so the numbers of
  distinguishable messages multiply and the surplus areas add.
* Whenever one block's messages embed losslessly in the other's,
  the smaller alphabet needs at most the larger block's surplus area.
  Use the same clock, volume convention and ordinary area standard.

The finite test needs these comparisons in only two directions.

| Lossless injection | Required area order |
|---|---|
| $2^{1054}\le 3^{665}$ | $1054a\le665b$ |
| $3^{971}\le 2^{1539}$ | $971b\le1539a$ |

The theorem `finite_window` checks the integer inequalities and concludes

$$
 1.5849624 < \frac{1054}{665}\le\frac ba\le
 \frac{1539}{971}<1.584964 .
$$

The strict decimal endpoints are checked by `decimal_window`.
The interval width is $1/(665\cdot971)$. The injections use ordinary
integer ranks starting at zero and re-expression in the receiving base,
padded to the receiving block length.

If both orders hold for all finite blocks, `ratio` proves
$b/a=\log 3/\log 2$. Indeed the binary powers immediately below and
above $3^n$ bound $nb/a$ within one binary symbol of $n\log_2 3$.
An ordinary independent binary calibration $\eta=\log 2/a$ then forces
$\eta(b-a)=\log(3/2)$. If parity changes the probability of odd by
$\delta p$, the calibrated mean boundary term changes at first order by
$-\log(3/2)\,\delta p$. This cancels the measured bulk entropy slope.
The finite two-comparison error in the coefficient is at most
$\log 2/(665\cdot971)$, since the actual log ratio obeys both bounds too.

The integer orders concern abstract message sets. Preparing many separate
copies need not produce adjacent proper patches, and counting possible
records does not certify an efficient physical code. For example a fixed
slot holding any of three answers can waste one symbol in its binary
setting. That gives $a=b$ with exactly the same five reference frequencies
and violates the first area comparison. The test isolates what a
physical realization of the order must establish. It gives no independent
proof of proper area, equilibrium selection or the remaining Einstein
premises.

From the RER root use the project's Lean environment.

~~~sh
f="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/capacity/Sandwich.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
