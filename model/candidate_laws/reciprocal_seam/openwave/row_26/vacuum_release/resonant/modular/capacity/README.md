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

## What must change in the three-dimensional survey?

Survey the same region by adding thin shells. The volume added per
unit of proper radius is its area. A smaller area means more distance
for the same volume increment. One smaller outer shell alone need not
make the entire trip longer.

For example take two unit increments of volume with exact shell
averages of reciprocal area. Let their effective areas be 1 and 4, so
the total thickness is $1+1/4$. Reducing the second area to 3 gives
$1+1/3$ if the first stays at 1, but $1/2+1/3$ if it grows to 2.
The same outer change admits opposite readings. This is a control on
the arithmetic of two shells.

[The Lean theorem `less_volume`](Ceiling.lean) gives a sufficient test
for any finite survey. At matching interior volumes use positive reference
areas $a_i$, positive changed areas $b_i$, common nonnegative volume
weights $w_i$ and the calibrated coefficient $\eta>0$. Let
$g_i=S_{1,i}-S_{0,i}-d_{0,i}-d_{1,i}$. The finite bound above and
$(a_i-b_i)^2\ge0$ imply

$$
\frac{1}{b_i}-\frac{1}{a_i}
\ge \frac{a_i-b_i}{a_i^2}
\ge \frac{g_i}{\eta a_i^2}.
$$

Approximate each radius by summing $w_i/A_i$ up to the target volume
$V$. Allow the first sum to underestimate its radius by at most
$e_0$ and the second to overestimate its radius by at most $e_1$.
Then

$$
\sum_i\frac{w_i g_i}{\eta a_i^2}> e_0+e_1
\quad\Longrightarrow\quad
R_1(V)>R_0(V),\qquad V_1(R_0(V))<V.
$$

The final step uses strict increase of enclosed volume over the surveyed
interval. The test on the left needs no changed area. Its application
requires independent bounds on the two integration errors, including
any unobserved central interval, and the same record budget on the
nested proper regions. An exact sum on one ring cannot certify these
inputs. The entropy gains must also come from the weighted stress for
this to predict the gravitational response to a weighed source.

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
f="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/capacity"
for proof in Sandwich Ceiling; do
  (cd Lean && lake env lean -j2 -DwarningAsError=true "$f/$proof.lean") || exit 1
done
~~~
