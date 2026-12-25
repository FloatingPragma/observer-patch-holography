# Can two native comparisons share one clock?

Imagine a reader who sees the directions at the start and end of an interval. A first test asks how much of the original direction remains. A second asks whether the axis survives, even if the direction reverses. A slower change should agree on both tests if one change of duration explains their entire transition table.

[Janus Interval](README.md) is a proposed relative of Janus, the reference law. The final law is open. The calculation uses uniform choices within each of two question classes, ideal fresh poles and the native signed update. The continuous family and the endpoint matching criterion below are design choices. No observer has been given a continuum or a clock reading in seconds.

## 2a · What the twelve directions measure

On the last page of a word read $p=wq$, the requested direction times the verdict. The next comparison asks along an axis. A straight question uses the axis of $p$ and always returns $p$. An oblique one chooses uniformly from the other ten directions. In the [native service](../janus/law.py), the two reports use a common pole. Summing its exact weights at fixed request $q$ gives the probability $(1+p\cdot q)/2$ for the positive verdict. The [finite check](test_interval.py) sends all $12^3$ combinations through the service. Changes to pole orientation leave the verdict invariant.

Average only over the oblique requests. The probability of a new direction $r$ is zero for $r=\pm p$ and $(1+p\cdot r)/10$ otherwise. Call this matrix $O$. On the twelve directions define

$$
U_{pr}=1/12,\qquad V_{pr}=p\cdot r/4,\qquad W=I-U-V.
$$

These are mutually orthogonal projections of ranks 1, 3 and 8. The sum of the directions is zero and their second moment sums to four times the identity in the port chart. Direct substitution gives

$$
O=U+V/5-W/5,\qquad
T(s)=sI+(1-s)O=U+\frac{1+4s}{5}V+\frac{6s-1}{5}W .
$$

Here $s$ is the probability of a straight question. The two [reader](reader.py) scores are $p\cdot r$ and $(6\,\mathbf1_{r=\pm p}-1)/5$. As functions of $r$ these lie in the two different subspaces and equal one at $p$. Their conditional means at any starting direction are the coefficients of $V$ and $W$. Their values on a single observation can be correlated.

## Choose a common family before comparing measurements

One uniformly chosen Janus question has kernel $T(1/6)$. Take its difference from doing nothing as the generator of the comparison. This asks for the continuous family with the same infinitesimal relative rates as rare ordinary questions. It is an assumption on the endpoint table. There is no random waiting time in the executable law.

$$
G=T(1/6)-I=-2V/3-W,\qquad
\exp(tG)=U+e^{-2t/3}V+e^{-t}W.
$$

Thus positive means $x,y$ belong to this family precisely when $0<x\le1$ and $x^3=y^2$. Both give the same dimensionless duration $t$. Matrix multiplication adds these durations. A finite endpoint test does not determine the evolution between endpoints.

**One question fails.** For $T(s)$ the difference is

$$
x^3-y^2=\frac{4(s-1)^2(16s-1)}{125}.
$$

The nontrivial root $s=1/16$ gives $y=-1/8$. No positive duration works. This exclusion concerns the isotropic class above with a single native comparison. It allows neither a hidden intermediate turn nor a different generator.

## 1 · Two choices suffice

For two independent choices of the same kind the eigenvalues are squared. The root with negative axis contrast now gives the unique nontrivial solution within that class. Define

$$
F=T(1/16)^2=U+V/16+W/64.
$$

The required positive half step is $H=U+V/4+W/8$ in this family. To realize it with at most two oblique questions, solve for the probabilities of zero, one and two such questions. Straight questions leave the direction unchanged. Matching the constant, vector and remaining components gives a unique distribution because $1,1/5,-1/5$ are distinct. It is

$$
H=\tfrac16 I+\tfrac5{16}O+\tfrac{25}{48}O^2,\qquad H^2=F.
$$

A uniform first question already gives the required probability of no turn if a straight question ends the move. After an oblique question take another with probability $(25/48)/(5/6)=5/8$. The third gateway reads back the direction in either design. This construction keeps three contacts per word. The choice of which contacts do the first two comparisons is supplied.

**A control that can fool one reading.** Use $T(1/16)$ once and stay straight. Its vector score agrees with $H$ and its square is also $F$. Its axis contrast has the opposite sign. Comparing endpoints after one short response exposes that sign. Comparing only the start and end after two short responses gives an ambiguous calibration.

**What does seeing the earlier direction buy?** A [reader without that record](COPIES.md) needs four independent preparations of the input for the short endpoint table and three for the long one. One fresh qubit comparison cannot see the axis contrast of opposite mixtures.

## What selects the duration?

Write $z_i$ for the bit of the product of first signs at home $i$. With $L$ the binary graph Laplacian, the comparison bit is $d_i=(Lz)_i$. The word uses $H$ when $d_i=1$ and $F$ otherwise. These assignments put the short response at an odd number of local disagreements. The mapping is a design choice.

To transmit the field, use as each target the earlier first sign at its gateway reversed at a disagreement, repeating the opening signs at the first update. In the cyclic orientation each provisional sign occurs twice in the next product. Hence the products satisfy $z_{j+1}=z_{j-1}+Lz_j$ in local word order, with $z_{-1}=z_0$. An observer can assign $d$ from the previous word and direct receipts before seeing either new score. Once the opening products are fixed, this sequence is independent of every later angular innovation.

In units of one short response the assigned duration along any stretch is $\sum_j(2-d_j)$. The entire endpoint kernel is $H$ raised to this sum. The two angular means are its independent spectral checks. This conclusion is **conditional on the prescribed question choices and the ideal-draw reference**. A detector that changes its settings exactly this way on a uniform clock has the same record distribution. Independent calibration of proper time and identification of a physical source are open. Neither a continuous Markov description of the full history nor a modular flow follows from the endpoint identity.
