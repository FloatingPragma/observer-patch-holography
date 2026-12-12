# Can a stationary charged line give energy back?

**Yes, on both of B's selected lines.** A pair of opposite charge pulses with a wait between them lowers the mean chamber energy by at least **0.018736 neutral exchange units**. The same protocol works for every orientation and every mixture or superposition of the two lines. No final selection is made. Halving the exchange rate reverses the result on the lower line.

[Calculation and detector counts](orbital_work.py) · [Independent propagation](test_orbital_work.py) · [Stationary selections](ORBITAL_BALANCE.md)

## A test at the receiver

Use booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A is 1553752664, H is 1553752688 and B is 1553752667. On replicas H retains the original upper after the strict comparison. A sends the lower L to port 10 at B, which has a second upper U. The [archived contacts](STOCK_BALANCE.md) supply the opening. Use the same supplied preparations, selectors and neutral exchange clock as the stationary comparison. Park the bridges and the field step after delivery.

On its 132 ordered placements of L and U, B keeps all thirty internal contacts active with
$$
K=\tfrac12\sum_e(I-S_e),\qquad H_g=gK .
$$
Here $S_e$ exchanges the two slots. Start anywhere on the two four-dimensional lines of $K$ at $5\pm1/\sqrt2$. On each trial pick a port uniformly and independently of the input. Apply the [hemisphere plate](ORBITAL_CURRENT.md) at angle $\pi/3$ to L on that port and its five neighbours. Let the chamber run for $8/3$ neutral exposures. Apply the inverse plate. Both settings leave U untouched. A blank with U alone receives zero work from the cycle.

On separate copies before and after, pick an internal edge uniformly and read odd or even exchange. Thirty times the odd probability times $g$ gives the mean energy. Use every outcome including departures from the selected lines. The measured difference is the change in chamber energy under an ideal cyclic drive. Position potentials and bridge readings stay fixed during the pulses. Neither the launch cost nor the controller's own dissipation is recovered from this measurement.

| Exchange gain | Work on lower | Work on higher | Minimum over both lines | Maximum over both lines |
|---|---:|---:|---:|---:|
| 1 | −0.057554 | −0.107382 | −0.146199 | −0.018737 |
| ½ | +0.166586 | −0.125831 | −0.128884 | +0.169640 |

The rows give calculated means in neutral exchange units, averaged over the twelve settings. A single plate on the lower line costs positive work for the uniform mixture. The second plate can recover more than the first supplied because the first accesses other energies. Reversing immediately gives zero. The choice of wait is exploratory. At $7/3$ and $3$ the maximum work at unit gain is positive. Halving the rate keeps the plate, timing and contact geometry fixed.

## Check for all eight input dimensions

Write $P$ for the selected projector and $D=2K-10I$. Use the four integer differences $W$ of antipodal pairs away from port 10 and the insertion $J$ at that port from the [chamber construction](orbital_balance.py). Form
$$
B=60PJW,\qquad C=[B,(D-I)B].
$$
The integer check gives $C^*C=I_2\otimes G$ with $G=600(I_4+\mathbf1\mathbf1^T)$. The columns span $P$ and $DC=C(d\otimes I_4)$ for $d=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$.

Let $Z$ be $+1$ on the selected hemisphere of L and $-1$ outside it. Omit the common scalar in the free evolution, writing $U=\exp(-4igD/3)$. The complete cycle acts by
$$
V=(3U+ZUZ+i\sqrt3(UZ-ZU))/4 .
$$
The opposite vertex reverses $Z$, cancelling cross terms between the two displayed parts in their mean energy. With the average taken over all twelve vertices, the work on these columns is
$$
\tfrac g2 C^*(\mathbb E[V^*DV]-D) C .
$$
Using the degree-64 polynomial for $U$, direct multiplication gives $M\otimes G$ for a Hermitian two by two matrix $M$. The squared normalization of each input is given by the same $G$. Hence the two eigenvalues of $M$ bound the work even for inputs entangled with another observer. On each stationary line the answer is $\operatorname{tr}[M(I\pm d/\sqrt2)]/2$ independent of orientation.

The matrix $-D$ is symmetric with ten ones per row and zero elsewhere. The polynomial uses integer powers of $-4igD$ and common denominator $3^{64}64!$. By the spectral theorem the omitted operator norm is at most $r=(40g/3)^{65}/65!$. The work error is at most $e=5r(2+r)<10^{-15}$. At unit gain the code checks with rational arithmetic that $M+(0.018736+e)I$ has negative first diagonal and positive determinant. At half gain the second diagonal exceeds $0.127+e$. A test also rebuilds every swap from the edge list and propagates the twelve settings by a full matrix exponential, sharing the basis and the geometry.

## Finite detector

For the first orientation use the corresponding pair of columns of $C$ divided by $\sqrt{1200}$ as $a,b$. Prepare $a,b,(a+b)/\sqrt2,(a+ib)/\sqrt2$. From $a$ the two line weights are $(1\pm1/\sqrt2)/2$. For any target unit vector on this pair, multiply each line amplitude by its desired amplitude times $\sqrt{(1-1/\sqrt2)/2}$ divided by its starting amplitude. This is a contraction. Use a single success flag with no line record. The supplied preparation succeeds with probability
$$
\tfrac12 \cdot \tfrac1{12}\cdot\tfrac{1-1/\sqrt2}2
$$
per strict attempt from the partner sign, projection and final filter respectively.

The first two work readings give the diagonals. Subtract their mean from each of the last two to recover the real and negative imaginary parts of the upper off-diagonal. These four preparations suffice under the verified orientation identity. With seed 79044661258008 the program samples $2^{40}$ attempts per bank from the calculated probabilities, counting each source refusal and both terminal outcomes. Each bank retains over $6.70\times10^9$ trials. These large counts are generated binomial draws.

Conditional on the retained totals, let $N$ be their minimum. For all sixteen odd rates together take
$\epsilon=\sqrt{\log(32/0.01)/(2N)}+10^{-12}$
by Hoeffding and a union bound, including a numerical allowance. Each diagonal error is at most $60g\epsilon$ and each off-diagonal component error at most twice that. The spectral error is at most $60g(1+2\sqrt2)\epsilon$. The largest inferred work is **−0.01855 ± 0.00564** at unit gain and **+0.16958 ± 0.00282** at half gain with simultaneous 99% sampling coverage. Preparation, gain, timing and phase calibration errors are outside those intervals.

## What this rules out

A passive preparation cannot lose mean energy under any cyclic unitary drive. A negative average over the twelve drives implies at least one such drive lowers the energy. Thus no input confined to the two lines is a passive ground preparation on this chamber with these controls. The conclusion depends on allowing transitions outside the selected space. Stationarity under undriven exchange and stability against a restricted class of operations are separate properties.

The test compares energies at fixed inventory. A constant per weak load cancels throughout, as does a common shift on the single moving negative. A double replacing L gives the same result with the charge plate and exchanges alone. This comparison cannot price the donor, identify an electron or rule out rest energy for an excited or dressed body.

Run from the repository root.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.orbital_work
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_orbital_work.py
~~~
