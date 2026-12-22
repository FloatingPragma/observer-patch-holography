# One changed offer at any finite gate

At any chosen active write $g\ge 5$, home 11 can give a unit to 12
or 16 and take it straight back on the next write. The choice still
changes home 1's closing reading at $g+3$. Home 1 can also send a
signal to 11 with the same preparation. The magnitude in both
comparisons is $0.0141701079168683$ to the digits shown. The theorem
concerns scheduled interventions. A reply selected by an earlier
pulse is a separate question.

[Plan](TWO_WAY_PLAN.md) · [Acquisition](two_way_runs.py) ·
[Receipts](two_way_receipts.json) · [Clock implications](TwoWay.lean)

## 1 · Which comparisons are legal?

Use the complete level-zero sphere, ballot and six-edge cut of the
[initial comparison](PLAN.md). Home 1 is vacant and 11 is double.
All other homes start single apart from the prescribed opening loads
for the cut current $qw$, where $q=0,\pm1$. Count the origin's own
active writes at reference interval $\pi/(6\ln3)$. Both endpoints
report each contact. The receiver can compare the records after
consent.

In the [initial ballot order](../../unison/candidate.py) the six cut
edges 25, 21, 15, 29, 22, 17 have zero-based positions 3, 6, 9, 12,
15, 18 respectively. Each is the first service for both endpoints.
Each nonzero cut gain is therefore a compulsory double-vacancy
transfer leaving singles. All other first contacts see singles or
the held defect at 1 or 11. Favor 11 and disfavor 1. The first gain
vector is $qw$.

From write 2 keep those offers. On all their other contacts favor
12 and 16 and disfavor 2. Keep this through $g+3$, apart from one
swap of the two opening errors in the indicated arm on write $g$.
The [local split](../../chime/sphere.py) gives the following lower
endpoint gains. Here $e_i$ names a unit contact vector.

| Arm | Changed contact | Gain at $g$ | Gain at $g+1$ |
|---|---|---:|---:|
| H | None | 0 | 0 |
| A | 11 with 12 | $-e_9$ | $+e_9$ |
| B | 11 with 16 | $-e_{10}$ | $+e_{10}$ |
| S | 1 with 2 | $+e_0$ | $-e_0$ |

Indeed, before the swap all contacts preserve both defects. Once
the unit moves, every other offer holds the displaced double or
vacancy. On the next write that protection lasts until the same
contact reverses the transfer, then the original holds apply.
No destination touches the opposite defect. Each alternative works
in every visit order, including any change caused by a new hand sign
or a previous close. All other gains from write 2 through $g+3$
vanish. Both defects remain present so consent cannot stop the test.

After release a settled continuation exists. Move the double along
a shortest path to the vacancy one edge per write, holding it on
other contacts. If it meets the vacancy sooner the transfer is
compulsory and both become single. Each desired finite set of offer
signs has positive probability under fresh independent errors. On
this finite graph a path needs at most the diameter many writes.
A uniform lower bound on the chance of settlement per such block is
$2^{-30\,\mathrm{diameter}}$ by fixing even the unused signs. Thus
fresh offers settle almost surely. The theorem takes each finite
wait separately. It requires no infinitely held or simulated history.

## 2a · Exact three-step response at the distant meter

Use signed ring incidence $C$, $c_i=C^\top e_i$, $L=C^\top C$
as in the [paired inversion](FLIP.md). The first full turns give
identity opening links. In the [Relay update](../law.py) subsequent
hand turns do not reinitialize those links. Central transfers and
the [ring force and drift](../../unison_loom/connection.py) preserve
the central form. With $v_k$ the opening ring angles, $p_k$ the
central closing means and $f_k$ the recorded gains, the exact rule is

$$
 G(x)=\frac{12}{25}\big(\sin(x/3)+\sin(x/2)\big),\qquad
 p_k=p_{k-1}+f_k-CG(v_k),\qquad
 v_{k+1}=v_k+C^\top p_k/3 .
$$

Apply $G$ componentwise. Since $C^\top w=0$, the held solution has
$p_k=qw$ and $v_k=0$ until launch, however long the wait. The
gradient is measurable on the cut. It does not change these ring
angles. No assumption about recurrence, rapid mixing or linear
dispersion enters this conclusion.

Take a launch $\sigma e_i$ and its inverse on the next write.
Set $u=G(1/3)$, $h=G(u/3)$ and $r=G(2h/3)$. The first two openings
after launch are

$$
 v_{g+1}=\sigma c_i/3,\qquad
 v_{g+2}=\sigma(c_i-uLc_i)/3 .
$$

The inverse has removed one copy of $c_i/3$ from the second
expression. On the receiving rings both $c_i$ and $Lc_i$ vanish.
Thus the closing means there agree with H through $g+2$. On each
neighbor of those rings the entries of $c_i$ vanish and those of
$Lc_i$ are $0,\pm1$. Therefore $G(v_{g+2})$ on those neighbors is
exactly $-\sigma h Lc_i$. One further step gives the following
restriction to the receiving rings $R$.

$$
 (v_{g+3})_R=\frac{\sigma h}{3}(L^2c_i)_R .
$$

The required incidences are small enough to check directly. Let
$\epsilon_j$ denote a ring basis vector. Then
$c_0=\epsilon_0+\epsilon_1$, $c_9=\epsilon_2+\epsilon_3$ and
$c_{10}=-\epsilon_2+\epsilon_4$. With the contact orientations in
the delivered graph,

| Arm | $\sigma$ | Receiving rings $R$ | $(L^2 c_i)_R$ | Closing shift from H |
|---|---:|---|---|---|
| A | −1 | 0, 1 | $(-2,-2)$ | Edge 0 at 1 gives $-2r$ |
| B | −1 | 0, 1 | $(0,2)$ | Edge 0 at 1 gives $+r$ |
| S | +1 | 2, 3, 4 | $(-2,-2,0)$ | Edges 9, 10 at 11 give $+2r,-r$ |

The closing shift on receiving edge $j$ is
$-c_j^\top G(v_{g+3})$. In particular **A minus B at 1 gives
$-3r$** and **S minus H on the outward 9 minus 10 comparison at 11
gives $+3r$**. The signs come from the oriented products. Since
$0<G(x)\le 2x/5$ for $0<x\le1/3$, all three nested factors are
positive. This proves a nonzero signal after the load has returned.
The [reader](two_way.py) found these four contrasts on
[24 settled histories](two_way.json), with 3,440 active writes and
480 seals. All three cut settings returned a first difference on 8
for gate 5 and 260 for gate 257. The largest measured departure from
the four formulas was below $2\times10^{-15}$ on this panel.

**Resolution and support.** Shared meter errors cancel in these
paired readings. With independent Gaussian errors the formulas
predict shifts of the means. From the single close at 1 with variance
3 and equal priors on A and B, optimal success is only
$\Phi(3r/(2\sqrt3))\simeq0.50163$. The other station's difference
has variance 6. A recorded close is distinct from the eventual
delivery of its copy and from a reliable single-shot decoding.

Exact full turns form a zero-probability preparation under continuous
draws. For each fixed finite $g$ the offer signs are strict and all
the gains above persist on an open set. The ordering after write 1
can change without changing those gains. With them fixed, the finite
composition of matrix products, projections and exponentials is
continuous in the opening turns. Thus sufficiently small departures
keep both mean contrasts nonzero with the same signs. For matched
openings the earlier zeros also follow from locality. A changed
electric kick first changes its own link, then links sharing a ring,
then links one further ring away. No receiving ring touches or is
adjacent to a launch ring. These statements are about the indicated
closing channels. Other instruments can differ earlier. No uniform
width of the open set or lower frequency as $g$ grows is asserted.

## 2b · What the deadlines constrain

In a proposed common time unit let home 1 close at $k$ and 11 at
$x+kZ$, with $Z>0$. This calibration is an extra interpretation.
Suppose the swaps can be localized to the sending station and no
earlier information about the chosen intervention is available.
Allow launch up to $A,B$ periods early on the respective clocks.
If each measured response must be mediated by a causal signal with
travel time at least $D$ in home 1's units, the two deadlines give

$$
 g-A+D\le x+(g+3)Z,\qquad x+(g-B)Z+D\le g+3 .
$$

For gates separated by $n$, crossing opposite directions eliminates
the common offset. The [finite proof](TwoWay.lean) gives

$$
 n|Z-1|\le 3+3Z+A+BZ-2D .
$$

At 5 and 257, taking $A=B=1$, $D=0$ gives $31/32\le Z\le32/31$.
No lower edge of an arrival bin or independent radius is needed.
If the same calibration, localization and finite advance bounds
apply for arbitrarily large separations, then $Z=1$. The finite
protocol gives the interventions for each wait. The hypothesis
that they describe physical signals on those same clocks remains
separate. A changing rate, changing station, advance growing with
the wait or a shared earlier cause can evade the inference.
No central placement, stress or gravitational coupling follows.

## A different question about memory of an early pulse

The [responsive gate](WAIT_PLAN.md) sends a unit of sign $s$ at
write 1. Its later choice depends on the preceding close. One can
state precisely what a recurrence argument for that experiment
would require. In the absence of further transfers before the gate,
put $X=c_0$, $Y=LX-6X$ and $W=c_9$. These have disjoint supports
with entries $0,\pm1$. Their span is invariant under $G$ and $L$.
Writing $v_k=[X,Y,W]\,r_k$ gives

$$
 M=\begin{pmatrix}6&2&0\\1&4&-1\\0&-2&6\end{pmatrix},
 \qquad r_{k+1}=2r_k-r_{k-1}-MG(r_k)/3,\qquad
 r_1=0,\quad r_2=(s/3,0,0)^\top .
$$

The outward contrast before the programmed bias of $-0.001$ is
$-3(P_{g-1})_3$ where $P_{g-1}=\sum_{k=1}^{g-1}G(r_k)$
and component 3 means the coefficient along $W$. This follows by
projecting the closing kick onto $c_9-c_{10}$. Opposite pulses
reverse this contrast. Its absolute value must exceed 0.001 for
the two choices to differ away from ties.

A sufficient condition for arbitrarily late responsive gates is
recurrence of the specific pair $(r_4,r_5)$ modulo $12\pi$. Indeed
$3(r_g-r_{g-1})=(s,0,0)^\top-MP_{g-1}$. As $\det M=120$, a
return close to that pair changes the unbiased contrast by nearly
an integer multiple of $108\pi/120$. At gate 5 the contrast is
$s\,3r$ using the scalar $r$ above, far from both the threshold and
its translates. Hence repeated near returns would preserve sign
sensitivity, allowing reversal of which pulse takes A. The forced
A versus B shift at $g+3$ is continuous in the phase pair, because
the common initial electric term cancels. It would approach the
nonzero [gate-5 shift](../radar/README.md).

The map on successive pairs is an invertible volume-preserving
shear and exchange on a six-dimensional torus. Almost every point
recurs. For any open set the subset with no future visit has disjoint
forward iterates of equal measure, hence measure zero. Taking a
countable base gives the assertion. The specified unit launch is a
single point. This reasoning leaves its recurrence open. The
scheduled experiment bypasses that assumption.
