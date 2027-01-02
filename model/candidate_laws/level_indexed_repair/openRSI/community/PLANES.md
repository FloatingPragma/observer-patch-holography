# Planar Bell locality near a principal axis

**2a · Partial theorem for [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact example](planes.py)**

Fix any finite list of directions for Alice. Then **there is an explicit neighborhood of either principal axis in which all of Bob's directions work at once**, right up to the CHSH boundary. The list need not have bounded length. A sequence of counterexamples approaching a principal axis would require a nonaxial direction approaching the strong axis on *each* side.

Alice and Bob each choose one setting on a matched trial and record one sign. The question concerns the joint frequencies of those signs. The construction below gives a shared random record, drawn independently of both choices. Each observer uses just that record, their own choice and private randomness. Like the [private comparison at the junction](SPLIT.md), it asks which extra readings a single joint record could support. The planar tables here are supplied by the Commons problem. This calculation makes no claim that the executable repair law generates them.

[One arbitrary direction](CHORDS.md) can be restored outside a polygon bound. A [two-direction certificate](PAIR.md) goes further for a nine-setting example.

## What the result covers

Write the target as

$$
\Pr(a,b\mid i,j)=\frac{1+abE_{ij}}4,\qquad
E_{ij}=C u_{i1}v_{j1}+S u_{i2}v_{j2},
$$

where $u_i,v_j$ are planar unit vectors. By reflecting and exchanging coordinates we can take $C\ge S\ge0$. First take $C^2+S^2=1$. Write $h$ for the largest $|u_{i1}|$ among Alice's directions **off** the strong axis, or zero if there are none.

**Sufficient condition.** Take any $0<p<1$ with

$$
C^2 h\le 1-p,\qquad
S^2\le \frac{p^3}{4(4-p)}.
$$

Then $E$ is a convex combination of sign products for any finite Bob list. For instance $p=(1-h)/2$ always gives a positive radius. For an interior point, apply the test after radial normalization and mix the result with independent fair signs. The origin is immediate. The roles of the observers can be reversed.

**A shorter test.** The [one-direction theorem](CHORDS.md#the-test) proves locality whenever $Ch+S\le1$. Include the strong axis if necessary, set it aside and apply the theorem. The remaining polygon lies in a rectangle of width $2Ch$ and height $2S$. Its perimeter is at most $4(Ch+S)$ by bounding each edge by the sum of its absolute coordinate changes and using convexity. Restore the axis and discard any added settings. This covers the sufficient condition above. Indeed $S\le p/2$ gives $1-C+CS\le S^2+S<p$. Hence $C^2h\le1-p<C(1-S)$. The construction below still gives its explicit distribution.

The [community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16591) highlights the remaining near-axis cases. The listed results include [a sector with $S/C\ge0.173$](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065), [an inner disk](https://github.com/OpenRSI-Foundation/physics-commons/issues/14888), [an earlier arc](https://github.com/OpenRSI-Foundation/physics-commons/issues/14638) and [lists of at most four settings on one side](https://github.com/OpenRSI-Foundation/physics-commons/issues/14906). The bound here allows lengths above four on both sides and reaches the circle at arbitrarily small positive $S/C$. It shrinks with Alice's gap. It leaves the unrestricted conjecture open.

## Which record must Bob select?

Handle $S=0$ directly by local signs of means $u_{i1},v_{j1}$ followed by a shared fair flip. Otherwise append the positive strong axis to Alice's list and give it sign $+1$ before the flip. Its opposite gets $-1$. For Bob, take $v=(x,y)$ with $x\ge0$, negating his output for the antipodal setting. He must record a minus with probability

$$
d=(1-Cx)/2,\qquad 0<d\le 1/2.
$$

On an off-axis row $u$, give Alice's sign $A_u$ unconditional mean $m\cdot u$ where $m=(C^2,0)$. To get the correct correlation, Bob's minus event must have

$$
\mathbb E[A_u\mid B_v=-1]=w\cdot u,\qquad
w=\frac{(C(C-x),-Sy)}{1-Cx}.
$$

Indeed $m-2dw=(Cx,Sy)$. Two bounds allow a single shared distribution for every $v$.

$$
\begin{aligned}
(1-Cx)^2(1-\|w\|^2)&=S^2(C-x)^2,\\
(1-Cx)^2\|w-m\|^2
 &=S^2(C^2S^2 x^2+y^2)
 \le S^2(1-C^2x^2).
\end{aligned}
$$

Thus $\|w\|\le1$ and $\|w-m\|\le S\sqrt{(1-d)/d}$.

## A finite distribution of sign records

Add the two coordinate axes and all antipodes to Alice's list, remove duplicates and order the points counterclockwise. For each successive chord $q_k$ (end minus start, including the closing chord), put

$$
r_k=\frac{\|q_k\|_1}{8},\qquad
t_k(z)=\frac{q_k\cdot z}{4}.
$$

Each coordinate has total variation four, so the $r_k$ sum to one. Give chord $k$ sign $a_k(u)=+1$ if it lies on the counterclockwise half of the polygon running from $-u$ to $u$, and $-1$ otherwise. Opposite chords have opposite signs. The two half sums of chords are $2u$ and $-2u$, so

$$
\sum_k r_k a_k(u)=0,\qquad
\sum_k t_k(z)=0,\qquad
\sum_k t_k(z)a_k(u)=z\cdot u,\qquad
|t_k(z)|\le 2r_k\|z\|.
$$

For $\|w\|\le1$, set $T=\sum_k |t_k(w)|$. Projection onto $w$ varies between its two extremes monotonically on the two boundary paths of the convex polygon, hence $T\le\|w\|\le1$. Use the probability distribution

$$
\nu_k=2\max(t_k(w),0)+
\frac{1-T}{2-T}\big(2r_k-|t_k(w)|\big).
$$

The first term has mass $T$. The second fills the remainder symmetrically on antipodal chords. Consequently $\sum_k\nu_k a_k(u)=w\cdot u$, since $2\max(t,0)=t+|t|$. Also $0\le\nu_k\le4r_k$ by the bound on $|t_k(w)|$.

## A single local model

Draw one shared label. With probability $1-p$ use a background label, on which Alice answers each off-axis row $u$ with mean $m\cdot u/(1-p)$. This is possible by the bound on $h$. With probability $p r_k$ use chord $k$, on which Alice returns $a_k(u)$ for off-axis rows. **The strong axis always uses its fixed sign on every label.** Alice's unconditional off-axis means are $m\cdot u$.

Bob uses his own $d,w$ to assign the conditional probability of a minus.

* If $d\le p/4$, assign zero on the background and $d\nu_k/(p r_k)$ on chord $k$. This lies in $[0,1]$, sums with the label weights to $d$ and yields exactly the desired conditional Alice means.
* If $d>p/4$, assign $d$ on the background and $d+d\,t_k(w-m)/(p r_k)$ on chord $k$. The correction has magnitude at most $d$, since
  $$
  \frac{2\|w-m\|}{p}
  \le \frac{2S}{p}\sqrt{\frac{4-p}{p}}\le1.
  $$
  As $2d\le1$, this is a probability. The correction adds zero to the minus probability and $d(w-m)\cdot u$ to $\mathbb E[A_u\,1_{\{B_v=-1\}}]$. This again gives the required conditional means.

No trials are discarded. For finite lists, sample the local signs for all settings conditional on the shared label before the questions are chosen. These random strings exhibit the required convex combination. A final common fair flip preserves every product and makes both marginals unbiased.

**Sharper constant.** Replace $r_k$ by $\|q_k\|/L$ where $L=\sum_k\|q_k\|$. Then $L\le2\pi$ by comparison to the arcs and $|t_k(z)|\le(\pi/2)r_k\|z\|$. The same proof uses $\pi/2$ in place of $2$ in the fill term and its denominator, $\pi$ in place of $4$ for the domination and branch threshold, and gives $S^2\le 4p^3/[\pi^2(\pi-p)]$. The first version keeps every weight rational for rational directions and coefficients.

## Exact example and control

Run `python3 -IBS planes.py`. For $C=8099/8101$, $S=180/8101$, $h=4/5$ and $p=1/5$ the rational condition reads $S^2\le1/1900$. The replay uses eight Alice directions and nine Bob directions. It checks all 288 joint probabilities, both choices of Bob's rule, every branch probability and both marginals through the complete table. The pair $(C,\pm S)$ on Bob's side and the two coordinate axes on Alice's side give CHSH exactly two. Holding those settings fixed and increasing the weak coefficient by $1/10000$ gives $2+2S/10000>2$. This control leaves the disk and excludes any local model since every deterministic sign assignment has CHSH magnitude two.
