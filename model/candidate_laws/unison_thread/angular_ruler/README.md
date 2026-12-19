# A statistical ruler in the measured openings

**Two Thread observers can recover the directional sign law in
the spacetime paper with one specified binary question.** It uses
the actual pair of offers at edge 0–3 and a measured vector from
the same opening. The raw sign of a projection fails a necessary
check on two of the three starts. The distinction matters because
different questions on these records give different geometries
of statistical distinguishability.

This is a proposed instrument on Unison Thread. Physical length,
an optical identification and a final repair law are open.
The [one-pencil test](OPTICAL.md) bounds how far this interpretation
can be taken on the present histories.

[First design](PLAN.md) · [Results](results.json) ·
[Fixed-question follow-up](BLIND_PLAN.md) · [Results](blind.json)
· [Finite algebra](Ruler.lean) · [Replay](REPLAY.md)

## 2a · A question with no preparation input

Use the ordinary L3 [Compass histories](../compass/LATE.md).
Receiver 0 and receiver 1279 have the same active reports at
their separate seals. Count each opening once. Start with the
opening after close 22 and include the final active write. One
active write on each origin clock is $\pi/(6\log 3)$.
The calculation is available at seal. There is no claim that
the reports from other homes have reached 0 at their original
labels. The [local forecast example](../paired_clock/LOCAL.md)
shows why this distinction matters.

Let $Y$ be the three projections of edge averages onto the first
nonconstant orthonormal graph gradients. Pick the smallest-numbered
neighbour of 0, which is 3 on all three spheres. Let $l,h$ be
their recorded offers on that edge, ordered by address. For **any
unit question direction** $d$, [answer yes](blind.py) if

$$
 d\cdot Y/\|Y\|>\operatorname{erf}\big((l-h)/\sqrt{24}\big).
$$

No seed, extra draw, initial load, expected signal or later reading
enters this fixed question. It is a supplied operation on the
observer's data. The implementation verifies the offer ordering
at each opening against the [recorded winning side](../ranging/packet.py).
These bits are distinct from the hand signs taken during repair.

### Why the directional law follows

The [ordinary instrument](../../unison_shuttle/law.py) records
two independent errors of variance six around the same centre at
an edge. Assume the stated fresh Gaussian calibration. Before the
opening the centres may be arbitrary. The difference divided by
$\sqrt{12}$ is a standard normal independent of **all** the averages
in this opening. Orthogonal projection gives
$Y=\mu+\sqrt{3}\,Z$ with $Z$ a standard three-normal. Consequently
the threshold is uniform on $[-1,1]$ independently of $Y$.
The probability that it falls below a number $p$ in this interval
is $(1+p)/2$. The [signed mean](Ruler.lean) given $Y$ is therefore
$d\cdot Y/\|Y\|$. Integrating,

$$
 \Pr(+\mid d,\mu)=\tfrac12(1+d\cdot u),\qquad
 u=E[Y/\|Y\|]=f(s)\,\widehat\mu,\quad s=\|\mu\|/\sqrt3,
$$

$$
 f(s)=(1-s^{-2})\operatorname{erf}(s/\sqrt2)
       +\sqrt{2/\pi}\,e^{-s^2/2}/s,\qquad f(0)=0 .
$$

To obtain the formula, orient the first axis along $\mu$ and
differentiate $E\|Z+se_1\|$ in $s$. The derivative is bounded
in absolute value by one inside the expectation. In spherical
coordinates the radial density at $r>0$ is
$r[e^{-(r-s)^2/2}-e^{-(r+s)^2/2}]/(s\sqrt{2\pi})$.
Its mean is $(s+1/s)\operatorname{erf}(s/\sqrt2)+
\sqrt{2/\pi}\,e^{-s^2/2}$. Differentiating gives $f$.
It increases strictly from zero to one in the limit. For each
fixed transverse component of positive norm the first component
of the normalized vector increases strictly in $s$.

These are **one-question marginal probabilities** for the
always-answered case $q=1$ of the paper's sign formula.
Answers to several questions on the same opening share the same
threshold and vector. A joint quantum instrument, complementary
outcomes on reversal and independent trials at a fixed setting
do not follow. In particular, the instrument admits a classical
explanation by the measured Gaussian averages.

## 2a · The calibration and a control that fails

The conditional mean prediction $X$ is the change of load from
initialization through the preceding close projected onto the
three [dipole columns](../compass/diamond.py) with the stated
gain. For the tests set $\mu=X$. Neither the statistical sign
identity nor a fixed axis in the second reader needs that prediction.

At each eligible label set $n=\widehat X$ and let $v$ be the
normalized component perpendicular to $n$ of the first template.
Use $a,b=(n\pm\sqrt3\,v)/2$, so both are unit directions and
$a+b=n$. The reference at 22 itself is collinear and is the
only excluded label on each start. The directions use preceding
loads only. Write $S=A_a+A_b-A_n$ for three signed answers on the
same vector. Any conditional linear response has $E[S]=0$,
even if the unknown polarization changes at every opening.

* **Raw** asks whether $d\cdot Y>0$. Here $S$ can only be
  $-1$ or $1$ because the projection on $n$ is the sum of the
  other two. The calibrated Gaussian prediction for its mean is
  $b_s=2\operatorname{erf}(s/(2\sqrt2))-\operatorname{erf}(s/\sqrt2)$.
* **Residual** was the [first calculation](collect.py). Replace
  the standardized offer difference in the threshold by a normal
  residual orthogonal to all three measured columns. If $G$ is
  the matrix of those columns, $g$ the incidence vector at 0,
  $M$ the edge averages, $k=G^\top g$ and $c$ the measured change
  of load at 0, use
  $(g^\top M-c-k^\top(Y-X))/\sqrt{3(3-k^\top k)}$.
  Under the unit gain calibration $E[g^\top M]=c$, and
  $G^\top(g-Gk)=0$. This operation uses the preparation.
* **Pair** is the [fixed question above](blind.py), introduced
  afterwards to remove the preparation input. It uses the original
  offers, including their measured order. It has no residual
  subtraction. The relative weight of the dipole signal in the
  question remains an instrument choice.

For Raw, accumulate $\log(1+b_sS)$. For Residual and Pair use
$\log(1+b_sS/3)$ since $|S|$ can be 3. Separately test whether
the answer at $n$ has conditional mean zero by accumulating
$\log(1+f(s)A_n)$. Each factor before taking logs has conditional
expectation one under its tested null by [linearity](Ruler.lean).
Thus the product has expectation at most one at stopping. This
requires the null conditioned on the past and predictable choice
of direction and weight. It gives no permission to condition on
the future repair trajectory. The offer difference can influence
later transfers. Only the past and the fact that the next
opening is to occur are used before that opening's factor.

The first three columns of scores use the threshold $\log900=6.8024$
for nine tests. Pair uses $\log600=6.3969$ for six follow-up
tests. These are separate nominal 0.01 bounds under the stated
nulls for fixed designs. These records have been used before.
The follow-up reuses the same vectors. There is no independent
replication or project-wide search correction.

| L3 start | Eligible | Raw linear | Residual linear | Residual fair | Pair linear | Pair fair |
|---|---:|---:|---:|---:|---:|---:|
| 1573001 | 599 | 50.38 | −10.68 | 154.89 | −21.63 | 185.73 |
| 1573002 | 52 | 4.12 | −0.31 | 20.68 | 0.13 | 10.54 |
| 1573003 | 1,377 | 552.16 | −193.38 | 689.94 | −226.75 | 628.84 |

Both calibrated questions reject the fair-answer null in the chosen
direction. Neither linearity control rejects them. Raw fails on
1573001 and 1573003. For Pair the positive counts were 508, 42 and
1,290 against 511.53, 43.61 and 1,307.75 predicted. The longest
start is **2.21 nominal standard errors low** on that count.
This comparison is descriptive. A failed rejection does not prove
the forecast. The formula above uses the instrument assumptions.

## 2b · What geometry has actually been obtained?

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
proposition *The ruler*, takes the largest Fisher information of
one directional question and assigns a length scale $L$. For this
particular reported bit the information in a step $du$ is
$(d\cdot du)^2/[1-(d\cdot u)^2]$. Maximizing over unit $d$ by
Cauchy–Schwarz with metric $I-uu^\top$ gives

$$
 d\ell^2=L^2\left[\frac{f'(s)^2}{1-f(s)^2}ds^2+
                    f(s)^2d\Omega^2\right].
$$

Thus $\chi=\arcsin f(s)$ gives the round statistical hemisphere
on the **continuous Gaussian family**. The measured launches only
sample finitely many templates. Arbitrarily neighbouring preparations,
the paper's six-home experiment, and a physical identification of
the fitted coordinates have not been demonstrated.

The same calibration for the **whole measured vector** $Y$
gives $L^2(ds^2+s^2d\Omega^2)$ by differentiating its Gaussian
log likelihood. Its geometry of distinguishability is flat.
The ratio of angular coefficients is $f(s)^2/s^2$, varying from
$8/(9\pi)$ at the centre in the limit to zero at large signal.
A constant calibration cannot remove that difference.
This is a concrete ambiguity even before the [optical
comparison](OPTICAL.md). The observers need an independent reason
to use one of these questions as a physical ruler. A physical
area change cannot be inferred by using the same dipole to
define both the source and the statistical area.
