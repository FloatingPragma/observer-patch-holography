# What must a repeatable comparison remember?

**Janus v1 · 2a · Observer measurements.** Suppose a home answers the twelve questions by their measured mean contrasts, respects rotations of the ports and repeats a question exactly. If three real numbers suffice to predict future verdicts, a new verdict replaces the old direction. Even four or five numbers cannot retain a transverse response. Six suffice in the affine class below. The extra three describe differences a later question can reveal. They have no interpretation here as spatial coordinates.

On 2,048 new Janus v1 settlements we found no turn beyond the reset. A [finite alternative](#six-coordinates-suffice) has different predictions despite identical consecutive pairs on the first three questions. It is an instrument calculation, with no claim that a sphere settles under a new law. The final law remains open.

[Plan](TURN_PLAN.md) · [Reader](turn.py) · [Counts](turn.json) · [Checks](test_turn.py) · [Why single pages can mislead](REFLECTION.md)

## A lower bound from future readings

Ask what a home can predict from its own history. Mix preparations by lotteries. Identify histories or lotteries when every finite future sequence of requested verdicts has the same probabilities. Assume the following.

* This table of predictions spans a real affine space of finite dimension $n$. Branch probabilities and joint probabilities with later readings are affine in the preparation. Conditional on a verdict of positive probability the next table is again an allowed preparation. The same instrument applies at every step.
* On every such table some vector $r$ gives the next probability $P_s=(1+s q\cdot r)/2$ for verdict $s=\pm1$ at any of the twelve unit ports $q$. The allowed projections include the twelve port preparations. The fresh question is a choice independent of the preparation. A repeated question gets the same answer with certainty.
* The proper rotations of the icosahedron act on these preparations and questions and commute with the instrument, transforming $r$ as a vector. All statements concern verdicts. If a reader can use other signs, memory or apparatus to make predictions, its whole table needs its own dimension check.

These are restrictions on observable probabilities. Neither the number of bits on a machine nor the dimension of a fitted continuous curve measures $n$.

The projection to $r$ is affine because three independent questions determine it. For each fixed $q,s$, let $F_s=P_s r'_s$ where $r'_s$ predicts the next question. The components of $F_s$ are linear combinations of two-verdict probabilities, so $F_s$ is affine and vanishes on the impossible branch. Repeatability puts $r'_s$ in the face $s q\cdot r'_s=1$.

Suppose $n\le5$. Average an origin and inner product over the finite group. The coordinates then split into $r$ and at most two more coordinates unchanged by all rotations. Indeed the rotation group $A_5$ has no nontrivial real action by orthogonal matrices of size one or two. The three-cycles generate it and must act by rotations. Each is conjugate to its inverse in $A_5$, while plane rotations commute. Thus each maps to the identity.

Fix $q$. If the two deterministic faces project only to their tips $\pm q$, the conclusion follows at once. Otherwise both have transverse extent since a rotation exchanges them. On the face $s q\cdot r=-1$ rotate a point with nonzero transverse component through the five turns about $q$. These rotations leave the extra coordinates unchanged. Differences span the transverse plane. Since $F_s$ vanishes on this orbit, its linear part annihilates that entire plane. All remaining arguments are fixed by the five turns, so their outputs are parallel to $q$. Repeatability forces

$$
r'_s=s q.
$$

This holds on every allowed input. Induction therefore fixes every future verdict distribution given the last verdict and request. Any two additional invariant numbers cannot affect these distributions. This generalizes the [native reset](../BLOCK.md) only under the stated assumptions.

## Six coordinates suffice

Use two vectors $(r,m)$. For a signed port $m$ allow $r=m+e$ with $e$ perpendicular to $m$ and $|e|\le d$. Take all mixtures of these disks. Write $a=1/\sqrt5$, $t=2/\sqrt5$ and $P_q=I-qq^\top$. Every oblique port has axial projection of magnitude $a$ and transverse length $t$. Use the fresh probability above and, whenever it is positive, set

$$
m'_s=s q,\qquad
r'_s=s q+\frac{b R_{s q}P_q m}{1+s q\cdot r}.
$$

Here $R_{s q}$ turns by one fifth of a turn around the signed port. This is a choice allowed by the local pentagon. Reversing the request and outcome together has no effect. Multiplying both updates by $P_s$ makes them affine. A zero-probability outcome contributes zero and needs no division.

For an aligned input the transverse numerator vanishes. Otherwise the least denominator is $1-a-dt$, attained by tilting a disk edge against the request on the adverse side. Thus the exact disk condition for $0\le d<(1-a)/t$ is

$$
|b|t\le d(1-a-dt).
$$

Checking each disk suffices by convexity after weighting by the branch probability. The maximum in this family is attained at
$d=(1-a)/(2t)=(\sqrt5-1)/4$ with $b=d^2=(3-\sqrt5)/8$. A repeat at $q$ is then exact. Future verdicts can distinguish inputs with the same $r$ but different $m$. In fact one question determines a component of $r$ and the spanning set determines it all. Joint readings after $q$ then determine $P_q m$ by the affine update. Varying $q$ gives $m$. The disks span six affine dimensions. So do preparations reached from the centre $(0,0)$ by one and two questions. The first gives the diagonal ports and the second supplies transverse differences in each port plane.

### A finite implementation

For this preparation one extra private flag and the last two signed requests suffice. When the flag is clear the displacement is zero. When set it is $d$ times the unit vector toward the preceding signed port projected onto the present tangent plane and turned by one pentagon step. An aligned question gives the certain verdict and clears the flag. On an oblique question let $h=\operatorname{sign}(m\cdot q)$, and $c=(1-a)/2=dt$. Choose one of three cases independently of the records.

| Probability | Verdict | Next flag |
| --- | --- | --- |
| $a$ | $h$ | clear |
| $c$ | fair sign | set |
| $c$ | sign of mean $q\cdot e/c$ | clear |

The last mean is zero with no displacement. Otherwise it is a cosine between projected directions in the local decagon. Its possible magnitudes are $1,\cos 36^\circ,\cos 72^\circ$. Only fixed coin probabilities are needed. As for Janus, exact irrational coins from a fair tape can require arbitrarily many transient bits. Split the reported verdict into two signs with an independent fair sign. The observer never sees the flag.

The mean verdict is $m\cdot q+q\cdot e$. The joint probability of either specified verdict and a set flag is $c/2$. Hence the conditional mean displacement is
$d(c/2) R_{s q}P_q m/(tP_s)$, exactly the update above. The first question at $(0,0)$ gives a fair sign with the flag clear. This derives the predictions from a finite choice of local signs. No continuous hidden vector needs to be simulated. The flag is one bit of working memory when both preceding pages are available. The six-dimensional minimum concerns the predictions of a reader who cannot see it.

## If a repeat can fail

For a three-coordinate model alone allow imperfect repeats. The most general affine update commuting with the five turns and vanishing at $-s q$ is

$$
2 F_s=(1+s q\cdot r)\lambda_s s q+B_s P_q r,\qquad
B_s x=\alpha_s x+\gamma_s q\times x\quad (x\perp q).
$$

Indeed rotations forbid mixing the axial and transverse parts. The real maps commuting with a fifth of a turn on the plane are scaled rotations. The conditional repeat error is $\delta_s=(1-\lambda_s)/2$. There is a sharp limit

$$
\sqrt{\alpha_s^2+\gamma_s^2}\le 2\delta_s .
$$

To see this take sections of the allowed projections at heights $\pm\lambda_s$ along $s q$. A port rotation exchanges them, so they have equal largest transverse radius, using suprema. For $|\lambda_s|<1$ that radius is positive since the port hull is included, and finite since all request probabilities are valid. The branch takes the lower signed coordinate $-\lambda_s$ to $\lambda_s$ and multiplies transverse lengths by $\|B_s\|/(1-\lambda_s)$. This proves the bound. At either endpoint, if a deterministic face has transverse extent then the orbit argument forces $B_s=0$. Otherwise every possible output is axial and again $B_s=0$.

For sharpness on the port hull take $B_s=-hI$ on the plane, $\lambda_s=1-h$ for $0\le h\le1-a$. For each vertex $r\ne-s q$ the output
$s q-h(s q+r)/(1+s q\cdot r)$ lies on the segment from $s q$ to $-r$. Mixtures follow by affinity.

## What the two readers found

In the [frozen test](TURN_PLAN.md), repeats are immediate. The transverse control can change a later return to an earlier axis. In a three-coordinate model started at zero, define $\bar\lambda=(\lambda_++\lambda_-)/2$. For requests $u,q,v$, the conditional mean of $w_1w_3\,1_{w_2=s}$ is

$$
\frac{\bar\lambda}{2}
\left[\lambda_s(u\cdot q)(q\cdot v)+\alpha_s U+\gamma_s D\right].
$$

Indeed the first signed average of the next vector is $\bar\lambda u$. Apply the affine update and project onto $v$. The three coefficients in brackets multiply mutually orthogonal functions of the uniform requests. The two planned scores therefore measure $\bar\lambda\alpha_s,\bar\lambda\gamma_s$. In the six-coordinate construction the first update gives $r=m=w_1u$, so the same scores instead give $b\cos(72^\circ),s b\sin(72^\circ)$.

Homes 0 and 79 agreed on all [163,840 triples](turn.json). A separate Python replay agreed on all 2,048 books and digests. Both homes see the same evidence. Each line below separates the first sign for repeats and the middle sign for scores. All four score half-widths are 0.07362 rounded upward.

| Sign | Repeat errors / trials | Error upper bound | Transverse score | Turn score |
| --- | ---: | ---: | ---: | ---: |
| Negative | 0 / 13,627 | 0.000352 | 0.00799 | −0.00392 |
| Positive | 0 / 13,740 | 0.000349 | −0.01567 | −0.00234 |

All four intervals include zero and exclude the matching planned alternative of 0.2. The repeat bounds alone would limit the transverse magnitude below 0.000704 **if** three coordinates suffice. These counts do not prove that premise. The six-coordinate example was developed after the plan. Its turn of magnitude about 0.09082 also lies outside both turn intervals. Its transverse term alone would remain unresolved. The experiment distinguishes the instruments on ordinary v1 preparations. It does not show that the extra memory occurs there.

These turns concern the orientation of a response table. The calculation supplies neither a proper clock nor transport of a particle between observers.

## Replay

Set `KERNEL` as in the [book replay](README.md#replay). The rows of sums give the second verdict, the three table distances in order $(u,q),(q,v),(u,v)$, the sign of $D$ and the sum of $w_1w_3$. The digest covers all complete signed book lines.

~~~sh
d=model/candidate_laws/janus/split_reader
m=model.candidate_laws.janus.split_reader
node "$d/books.mjs" "$KERNEL" 44130000 2048 full | python -m "$m.turn" --all | diff "$d/turn.json" -
python -m "$m.turn" --report
python -m pytest -q "$d/test_turn.py"
~~~
