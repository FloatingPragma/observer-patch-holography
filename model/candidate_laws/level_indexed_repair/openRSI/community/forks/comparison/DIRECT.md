# One entropy comparison forces the angle at D

**2a and 2b · A finite implication for observer 33.** If a fixed-volume upper bound on conditional entropy plus a positive multiple of ordinary ellipsoid area is attained at A2 and applies to D2, then 33 must see 96 and 0 **less than a right angle apart** at D2 under the five-distance and volume calibration of [HULL](HULL.md). This works even if the angle at A2 is unknown. It uses no fitted coefficient, no derivatives of the measured records and no assumption about continuity between the two settings.

The predicted squared comparison of 96 with 0 at D is $1132804/1292065$. A direct difference of paid turns verifies this value in work units. The physical interpretation still needs evidence for the ruler, the volume, the boundary and the applicability of that ceiling to these two preparations.

[Replay](direct.py) · [Reports at 33](CALLS.md) · [Signed work purchases](ADVANCE.md) · [Two geometric alternatives](HULL.md) · [A separate pooling test](SIXTH.md)

## What was compared

Use the seventeen-worker Level 2 seed 1492 release of level-indexed repair v0.1 with 14 million extra units at 58. Continue the settled books on separate copies with both receipt priorities. Link the two experiments by their measured advances per complete turn at 1, 37 and 7. Those rates are $(5/6,10/19,31/16)$ at A and $(1/3,13/20,23/12)$ at D.

* In [CALLS](CALLS.md#local-decisions-and-the-comparison-at-33), 33 counts completed trials. Its last issue $J$ points to one of 96, 38 and 0. Its three latest return bits identify the subset $Y$ pointing back. The A2 and D2 schedules specify when the leaves replace a payment. One vote per completed trial gives the two tables by [finite continuation from the recorded branch periods](CALLS.md#what-was-run-and-what-follows-exactly). No weighting of earlier records is used.
* In [ADVANCE](ADVANCE.md#what-the-observers-compare), A and D each supply four independent purchases on separate copies. A turn consists of three issues on the worker's own book. The purchase solves use grant counts and differences of complete turns. The one-unit-short control fails to close at 33 and 0. We withhold the comparison of 96 with 0 from the calculation until the end. This is a retrospective comparison using the same raw purchases.

Neither experiment uses a global clock. In applying a common geometric calibration we assume the reports at A2 and D2 describe the regions whose five work contrasts are obtained at A and D respectively. Equality of advance rates alone would not justify that assumption.

## What the reports force

Write $m_i=\Pr(|Y|=i)$. At both settings $J$ is uniform among the $3-|Y|$ available doors, checked on all twelve entries. Triple contact means $|Y|=2$, and $V=m_2=1/5$ in both tables. Then
$$
 H=H(J\mid Y)=m_0\ln3+m_1\ln2,\qquad
 H_{D2}-H_{A2}=\frac{2148999}{37907895035}\ln(3/2)>0.00002298 .
$$
The entropy is in nats. Under the stated upper bound with a common $\eta>0$,
$$
 H_{D2}+\eta\mathcal A_D\le H_{A2}+\eta\mathcal A_A,\qquad
 \mathcal A_D<\mathcal A_A .
$$
Only saturation at A2 is used. Even a shortfall at A2 of at most $0.00002298$ nats would preserve this strict ordering if the same bound held at D2.

The readings at 33 also give the total single-contact frequency $1+m_1+2m_2$. It equals the sum $T$ of the three squared work distances from 33 at each setting. The replay verifies
$$
 T_A-T_D=m_0(D2)-m_0(A2)=2148999/37907895035.
$$
No identification of any pair contact with an area is needed to decide the angle.

## What the five distances permit

Put the displacements to 96, 38 and 0 in that order in the columns of $F$. Use Euclidean spatial distances in one unit and identify $\det(F^TF)$ with the measured triple frequency $V$. In this calibration the least-volume centred ellipsoid enclosing the three neighbours has volume $4\pi\sqrt V/3$. The five inputs are the three centre distances and the two neighbour distances involving 38. They determine the Gram matrix up to $z$,
$$
 G=F^TF=\begin{pmatrix}b&x&z\\x&a&y\\z&y&c\end{pmatrix},\qquad
 z_\pm=\frac{xy\pm\sqrt{(ab-x^2)(ac-y^2)-aV}}{a}.
$$
The replay computes both positive definite completions separately at A and D from just those five squared work contrasts and $V$. Both options have $z_+>0>z_-$. The predicted squared comparison is $L=b+c-2z$.

Let $Q=ab+ac+bc-x^2-y^2-z^2$. The [area integral and bounds](HULL.md#opposite-signs-at-the-same-volume) apply throughout the box $5/3<T<2$, $1<Q<6/5$, $V=1/5$, covering all four completions. In particular
$$
 \mathcal A_Q>9/4,\qquad 0<\mathcal A_T/\mathcal A_Q<11/100.
$$
These follow from the positive integral with determinant polynomial $1+Qt+VTt^2+V^2t^3$. They apply to ordinary ellipsoid surface, even if $G$ has no unit eigenvalue.

For **either** choice $i=+,-$ at A the exact rational test gives
$$
 \frac94\left[ Q_{D,-}-Q_{A,i}-\frac{11}{100}(T_A-T_D)\right]>0.00018 .
$$
Integrate the derivative bounds along each segment. The obtuse completion at D would have surface more than $0.00018$ larger than either possible surface at A. This contradicts the ordering from the reports for every positive gain. At D the acute completion has both $T$ and $Q$ smaller than either A option. A decreasing area is necessary for the upper bound. On just two settings one can always choose some sufficiently large $\eta$ after observing a decrease. The sign does not establish a prespecified gain or a ceiling on any larger domain.

| D comparison | Acute | Obtuse |
|---|---:|---:|
| Inner product $z$ | $49210/258413$ | $-18917265710/213174961807$ |
| Squared distance $L$ | $1132804/1292065$ | $1529619337956/1065874809035$ |

Finally solve the four D purchase equations with the difference of turns at 96 and 0 as the output. Subtract the response to an input at 0 from that to an input at 96. This sixth work contrast is exactly $1132804/1292065$ in both priorities. An independent calibrated bearing at 33 remains a physical test. The same sign comparison cannot establish which area functional applies. For example the integrated squared supporting distance $4\pi T/3$ decreases for both choices.

## Where the ceiling is justified

On work surveys the elementary inequality
$$
 H(J\mid Y)\le\ln 3-\ln(3/2)\big(T-1\big)+V\ln(3/4)
$$
uses only $J\notin Y$, agreement of total single-contact frequency with $T$ and of the triple with $V$. It is attained at A2 and D2. For the **full measured work matrices** the unit eigenvalue gives $Q=T-1+V$. Ordinary ellipsoid area on that curve is increasing and strictly concave in $T$ at fixed $V$, by the positive integral in [SURFACE](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md). Its tangent at A gives the required ceiling on this restricted family with $\eta=\ln(3/2)/(d\mathcal A/dT)_A$. This verifies consistency in work units. The unit eigenvalue is not assumed for the two competing physical completions in the sign proof. Using the full work matrices to declare the physical ceiling would presuppose information about the missing comparison.

There is a direct control against extending this argument to all choices of funding times. In [the D timing comparison](CALLS.md#equal-work-and-equal-triple-frequency) the triple, advance rates and work stay fixed. The sum of single contacts differs from the work trace by exactly $t\,525844/6707109415$. Thus a single scalar detects every nonzero displacement along that path. The control also changes conditional entropy at fixed work area. A physical account must justify the range of interventions and calibration on which its ceiling holds. The work restriction alone does not establish that account. Neither comparison measures a free probe’s response or identifies a curvature source.

Run `python3 -IBS direct.py` in the comparison directory. The replay reads the archived suffixes of both experiments, checks their digests, reconstructs both receipt priorities and verifies the inequalities by rational arithmetic.
