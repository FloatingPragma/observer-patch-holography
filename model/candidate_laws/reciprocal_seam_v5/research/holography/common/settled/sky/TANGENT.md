# A fixed receiver that follows the moving preparation

[Plan](TANGENT_PLAN.md) · [Single-trial code](tangent.py) · [Raw counts](tangent.json) · [Checks](test_tangent.py) · [Formalization](Tangent.lean) · [Matched detector](STATIONARITY.md)

## 2a · Why change the test?

The earlier [two-letter echo](../echoport/README.md) has a known failure as a moving-radius detector. Its acceptance on the AC input is $r_{\rm word}^2 I$. With the word 01 fixed, the [crossed test](../skystress/SORTER.md) moves the received Z contrast from $3/4$ to $7/8$. The echo stays at $9/32$ per primary for $q=1/2$. With the second word it instead reads $49/128$ at **both** stops. Matching the word gives the area formula but requires calibration at each radius.

Here the reader stays fixed. It uses one sharp AC sign or the BD blank per primary. Additional fair local comparisons supply the routing and exterior words. On the same [Level 202 World opening](METRIC.md), R (1600534550) can predict the **first derivative** with no new aperture setting. This is a construction of an instrument. The calibration below was chosen to realize the derivative. The underlying law has yet to select this instrument as a physical region.

## The finite protocol

Set $q_0=1/2$ and $u_0=(0,0,3/4)$. Write $u=(x,y,z)$ for the three conditional signed means on the calibrated axes. The incoming record has probabilities $1-q$, $q(1+z)/2$, $q(1-z)/2$ for blank, A and C. These designate all BD outcomes, the positive Z outcome and the negative Z outcome. The controller looks at only this one record. In particular it gets no launch tag and no value of $r$ or $q$.

Park the sharply located stock at D by full exchanges to clear C. As in [the first receiver](report.py), U = 1600534729 supplies a fair bit by a single UC turn and a sharp check. Restore U by a swap on each displacement. Use five independent fair bits to draw one of 32 addresses. The table gives the number of addresses sent to **each** visible bin in a group and the number $m$ of possible exterior answers given that bin.

| R bin | Count | $m$ | Blank | A | C |
|---|---:|---:|---:|---:|---:|
| 0–3 | 4 | 8 | 1 | 8 | 0 |
| 4–5 | 2 | 8 | 8 | 0 | 0 |
| 6–8 | 3 | 2 | 2 | 0 | 0 |
| 9–12 | 4 | 1 | 0 | 0 | 8 |
| 13–18 | 6 | 1 | 1 | 0 | 0 |

Write $\log_2 m$ additional independent fair bits outside. Send only the five binary digits of the bin to R. R receives ten local engagements with a reset after each digit. With no access to timing or to private decisions R discriminates 19 ensemble outcomes. The designated joint report contains exactly 64 possible (bin, exterior answer) pairs. Each primary is counted once, with at most eight fair draws after the source read. The initial stock, controller, isolation, restricted disclosure, agreed axes and routing table are supplied. The private address history is excluded from this particular pair of registers. It is no bound on what all observers could learn.

## 2b · Exact first-order result

Let $P_i$ be R's bin probabilities. Write $S=-\sum P_i\ln P_i$ and $C=\sum P_i\ln m_i$. This is the [OPH direct sum](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) with zero block entropies, all bin entropy retained and the displayed multiplicities. At the reference the three incoming weights are $(8,7,1)/16$. Column arithmetic gives $P_i^0=m_i/64$. Therefore
$$
 S+C=\ln64-D_{\rm KL}(P\Vert P^0).
$$
In bits the mean exterior capacities conditional on blank, A and C are respectively $33/16,3,0$. For the [independent angular area](METRIC.md) $A=4\pi L^2q|u|^2$, these imply
$$
 \frac{C}{\ln2}=\frac{33}{16}+q(3z/2-9/16),\qquad
 \frac{A}{4\pi L^2}-\left(\frac{C}{\ln2}-\frac{33}{16}\right)=q|u-u_0|^2 .
$$
Thus the **variable part** of the exterior budget has an upper bound tight at the reference. The offset $33/16$ is the independently enumerated mean of the blank column. The table deliberately implements the supporting affine function of $q|u|^2$ in coordinates $(q,qu)$. It is not an absolute physical capacity bound. The slack and the relative entropy both have zero differential at the reference, so
$$
 \delta S + \frac{\ln2}{4\pi L^2}\delta A=0.
$$
This holds for arbitrary differentiable variations about this point, in particular for the matched-volume tangent. It works with one fixed detector on independent trials even when only the **input** changes. The [other method with buffered signs](../skytriple/README.md) instead obtains a quadratic polar response over a range with a different block budget. Its sliding version shows why checking marginals alone would not suffice for correlated trials.

**Minimality in this class.** For any fixed stochastic processor of the blank and a single Z sign with expected log multiplicities $c_0,c_+,c_-$ in bits, the derivative with respect to $z$ at the reference is $q_0(c_+-c_-)/2$. Matching $2q_0z_0$ requires $c_+-c_-=3$. Hence some outcome must admit at least eight completions. The table attains this lower bound on the largest hidden word. This gives no minimum for the number of visible bins or for other instruments.

## Held comparisons

All entries below are in bits relative to the $q=1/2,\ z=3/4$ reference. Read the angular column as $\Delta A/(4\pi L^2)$. The last column subtracts the two independently sampled exterior averages, using $2^{25}$ simulated trials per row. The [receipt](tangent.json) preserves the 19 public counts and the 64 private counts.

| Change from the reference | Angular | Exact exterior | Slack | Sampled exterior change |
|---|---:|---:|---:|---:|
| $z=7/8$ | $13/128$ | $3/32$ | $1/128$ | +0.093694 |
| $z=19/32$ | $-215/2048$ | $-15/128$ | $25/2048$ | −0.117574 |
| $x=1/16$ | $1/512$ | 0 | $1/512$ | +0.000017 |
| $q=3/8$ | $-9/128$ | $-9/128$ | 0 | −0.070702 |

A design-based bound for each independent mean follows from the range $[0,3]$. For five means simultaneously, error $0.002$ has failure probability at most $10\exp[-2(2^{25})(0.002)^2/9]<1.2\times10^{-12}$ under the simulation sampling model. The difference bound is $0.004$. The small off-axis slack is an exact structural prediction.

**Control that agrees at the reference.** Pool A and C with weights 7/8 and 1/8 before routing. This keeps all 19 reference probabilities. It also keeps the admission derivative with $u$ fixed. It loses the angular response to a moved input. For the same fixed-volume change in $p=1-q$ the pooled entropy slope is $0.194948$ versus the required $0.067145$ nats. Reversibly [recovering the hidden launch flag](../skystress/SORTER.md) enlarges the available comparison and changes the volume test. Neither the routing nor the decision to hide that flag is forced by the primary.

## A first variation can be a saddle

The [entanglement equilibrium argument](https://arxiv.org/abs/1505.04753) distinguishes a first-order stationarity condition from a local maximum. There is an explicit difference here. In nats put $J=S+(\ln2)q|u|^2$ and write $m=qu$. The probabilities of any fixed one-copy measurement followed by a stochastic report are affine in $(q,m)$ on this family. At an interior point stationary in **all** directions, terms proportional to path acceleration vanish in these coordinates. Twice differentiating gives
$$
 J''=2(\ln2)q|\dot u|^2-\sum_i\dot P_i^2/P_i .
$$
Only bins of positive reference probability are needed. The second term is the classical Fisher information of that one fixed report.

* **Transverse.** Rotate the input relative to a fixed analyzer at fixed $q,|u|$. Both area and volume stay fixed. For $\dot u$ perpendicular to $u$ the sum is at most $q|\dot u|^2$. For a binary axis this follows from the [directional bound](METRIC.md), and stochastic pooling cannot increase it by Cauchy–Schwarz. For general two-level effects, write each conditional probability $w_i(1+n_i\cdot u)$ with $|n_i|\le1$, $\sum w_i=1$, $\sum w_i n_i=0$. For unit transverse $v$, $(n_i\cdot v)^2\le1-(n_i\cdot u)^2$. Divide by $1+n_i\cdot u$ and sum. Revealing blanks gives the prefactor $q$. Thus $J''\ge(2\ln 2-1)q|\dot u|^2>0$ for nonzero physical rotation in this class. For the Z-only instrument $\dot P=0$ on this tangent. Rotating the apparatus and the input together would be a change of coordinates and would not test this statement.
* **Radial.** At fixed volume use $p=1-q$ as parameter. The [volume derivative](STATIONARITY.md) gives $v=dr/dp=0.620840905$ at the middle stop. Grouping the bins by decreasing multiplicity gives probabilities $(3/4,3/32,5/32)$ and derivatives $(-1/4+v/4,3/16,1/16-v/4)$. The grouped information is 0.441989326. Hence $J''\le -0.174820299$ up to rounding. The full table gives $-3.446665058$ in the [independent checks](test_tangent.py).

The first-order proof applies to this receiver. It does not give a maximum on the enlarged set of changes. The transverse bound presumes a genuine change of the input observable relative to the apparatus, the stated coefficient, one copy, and stationarity on the ambient family. It is no exclusion of equilibrium on a different space of physical perturbations. The [fluctuation test](../skyvariance/README.md) independently bounds a proposed single-activation interpretation of the same entropy.
