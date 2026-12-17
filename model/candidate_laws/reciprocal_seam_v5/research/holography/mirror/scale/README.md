# Can two arms determine the sign and scale of expansion?

**2a · Yes for the comparison, conditional on calibration.** Four repeated readings at each of two comoving locations suffice in the conformal model below. The observers can infer signed expansion per mark, their relative clock origin and the distance in light periods. All eight detector gains can be unknown. The second location removes a sign ambiguity of a single clock.

**2b · Result on the law.** Observer 0 predicts all **9,900** held occupation and two-mark probabilities from its one terminal history per preparation and a separate calibration bank. The predicted comparisons exclude interpreting the connected load correlations as the point scalar vacuum readings below for every tested preparation. The direct arm experiment confirms the exclusions. **These records do not select a physical expansion rate.** They also rule out the static limit of the same reader.

[Plan](PLAN.md) · [Preparation and detector](readings.py) · [Predictions](forecast.json) · [Seal](seal.json) · [Held counts](held.json) · [Results](result.json) · [Clock comparison](orientation.json) · [Finite identities](Orientation.lean) · [Exact arithmetic](exact.py)

## The same registered histories

Use [Level 202](../../../../cloud/receipts/level202-r13952/manifest.json), radius 13,952, seed 2026120202, shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Use the [mirror registration](../sites.json) on the path
$1597151115,A_2,C,A_1,1597151117$, with $A_2=1597151113$, $C=1597151118$ and $A_1=1597151119$. Write $L=A_2$ and $R=A_1$ in this test. The [recorded primary preparations](../phase.py) and [central counts](../primary_train.json) are fixed. The archive supplies the contacts. The central counts and the two-time experiment are simulated follow-ups.

On each arm initialize a vacancy triple or a neutral single at the near or spare end, make both primary comparisons, then continue the prescribed isolated arm contacts. Retain the unread records. Release the near and far holders of both arms on the five-site path with empty centre, fixed exterior and zero internal flux. Each holder marks its second contact of each return. The readings at the two arms can equivalently be taken at the end of that return because the remaining disjoint operations commute with the first reading. Use the first twelve returns. We have 24 marked events. A mark identifies the local comparison. Its proper duration needs independent calibration.

Use fresh copies to measure each occupation $p_i$, and separate copies per pair to record the probability $p_{ij}^{=}$ of equal binary results. For the latter, supply the first local sharp load measurement with Lüders continuation and retain both outcomes. Define
$$
K_{ij}=2p_{ij}^{=}-1-(2p_i-1)(2p_j-1).
$$
The first two terms $2p_{ij}^{=}-1$ give the symmetric product of the two occupation signs. Indeed, for the earlier sign $Z$, summing its signed projections of the later sign $Y$ gives $(ZY+YZ)/2$. The subtracted means use the single-measurement cohorts. The [independent calculation](test_scale.py) propagates both projected branches using the layer exponentials. These real correlations provide no signal direction.

Every new probability is a linear comparison on the same five-input basis per arm used by the [central inverse](../decoder.py). The inverse receives C's constant and 48 terminal counts, the 25 calibration histories and their [new arm measurements](train.json). It receives no held arm data. Its fixed width of 29 outputs is handled by independent blocks of columns. The five-by-five calibration spans the product comparisons. The same inverse therefore predicts each new linear reading. Form $K$ after prediction.

Each of 33 held preparations gives 24 single and 276 paired tests. All 9,900 counts agree with the sealed predictions within the propagated simultaneous bounds. The largest deviation is .00008901. Exchanging the two sides fails 9,399 of 9,504 changed comparisons. Using independent copies for the two outcomes instead of sequential observations fails 9,062 of 9,108 pairs. Each proportion uses $2^{36}$ trials. At absolute radius .000012, the two-sided Hoeffding union bound over 20,184 input and output bins is below .000103, allowing $10^{-10}$ for numerical probability error. This counts these panels alone. The analysis reuses central counts from the mirror study.

## A clock test with unknown origins and gains

The [scalar fold](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L20654) supplies a conditional comparison. Test whether for separated, non-null events in a conformally Minkowskian chart the measured magnitudes have the form
$$
D_{ij}=|K_{ij}|^{-1/\Delta}
 =g_i g_j\left|\|\mathbf x_i-\mathbf x_j\|^2-(\eta_i-\eta_j)^2\right|,
 \qquad \Delta=1\ \text{or}\ 2 .
$$
Allow arbitrary positive $g_i$, absorbing conformal factors and detector gains. The hypothesis identifies a particular point two-point law, including its vacuum and absence of additive backgrounds. A smeared, massive, excited or differently filtered comparison can behave differently. The order of [scalar diamonds](../../diamonds/README.md) alone never requires this identification.

Use a common proper period $\delta$ on two comoving lines with an unknown constant offset $u$ in periods. Assume equal-index events on opposite arms are spacelike. Set light speed one and normalize the scale to one at the first selected L event. Test the static, expanding and contracting spatially flat exponential family with signed $h=H\delta$. Label the four successive epochs locally by $0,1,2,3$ and write
$$
x=e^{-h},\qquad X(t)=(1-e^{-ht})/h,\quad X(t)=t\text{ at }h=0 .
$$
The conformal labels in period units are $X_n=X(n)$ and $b+qX_n=X(n+u)$, where $b=X(u)$ and $q=1-hb=e^{-hu}$. Let $\ell$ be separation in light periods at the first L mark. The equal-index squared spacelike interval in these optical units is $s_n=\ell^2-b^2x^{2n}>0$.

The projective comparison of four marks of one clock, applied on either line, gives
$$
C=\sqrt{\frac{D_{02}D_{13}}{D_{01}D_{23}}}
 =2+x+1/x=2+2\cosh h .
$$
This gives $|h|$. For the sign use the two arms together. Define
$$
U_n^4=\frac{D_{L_n L_{n+1}}D_{R_n R_{n+1}}}
 {D_{L_n R_n}D_{L_{n+1} R_{n+1}}}
 =\frac{q^2 X_1^4 x^{4n}}{s_n s_{n+1}}.
$$
Every gain cancels. The ratio $U_{n+1}/U_n=x(s_n/s_{n+2})^{1/4}$ is strictly below one for expansion and above one for contraction. It is one at rest. Thus for $r=U_n/U_{n+1}$ both clocks and both available ratios must satisfy
$$
4\le C_L=C_R\le 2+r+1/r,
$$
with the same sign of $r-1$ on both intervals. The [interval test](orientation.py) only counts strict violations. With uncertain data, the sign is decisive only if the ratio interval avoids one and the model passes its independent comparisons.

**Recover the scale.** Divide each within-arm $D_{ij}$ by $(X_i-X_j)^2$. The answers must be products of four positive factors per arm. Three products determine the first factor by $\sqrt{p_{01}p_{02}/p_{12}}$ and then every other factor follows. On the second arm these factors include $q$. Divide cross-arm $D_{ij}$ by the two recovered factors to get
$$
M_{ij}=|\ell^2-(X_i-b-qX_j)^2|/q,\qquad
S=M_{00}=(\ell^2-b^2)/q>0 .
$$
Then $M_{0j}=|S-X_j^2-b(2X_j-hX_j^2)|$. The first later comparison gives two candidates for $b$. Distinct candidates fitting all three would give three distinct roots of
$$
2(S-X^2)-(b+b')(2X-hX^2)=0,
$$
since $2X_j-hX_j^2=X_j(1+e^{-hj})>0$. The constant $2S$ excludes this. Use $q>0$, $\ell=\sqrt{qS+b^2}$ and $u=-\log(q)/h$ for nonzero $h$, or $u=b$ at zero. Check every remaining product, every matched spacelike inequality and every unused $M_{ij}$. These tests are sufficient because the recovered labels, gains and distance then directly realize the proposed magnitude law. No absolute second or curvature radius in metres is supplied.

[Designed controls](controls.json) recover $h=0,.12,-.12$, offsets $\pm.23$ and separation 2.7 for both weights despite changing every detector gain. Perturbing one withheld cross comparison by 2% defeats each fit. These numerical controls are separate from the registered guides. [Lean](Orientation.lean) checks the gain cancellation, orientation inequality and polynomial uniqueness step.

## What the observers actually find

There are nine consecutive four-mark windows per preparation. These are overlapping comparisons. Every preparation has at least one exclusion from C's reconstructed responses for each weight.

| Disjoint from the clock requirements | Weight 1 | Weight 2 |
|---|---:|---:|
| C, first window only | 31/33 | 33/33 |
| C, all windows | 267/297 | 285/297 |
| Direct arm readings, all windows | 297/297 | 297/297 |

For equal clock origins, $U_{ij}$ formed over any two epochs is the optical duration divided by $\ell$, so it adds over adjacent intervals even for a general scale factor. Crossed readings must give
$$
\sqrt{\frac{D_{L_i R_j}D_{R_i L_j}}{D_{L_i R_i}D_{L_j R_j}}}
=|1-U_{ij}^2|.
$$
On the first held preparation P3,R3 the first two $U$ values at weight one are .7263–.7423 and .3108–.3144. Using their ratio alone would suggest expansion. The required first crossed value is .4490–.4726. The measured one is .1179–.1213. All 330 direct three-epoch windows fail at least one necessary test for each weight.

## A check without any calibrated clock

Even allowing arbitrary moving positions and times, put zero on the diagonal of $D_{ij}^2$. In spacetime dimension $d$ it has rank at most
$$
2+2d+d(d+1)/2 .
$$
Indeed the square of the signed interval is the square of $Q_i+Q_j-2\langle X_i,X_j\rangle$ for the Lorentz form $Q$. Its columns lie in the span of $1$, the $d$ coordinates, the quadratic monomials, the $d$ products $Q X_k$ and $Q^2$, times the row gain. Thus the bound is 20 in 3+1 dimensions, and 9 for two fixed comoving lines in a common optical plane. At weight one, if the **signed** correlation has the point-scalar sign up to independent real gains, the matrix $1/K_{ij}$ with zero diagonal has rank at most $d+2=6$ by the unsquared identity.

For a noisy minor $A$ the [rank test](scale.py) chooses a numerical inverse $B$ and positive vector $v$, then certifies $|I-BA|v<v$ with interval arithmetic. A kernel vector would contradict the resulting weighted maximum norm bound. An unresolved minor gives no exclusion.

| Nonsingular first minor in the prescribed mark order | From C | Direct arms |
|---|---:|---:|
| 7 events, signed weight 1 | 13/33 | 30/33 |
| 10 events, two lines, weights 1 and 2 | 1 and 4 | 30 and 30 |
| 21 events, any 3+1, weights 1 and 2 | 0 and 0 | 26 and 30 |

The [exact independent calculation](exact.py) checks the law's dyadic means on the same detector. It removes positive row and column denominators and evaluates each prescribed determinant modulo 1,000,033. On 31 preparations [all five determinants](exact.json) are nonzero. The two remaining preparations V,R4 and V,P3 start with a vacant left arm and centre. The first left comparison precedes incoming influence from the right. Its occupation is identically zero, and all its connected comparisons vanish, excluding a finite separated-point law with nonzero gains there. This last argument uses the exact law and the preparation. Finite counts alone permit a sufficiently small signal.

This decides the proposed direct load comparison. The positive reconstruction of the arm measurements remains intact. Identifying different signed filters with a calibrated conformal vacuum and relating these marks to physical elapsed time are independent questions.

## Replay from RER

The first two commands reproduce the sealed calibration and held experiment in this directory. The tests replay the arithmetic and the independent sectors.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.scale
d=model/candidate_laws/reciprocal_seam_v5/research/holography/mirror/scale
.venv/bin/python -B -m "$p.readings" train
.venv/bin/python -B -m "$p.readings" held
.venv/bin/python -B -m "$p.scale"
.venv/bin/python -B -m "$p.orientation"
.venv/bin/python -B -m "$p.exact"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Orientation.lean")
~~~
