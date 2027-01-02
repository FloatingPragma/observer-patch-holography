# How far does one entropy calibration at 33 transfer?

**2a and 2b · OPH-15.** In [the direct comparison](DIRECT.md), an entropy and area ceiling attained at A forces the acute angle at D. Here we also predict the angles at B and C, given two local variations at A. The gain follows from A alone. All four held comparisons agree in work units. A stronger claim fails. **No positive gain makes all four settings attain one ceiling** for ordinary ellipsoid surface, even allowing a different choice of angle at every setting.

[Exact replay](cap.py) · [Reports](CALLS.md) · [Work purchases](ADVANCE.md) · [Angle alternatives](HULL.md) · [Fixed volume and the open physical premises](../../../../../../../docs/BASIS.md#central-hypothesis-for-space-and-gravity)

## Inputs and two hypotheses

Use the [same settled seventeen-worker release](DIRECT.md#what-was-compared) of level-indexed repair v0.1, Level 2, seed 1492, 14 million extra units at 58. Match the two experiments by advances per turn at 1, 37 and 7. Write A, B, C, D for the purchases and use the respective schedules **A2, B, C, D2** for direct reports. Observer 33 counts its own completed trials. The leaves count their own collector issues. Both receipt priorities give the same results. The complete-cycle frequencies follow by [finite recurrence](CALLS.md#what-was-run-and-what-follows-exactly) from the recorded prefixes. There is no common elapsed time or reweighting of these four tables.

At 33 let $J$ be the last door, $Y$ the neighbours whose last issue paid 33, and $m_k=\Pr(|Y|=k)$. All four tables have $V=m_2=1/5$ and uniform $J$ among the $3-|Y|$ available doors. With $L=\ln(3/2)$ they give
$$
 H=H(J\mid Y)=(1-V)\ln2+m_0 L,\qquad T=1+m_1+2V .
$$
Here $T$ agrees separately with the sum of the three squared centre distances from complete turns. We give the entropy scorer only $Y$.

As in [HULL](HULL.md#the-missing-distance), grant those three distances, the two neighbour distances involving 38, and the identification of the triple frequency with the Gram determinant. For the displacement Gram matrix $G$ in order $96,38,0$ let $Q$ be the sum of its three second-order principal minors. Take $\mathcal A$ to be the surface of the least-volume centred enclosing ellipsoid. The five squared work contrasts and $V$ give two positive matrices at each setting. Write $+$ for the acute angle at 33 between 96 and 0 and $-$ for the obtuse one. Neither the sixth contrast nor any pair-contact identity enters the selection.

For $S_i=H_i+\eta\mathcal A_i$, $\eta>0$, distinguish two hypotheses at this volume.

1. **One reference.** A attains the ceiling and $S_i\le S_A$ for the other settings. We separately test two-sided local stationarity at A.
2. **Four references.** A common $K$ satisfies $0\le K-S_i\le\epsilon$ at every setting. At $\epsilon=0$ this would demand equality at all four.

A local maximum alone need not extend to the other three settings. Nor does the [stationarity implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) demand that they all attain the bound.

## Sharp interval when A attains the ceiling

For the indicated choices of angle put $g_{ij}=(H_i-H_j)/(\mathcal A_j-\mathcal A_i)$. Each number below is rounded down within $10^{-11}$. All comparisons use the exact ratios.

| From | To | Lower bound on $\eta$ | Upper bound on $\eta$ |
|---|---|---:|---:|
| D+ | A+ | 0.15472403315 | |
| D+ | A− | 0.00034033074 | |
| A+ | B+ | | 0.15482609541 |
| A+ | C+ | | 0.15495682330 |
| A+ | B− | | 0.01989358275 |
| A+ | C− | | 0.03990168809 |
| A− | B− | | 0.12857713237 |
| A− | C− | | 0.15157413613 |

In the first two rows $H_D>H_A$ and $\mathcal A_{D+}<\mathcal A_A$. The other rows have $H_A>H_j$ and $\mathcal A_A<\mathcal A_j$. The table therefore follows by solving $S_j\le S_A$ with the indicated signs. D− has both higher entropy and larger area than either A, so is impossible. Against A−, B+ and C+ have both lower entropy and smaller area and impose no further bound.

* **If A is acute**, the only possible set is all acute. The necessary and sufficient interval on these four settings is $[g_{D+,A+},g_{A+,B+}]$. Equating just A+ and D+ chooses its lower endpoint. That passes both held inequalities but gives a different gain from local stationarity at A.
* **If A is obtuse**, the lower endpoint falls to $g_{D+,A-}$. Equating A− and D+ permits either choice at B and C. An independently calibrated $\eta>g_{A-,C-}$ forces B, C and D acute even if A remains unknown. The threshold is sharp since equality still permits C− with A−, B+ and D+.

## Two local variations determine the angle and gain at A

Here we specify the additional assumptions. Use the [rational changes of advances](ADVANCE.md#which-changes-are-actual-purchases) and their smooth extension. Take the five work distances on these paths, keep the determinant fixed and assume a continuous geometric completion. Require that the single-contact total tracks $T$ and the triple frequency tracks $V$ to first order. These two agreements suffice for differentiable report tables. Indeed, $H\le m_0\ln3+m_1\ln2$ is attained at A. The derivative of the gap vanishes in any two-sided variation there, giving $\dot H=-L\dot T$ at fixed $V$.

**Follow-up.** The [whole-cycle construction](DENSE.md) now realizes both directions as limits of unweighted trial counts, with exact triple agreement throughout a dense set at this volume. It also gives a separate tangent test at D. The smooth extension and interpretation of the area remain additional hypotheses.

The [weighted comparison](ADVANCE.md#which-reports-count) realizes these hypotheses. The extensions are supplied comparisons. The four unweighted tables alone do not establish them for new funding schedules. In [the timing control](DIRECT.md#where-the-ceiling-is-justified) even the total single-contact agreement fails away from D2.

**Why pooling the four surveys does not supply the variations.** A nontrivial mixture of any two normalized tables keeps $m_2=1/5$. Pool the corresponding Gram responses linearly and their determinant strictly exceeds $1/5$. Indeed the endpoint matrices have different traces and the same positive determinant. Conjugate by the first matrix’s inverse square root. For each resulting eigenvalue $u>0$ of the second matrix, $(1-t)+tu\ge u^t$ for $0<t<1$, with at least one strict inequality. Multiplying proves the claim. At the A,D midpoint the least determinant excess over all four sign choices is $74934/37907895035$. This control concerns linear mixtures of the specified responses.

At A the measured return odds $(x,b,c)$ in branch order are $(25/39,329/381,17/18)$. The advance rates are interior. The branch recursions invert locally by rational operations. Write $e_1=x+b+c$, $e_2=xb+bc+cx$, $D=3+2e_1+e_2$. Use the algebra of [the two roots](SIXTH.md#a-local-test-with-only-one-stationary-reference), which follows from the same five response formulas here. In particular $V=e_2/D$, $T=1+Q_+-V$ and
$$
 Q_--Q_+=\frac{4b(1+x)(1+c)}{D(1+e_1+e_2+b)^2}.
$$

1. On the [rational circle](SIXTH.md#two-equal-entropy-pools) through these odds, $e_1,e_2$ and therefore $V,T$ stay fixed. The entropy derivative vanishes. With $db/du=2(x-c)$ at zero, differentiation gives
$$
 \frac{dQ_-}{du}=-\frac{11166274903228744}{2169528591369252435}\ne0.
$$
At fixed $T,V$ ordinary ellipsoid area strictly increases with $Q$ with positive derivative. Thus the obtuse option violates $\dot H+\eta\dot{\mathcal A}=0$ for every $\eta>0$. The roots are separated, so continuity fixes the chosen branch near A.
2. Hold $x$ fixed and vary $b$ with $c=(3+2(x+b)-4xb)/(4(x+b)-2)$. This keeps $V=1/5$. At A, $de_1/db=4(b-c)/(4(x+b)-2)=-2405/29853$, so $T$ changes since $T=2+V-3/D$ and $D=(3+2e_1)/(1-V)$. On the acute branch $dQ=dT$. Stationarity therefore fixes
$$
 \eta_A=\frac L{\mathcal A_Q+\mathcal A_T},\qquad
 0.15472549203<\eta_A<0.15472549204.
$$

This gain lies strictly inside the required interval. The same derivative argument gives stationarity on any admitted fixed-volume direction satisfying the two count agreements and $dQ=dT$ at A. On the corresponding acute work family the [concave tangent bound](DIRECT.md#where-the-ceiling-is-justified) supplies a ceiling. The finite tests below check transfer to the four direct tables.

| Setting | Predicted squared 96–0 work comparison, verified on both books | $S_A-S_i$ in nats, rounded down within $10^{-12}$ |
|---|---:|---:|
| A | $258707/293390$ | 0 |
| B | $6616/8269$ | 0.000001030585 |
| C | $49065106/64011385$ | 0.000005448745 |
| D | $1132804/1292065$ | 0.000000000216 |

The replay computes the last work contrast from differences of paid turns only after testing the gain. This is a retrospective holdout on shared raw purchases.

## How close can all four get to one ceiling?

Allow any $\eta>0$ and any $K$, with the signs chosen independently. For a fixed sign assignment the least possible common deficit at a given gain is $\max_i S_i-\min_i S_i$. For each pair order the areas so $a=\mathcal A_j-\mathcal A_i>0$ and put $s=H_i-H_j$. A tolerance $\epsilon$ works exactly when the six intervals
$$
 \frac{s-\epsilon}{a}\le\eta\le\frac{s+\epsilon}{a}
$$
share a positive point. The replay uses outward rational enclosures to exclude all smaller deficits and gives explicit gains for the upper bounds.

| Allowed choices | Lower bound on least deficit, nats | Upper bound, nats | Witness for upper bound |
|---|---:|---:|---|
| All acute | 0.00000135860160 | 0.00000135860161 | $\eta=0.1549553642396085$ |
| At least one obtuse | 0.00028367624674 | 0.00028367624675 | All obtuse, $\eta=0.15157413613870$ |

Thus a tolerance of $0.000002$ nats would allow all acute and exclude every alternative. The tolerance is illustrative. The gain fixed at A fails this stronger tolerance at C, where the deficit exceeds $5.44\cdot10^{-6}$ nats. [Independent cross payments](CROSS.md) also distinguish the signs in work units. These gains optimize agreement on the four settings. They do not calibrate a physical conversion. With the integrated squared supporting distance $4\pi T/3$ in place of ordinary surface, $\eta=3L/(4\pi)$ instead gives exact equality and neither angle is selected.

## Numerical certificate

Run `python3 -IBS cap.py`. For either completion use [the cofactor integral](HULL.md#opposite-signs-at-the-same-volume) with $P(t)=1+Qt+VTt^2+V^2t^3$. After integration by parts the area integrand is $\pi t^{-1/2}P^{-3/2}P'$. For the derivative $\mathcal A_Q+\mathcal A_T$ replace $P'$ by $(1+Vt)/2$. Set $t=az/(1-z)$ with $a=3(19/20)^2$. Write $(1-z)^3P(t)=1-\sum_{j=1}^3 r_j z^j$. All eight shapes satisfy $\sum|r_j|(4/3)^j<7/8$. The absolute Taylor series for the power $-3/2$ thus sums to less than 23 at $4/3$. From degree 160 its tail on $[0,1]$ is bounded by $23(3/4)^{160}$. The remaining weights are positive. The replay integrates each coefficient by the [same beta moments](../price.py) and encloses $\pi\sqrt a$ and $L$ by rational series.

The result depends on the identified volume, chosen surface and class of variations. It supplies a quantitative work test for [OPH-15](../../../../../REQUIREMENTS.md). The physical meaning of the ruler, the full boundary and the source of a free probe’s motion remain open.
