# Which observer records can supply the gravity comparison?

**2a · A source observers can measure.** At 790 the incoming loads and signed transfer distinguish three outcomes. Two v5 preparations give the same increase in local entropy and available charge exchange at 790–796. One keeps **the entire distribution of signed fields unchanged**. No follow-up prepared solely from those fields can detect that change. The [controlled comparison](volume/README.md) identifies the extra record.

**2b · The test.** The [Lean implication](transfer/README.md) connects ordinary calibration, regional entropy and an independent area deficit to OPH’s ten-frame Einstein bound. The [two-volume test](volume/README.md) gives an alternative to measuring area directly when stationarity is required throughout a proper radial interval. The current measurements still admit different [proper areas](../lapse/rim/README.md).

[Plan](PLAN.md) · [Exact replay](compare.py) · [Paired records](records.json) · [Shell inversion](shells.py) · [Fit results](shells.json) · [Lean](Nested.lean) · [Independent tests](test_compare.py)

## The registration

Use v5 job 20261216-v5-r13952-02, [Level 202 manifest](../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1,597,150,000 to home numbers. Observer 0 is 1118. Of the 432 fields of the [opening](../consensus/README.md), 340 was archived on shot 0. The other histories are alternatives under that primary preparation. Tag releases are simulated follow-ups. A contact is a recorded comparison. Its proper duration is open.

Use the [order fit](../join/README.md) to choose sets around 1113. Treating these lengths as proper radii on one rest slice is a hypothesis. Each region has its own reference volume. Fixed volume compares preparations of that region.

| Fitted radius | Newly included homes | Both ends of 11 inside |
|---:|---|---|
| 0.75 | 1113, 790 | No |
| 1.05 | 1118 | No |
| 1.20 | 796 | Yes |
| 1.60 | 1106, 1115, 1119 | Yes |

The [OPH definition of a regional observation](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L262) calls for a specified outcome register with its complement. Changing that register can change the sign. The reference probabilities below belong to the primary preparation. Its identification with a physical vacuum, the physical regional entropy, clock calibration and conversion to stress remain open.

## What changes when the observers keep the load reports?

Condition on all signed fields except 790–796 at contact 11. In each of the 98 pairs vary $p$, the probability of transfer $J=1$, holding conditional histories fixed. At the natural reference there are $d$ public completions in arm 0 and $d-1$ in arm 1, each with the same weight. Thus $p_*=(d-1)/(2d-1)$. There are 14, 43 and 41 pairs with $d=4,3,2$ respectively. The electric term rises by $1/2$ on transfer. The release specification leaves the total work account open.

Use all signed changes at incident contacts. Write $Y$ for extra reports and $a_i,b_i$ for the sizes of their groups of histories in the two arms. The chain rule gives the derivative in nats per unit $p$,
$$
s=\left.\partial_p H(J,Y)\right|_{p_*}
=\log\frac{d}{d-1}+H(Y|1)-H(Y|0)
=\frac{\sum_i a_i\log a_i}{d}-\frac{\sum_i b_i\log b_i}{d-1}.
$$
The replay evaluates $\exp[d(d-1)s]$ as a rational number. The independent test projects the public table directly.

* With just signed changes, $s=\log(d/(d-1))$ at every cut, the [previous flag comparison](../loggate/README.md).
* Adding both ends’ incoming loads at every incident contact and the terminal loads of inside homes, the smallest region groups arm 0 as $(1,d-1)$ and arm 1 as $(d-1)$. Therefore $s=-\log(d-1)/d$. At the next three cuts the observers distinguish every conditional history and $s=0$.
* Adding only the inside ends’ incoming and terminal loads leaves the first result equal to the flag reading. The second can rise, but never by a factor of 1.4. At the fourth it is zero. See [every grouping](records.json).

**A limit independent of the radii.** On the 41 pairs with $d=2$ there is one public completion after transfer. In any deterministic refinement of a public record already distinguishing $J$, the extra conditional entropy in arm 1 is zero. The larger derivative is at most the smaller one. This holds even with every public completion available. Fresh measurements on propagated material are outside that class. As a control at $d=3$, separating the two transfer histories only gives $\ln 3$ in place of $\ln(3/2)$ and passes the two-radius growth test. We enumerated every pair of nested deterministic partitions on both arms.

## A necessary and sufficient test for a positive radial source

Use [Jacobson’s fixed-volume hypothesis](https://arxiv.org/abs/1505.04753), the [conformal vacuum ball generator](https://arxiv.org/abs/1102.0440) and the [static diamond vector of Jacobson and Visser, Appendix A](https://arxiv.org/pdf/1812.01596#page=47) as conditional templates. These concern a physical modular response. Nonconformal terms, another vacuum, radius errors and signed stress need separate tests. The OPH finite lemmas [`ball_double` and `exterior_inversion`](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean#L40) give the doubled-radius comparison and compact-source inversion.

For proper distance $r$ and radius $R$, let $k$ be the inverse de Sitter curvature radius, with $k=0$ the flat limit. Use $kR\le\pi/2$ and
$$
 S_k(R)=\frac{\sin(kR)}k,\qquad x(R)=\frac{2(1-\cos(kR))}{k^2}
$$
with limits $R,R^2$. The normalized lapse of the conformal diamond on the central slice is $[x(R)-x(r)]_+/(2S_k(R))$. In de Sitter substitute areal radius $S_k(r)$ in the static vector and multiply by the static clock factor $\cos(kr)$. The entropy first law thus predicts
$$
 F(x(R))=\frac{S_k(R)s(R)}{\pi}=\int [x(R)-x(r)]_+\,dE(r)
$$
for the same radial integral of stress change on every ball. Increasing one electric term does not establish $dE\ge0$.

The finite data admit a nonnegative measure exactly when the secant slopes of $F$ in $x$ from $(0,0)$ are nonnegative and nondecreasing. Necessity follows from each positive part. For sufficiency put the first slope at the centre and every successive slope increase at the preceding radius. The resulting shell measure reproduces the data. Other measures may agree. In particular
$$
 s(R_2)\ge\frac{\tan(kR_2/2)}{\tan(kR_1/2)}s(R_1)
 \ge\frac{R_2}{R_1}s(R_1),\qquad R_2>R_1>0,
$$
using the flat limit and the increase of $\tan z/z$. This allows new positive matter anywhere in the annulus. [Lean](Nested.lean) checks the normalized inequality, error transfer and deterministic refinement test. The [curvature analysis](curvature/README.md) treats compact signed sources separately.

**Uncertainty.** With uniform error $e$ on $s_i$, put $b_i=S_k(R_i)/\pi$ and bound the true ordinate between $L_i=b_i(s_i-e)$ and $U_i=b_i(s_i+e)$, including the origin. All upper endpoints must be nonnegative. Every lower endpoint must lie below or on every chord between upper endpoints that bracket it. These conditions suffice because the lower convex hull of the upper endpoints has those bounds, starts at zero and is nonnegative. Solving the linear inequalities gives the smallest simultaneous error. A separate linear program checks the inversion and positive controls.

Among 294 profiles, 41 vanish. Every other one needs at least **$17\log(4/3)/47=0.1040552$ nat per unit $p$** on at least one radius for any common nonnegative stress in this class. For the flags this follows from the endpoint ratio $32/15$. A flat centre source realizes the bound for $d=4$. The own-load endpoints require at least $32\log(4/3)/47$. The nonzero joint cases already have a negative entry of magnitude at least $\log 2/3$. These are exact-model discrepancies under specified assumptions.

## Further comparisons

* [Propagating field](propagation/README.md) · [Two further radii](forecast/README.md) · [Detector mixtures](pool/README.md) · [Ruler ambiguity](ruler/README.md). Some readings pass the first test. With different fitted radii nine profiles can share a geometry with independent exterior shells.
* [Clock response](../lapse/witness/README.md) · [Modular calibration](../lapse/cap/README.md) · [Timing precision](optics/README.md) · [Angular areas](angular/README.md). Identifying the field and assigning a proper time to its return use different comparisons.
* [Source and volumes](volume/README.md) · [Tensor implication](transfer/README.md). World needs no change of metric or clock.

See [verification](../README.md#verification) for the Python and Lean checks.
