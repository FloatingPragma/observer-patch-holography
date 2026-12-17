# One angular field admits different gravitational responses

[The new comparison](coincidence/README.md) obtains the required multiplier by changing the measured angular and radial response together. A [central reference](centred/README.md) removes the registration offset and gives a common metric at finite drive. [The overlap proof](coincidence/OVERLAP.md) and [two-launch curvature contrast](radar/COMMUTATOR.md) delimit the result beyond that event.

**Main result.** There is an explicit four-dimensional metric perturbation for which the entropy of one receiving journal, the full two-bank action of its accepted marks and the **linearized** Einstein equation agree, without fitting $G_N$. It requires a specific radial and mixed response. A second perturbation gives the same angular records with zero change in the Einstein tensor including the cosmological term. A third agrees with the [longitudinal statistical ruler](RANGE.md). That ruler fails the two-bank source prediction at the proposed coupling and duration. This identifies a concrete missing physical comparison.

[One-exposure measurements](LOCAL.md) · [Entropy and the factor of $3\pi$](SCREEN.md) · [Shared order](CHART.md) · [Unit and tensor proof](Completion.lean) · [Full tensor check](cross.py) · [Radial alternatives](RADIAL.md) · [Three surveys](PLANES.md)

The [nonlinear construction](matter/NONLINEAR.md) continues the linear family after an appropriate change of coordinates. The [central entropy test](matter/BALANCE.md) exposes the extra proper-unit calibration at finite drive. The [four-radius check](cone/README.md) uses independent simulated counts. Neither rate assigned to the A,C records passes that check.

## 2a · The common record

Use the [registered Level 202 v5 fork](SCREEN.md#2a--one-event-for-every-shared-reading), job `20261216-v5-r13952-02`, shot 0, fork 204, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The archive fixes the opening. Matched preparations and sign counts are simulated follow-ups.

H receives the admitted D/B/blank label. The two pilot answers refer to the same private preparation. D, B, A and C supply the exposure, sign and renewal comparisons. For one source direction, let $F_n(v)=|b|^2/6-(b\cdot v)^2$ be the [activation variation](README.md) in cut $n$. Its received contrast is $q_n=F_n/28$. The angular detector gives the log-length derivative
$$
 h_n(v)=4s q_n(v)=sF_n(v)/7,\qquad s=\sqrt{1-|v|^2}.
$$
The stationary pilot integration, finite sign gate and angular gain are [separately checked](LOCAL.md). In particular, the eleven settings in the local bank experiment select receiver positions for a rest source. In the [tilted source experiment](FOUR.md) they select source comparisons. Identifying all these operations with boosted views of a single physical stress at matched events is an additional hypothesis. All formulas below concern signed first variations.

## 2b · A family of four-dimensional completions

Take the [unit de Sitter chart and slice registrations](REGION.md#2b--what-glues-under-the-geometric-hypothesis) on $X\cdot X=1$ in ambient signature $(-++++)$. Write $g$ for its metric, $s=X_4>0$, $B=p(X)$ for $p=(1,u,0)$ a covector and $f=sB^2$. On a cut of normal $n=(\gamma,w,0)$ through the pole $O$, $B=b\cdot v$, $b=w+(I+ww^\top/(1+\gamma))u$. Use $A_n=|b|^2/42$. Work on compact interior regions. Use the round chart as a hypothesis.

For a real constant $\alpha$ give the metric $a^2(g+2\epsilon k_\alpha)$ the half variation
$$
 \boxed{\displaystyle k_\alpha=-\frac{f}{7}g+
       \frac{1-\alpha}{7}\,ds\odot d(B^2)}
 \qquad \xi\odot\eta=(\xi\otimes\eta+\eta\otimes\xi)/2 .
$$
On each cut register the centred observer coordinates by adding $A_n s g$ to $k_\alpha$. This is the infinitesimal pullback by $-A_n\nabla s$, since $\nabla^2s=-sg$. Its flow preserves the cut and fixes $O$, but its derivative rescales the tangent there. Thus the centred readings in two frames generally refer to **different** identifications of endpoints under the intervention. Absolute comparisons in a common chart require undoing that relabeling. The normals used in contractions below are background unit normals.

For every tangent with $ds=0$ the registered log-length variation is exactly $h_n$, independent of $\alpha$. The same cancellation holds for timelike tangents with $ds=0$. A finite clock trajectory changing $s$ has no such guarantee. With $V=(1-\alpha)B^2\nabla s/7$ we have
$$
 k_\alpha=-\alpha f g/7+\tfrac12{\cal L}_Vg .
$$
The proof is the product rule and $\nabla^2s=-sg$. At $\alpha=0$ the entire variation is therefore a change of coordinates, including the additional centring term. In particular an angular signal alone cannot force a nonzero Einstein response.

The background satisfies $G(g)+3g=0$. Naturality makes the Lie derivative term drop out of its first variation. From the conformal derivative, or directly by $\nabla^2B=-Bg$,
$$
 \delta(G+3g)=\frac{4\alpha}{7}\,T,\qquad
 T=\tfrac12(\nabla^2 f-g\Box f-3fg).
$$
This $T$ is conserved on the background by the Ricci commutator. It is an effective signed tensor with $T(n,n)=s(|b|^2-6B^2)$ on the cut. With physical radius $a$ the cosmological term has coefficient $3/a^2$. The normal comparison in physical orthonormal units is
$$
 a^2 J_n=24\alpha h_n=96\alpha s q_n.
$$
The [direct check](cross.py) computes the full tensor from the perturbed metric. The geometric identity is proved above. It enters [the finite Lean proof](Completion.lean) as a premise.

## Which source would supply the equation?

For every admitted offer take the signed two-bank action change $2kq_n$, $k=\pi/4$. Use the [volume, clock and coupling hypotheses](SCREEN.md#the-remaining-physical-comparison) unchanged. They imply $8\pi G_N a^2\delta\rho_{{\rm rec},n}=(32/\pi)s q_n$. Hence the following are equivalent in this family wherever $q_n\ne0$.

1. $J_n=8\pi G_N\delta\rho_{{\rm rec},n}$.
2. $\alpha=1/(3\pi)$.
3. For every interior ball on the cut with nonzero contrast, its fixed-volume area change cancels the entropy change of the **action** journal, where the latter can be realized with a positive ticket.

For the third statement use the [fixed-volume integral](SCREEN.md#2b--area-at-fixed-volume). A Lie derivative contributes zero by the [fixed-volume identity](RADIAL.md) on a space of constant scalar curvature. Thus $C_B(\alpha)=\alpha C_B(1)$ even for displaced balls. The ticket $W_B/s_y$ measures $C_B(1)/(3\pi)$, so one such nonzero observation suffices **if** it is the physically selected journal and its area is measured with an independent ruler. Wherever $q_n$ is nonzero there are arbitrarily small model balls with nonzero $C_B(1)$. The frozen 60-site test covers five apertures only.

[RayCompletion.normal, unique and origin](Completion.lean) prove the unit implication, uniqueness of this multiplier and recovery of all symmetric tensor entries at $O$ from ten matched normal constraints using [the OPH bound](../scopes/Window.lean). Equivalently, in dimensionless components on the stipulated chart, assigning the conserved stress variation
$$
 \delta T^{\rm rec}=\frac{1}{42\pi^2G_N}T
$$
gives the full tensor equality $\delta(G+\Lambda g_{\rm phys})=8\pi G_N\delta T^{\rm rec}$ at that multiplier. The normal readings of this extension have exactly the assumed local action density. Identifying that tensor throughout a region requires the [continuation assumptions](REGION.md), including common event registration, and a physical identification of these source variations. Pointwise normal comparisons away from $O$ by themselves leave four components unmeasured. This construction does not prove that the signed tensor is the stress of a particular matter field or that the background is required by the records.

| Choice | Multiplier $\alpha$ | What fixes it |
|---|---:|---|
| Pure coordinate variation | $0$ | No Einstein perturbation, same angular readings |
| Full accepted action and proposed units | $1/(3\pi)$ | Energy of received $q_n$ with the action journal |
| Conformal spatial ruler | $1$ | The [full sign-distance rule](RANGE.md) with a common polar mean |
| Original action and proposed units | $28/(3\pi)$ | Source $F_n$ before admission under the [original calibration](ACTION.md) |

## A clock comparison that separates them

Use the [common displaced point](REGION.md) with $X=(0,0,1/2,1/2,1/\sqrt 2)$, rest normal $n$, ray $u=(3/5,4/5,0)$ and outward unit radial tangent $e_\chi$. Compare two clocks passing through that event with background tangents $U_\pm=(5n\pm3e_\chi)/4$. Then
$$
 k_\alpha(U_+,U_+)-k_\alpha(U_-,U_-)
 =-\frac{3(1-\alpha)}{14\sqrt2}.
$$
Indeed $B=2/5$, $dB(n)=1$, $ds(n)=0$, $ds(e_\chi)=-1/\sqrt2$. The scalar parts cancel. The difference in log proper rates has **opposite sign**. It is zero for the full sign-distance rule and about $+.13545$ per unit intervention for the accepted-action completion. This is a forecast for independently matched paths with fixed tangents. It is not a clock reading in the run.

A stationary trajectory also separates them given matched events throughout. Keep the same spatial triple and take $(X_0,s)=(\sinh t,\cosh t)/\sqrt2$ for $0\le t\le\operatorname{asinh}(1/2)$. The duration derivative relative to $\alpha=1$ in units of $a$ is
$$
 -(1-\alpha)\left(\frac{1}{70\sqrt2}+\frac{1}{168}\right).
$$
Integrate the mixed term divided by the baseline speed $1/\sqrt2$ with a minus sign. The path starts at $ds/dt=0$, yet the rest of the path matters. If clocks or endpoints are carried along by a coordinate change, the endpoint contribution must also be included. In particular the pure gauge case has no invariant gravitational signal.

**Why a bent path does not follow from this solution.** Removing the Lie derivative leaves a conformal perturbation. For $\hat g=e^{2\psi}g$ and a background null geodesic with affine tangent $l$, direct substitution of the conformal connection gives $\hat\nabla_l l=2l(\psi)l$. The tangent stays on the same unparameterized null path. Accordingly, once the coordinate relabeling is accounted for, this family supplies no independent change of light path relative to the same conformal endpoints. Proper durations, angular diameter distances and endpoint motion are separate comparisons. No inference of light bending from the sign rotation alone is warranted.

**Checks.** [Metric differentiation](cross.py) on 36 cases including offsets, mixed controls and boosted cuts gives maximum component error below $7\cdot10^{-10}$. [Independent tests](test_cross.py) include real finite differences, a deliberately doubled mixed term and both clock comparisons. These check the mathematics. No controller in this experiment has identified an independent clock moving along either registered path. The [other team's H and Y experiment](../../../../../openwave/row_26/HELD_PHASE.md) predicts waiting records on this opening. A count of appointments does not supply this physical duration.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled
.venv/bin/python -B -W error -m "$m.raytensor.cross"
.venv/bin/python -B -W error -m "$m.scopes.verify"
~~~
