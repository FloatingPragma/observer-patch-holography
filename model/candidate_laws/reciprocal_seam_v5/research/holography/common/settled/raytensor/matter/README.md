# One scalar, a vacuum reference and three matched tilts

**New tests.** A [contact phase](../modtime/README.md) and pilot signs give a candidate scalar ratio. The [retained charge](../coupled/README.md) responds to the preparation, but rejects a prediction from total action alone. A [centred geometry](../centred/README.md) realizes the same local tensor for a sharp ray and requires a separate [test away from the centre](../coincidence/OVERLAP.md).

**Result.** The [signed tensor](../REGION.md) has a local, covariant linearized realization with one real scalar, positive kinetic energy and an everywhere positive potential. **The reference is unstable.** In this class the entire tensor forces the dimensionless Klein–Gordon coefficient $m^2 a^2=-18$. The effective stress comes from the coupling of the field to rulers. Its first variation can have either sign even though the canonical energy density is positive.

The [count comparison](result.json) needs only four settings at three matched pilot positions. Under the stated calibration and rest profile it gives $[-19.372,-16.590]$. Without the rest hypothesis every coefficient can match these same readings. No oscillation, instability or curvature has been observed directly.

[Plan](PLAN.md) · [Reader](check.py) · [Independent checks](test_check.py) · [Metric and units](../COMPLETION.md)

[Paired input](PAIRING.md) · [Full constraint solution](NONLINEAR.md) · [Compact moments](MOMENT.md) · [Central clock and area](POLE.md) · [Paired entropy](BALANCE.md) · [Relay focusing](FOCUS.md) · [Directional response](../cone/DIPOLE.md)

## Shortest paths through the evidence

| Question | Result | What could decide it |
|---|---|---|
| Does the calibrated source survive a change of setting? | [One aperture](MASK.md) recovers the held direction. [One common gain](EQUAL.md) tests the raw prediction before any change of units. | Sharing a keep decision between two copies breaks the prediction. |
| Does this fix central gravity? | [Two proper comparisons](BALANCE.md) suffice within the sharp family. [A whole cone](SHELLS.md) leaves all ten Einstein entries free without an independent metric premise. | Rest and one nonorthogonal tilt at the same event, or a proof that the corresponding field coefficients use proper units. |
| Can observers reconstruct the physical field? | [Relative durations](REVERSAL.md) recover a candidate scalar. Ten clock pairs test both nonlinear equations on an open region. | Match the preparation signs, event and frame independently. Keep the eleventh response for a test. |
| Can we identify volume with the number of active answers? | [Use two bearings to predict a third](COUNTS.md). The nominal match at one position fails the spatial test. | A matched causal interval and a density calibration independent of the source. |
| Is the vacuum de Sitter? | [One proper area and 19 directional measurements](VACUUM.md) recover all 20 curvature entries at one event. | Check throughout the region and follow the same neighbours to test expansion. |

## Relation to established arguments

[Jacobson](https://arxiv.org/abs/1505.04753) links a first variation at fixed volume to Einstein gravity under vacuum and matter assumptions. The [v5 entropy calculation](BALANCE.md) instead tests paired changes of a specified ternary record. Identifying these with the physical entropy requires an independently calibrated area term. [Faulkner and collaborators](https://arxiv.org/abs/1312.7856) use ball entanglement and a holographic entropy dictionary to obtain the linearized field equations in AdS. Neither the AdS boundary conditions nor that dictionary follows from the shared pilot records. The [one-cone calculation](SHELLS.md) quantifies what the angular measurements alone leave free. [Counting matched events](COUNTS.md) tests whether an additional causal-set volume identification is available.

## 2a · What the receivers compare

Use the [registered Level 202 v5 source and pilots](../README.md#2a--who-compares-what), job 20261216-v5-r13952-02, seed 2026120202, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The archive supplies the opening. This reanalysis uses the [simulated follow-up](../receipt.json). D and B at 1600534782 and 1600534777 supply the activation differences that H at 1600534556 can compare **with** the pilot setting. Every miss after the preparation heralds counts. One opportunity is the marked shutter exposure. No filter step supplies a proper duration.

Take the rest frame and filters 10, 9, 8 in that order. Their spatial tilts are
$$
 w_1=\tfrac47(1,-1,0),\quad w_2=\tfrac47(0,1,1),\quad w_3=w_1+w_2.
$$
All three have $\gamma=9/7$, $|w|^2=32/49$ and $w\cdot v=0$ for $v=(7,7,-7)/16$. Hence each cut labels exactly the same three chart events at $0,v,-v$. These are actual pilot programs 0, 55, 50. Physical matching of events between settings is supplied.

Let $L=6F$, where $F$ is the observed active difference times $18/d^2$ for certified gain $d$. Write $\Delta L=[L(v)+L(-v)]/2-L(0)$. Compare $C=\Delta L_0$ from the first rest bank with $P=\Delta L_1+\Delta L_2-\Delta L_3$ from the three separate second banks. The algebra below predicts $P=C$ for the cubic field. Those counts are withheld from this prediction and were available for previous analyses.

| Source | Rest $C$ | Held $P$ | $P-C$ | Massless residual $P-97C/49$ |
|---|---:|---:|---:|---:|
| Sharp | $-2.24310\pm.04423$ | $-2.24535\pm.16038$ | $-.00225\pm.16637$ | $2.19507\pm.18273$ |
| Independent fair mixture | $-.00414\pm.04423$ | $-.00977\pm.16038$ | $-.00563\pm.16637$ | $-.00157\pm.18273$ |

For each frame with $N$ offers per station and $A=18/d^2$, the [paired sampler](../README.md#statistical-scope-and-replay) gives a variance bound $54 A^2\min(1,d(\gamma+|w|))^2/N$ and a maximal centred increment $12 A/N$ for the coefficients $(-6,3,3)$. Apply Bernstein to each combined contrast with tail exponent 30. The union bound for ten fixed comparisons is $20e^{-30}<2\cdot10^{-12}$, conditional on the simulated count model. Calibration errors are outside these intervals. The mixture does not separate the alternatives.

## 2b · A dynamical completion and its limitation

Use the unit de Sitter chart and signature of [REGION](../REGION.md). Write
$$
 D=\nabla^2-g\Box-3g,\qquad H=s(B^2-\delta/7),\qquad \delta=p^2.
$$
Here $\nabla^2$ is the Hessian, $s=X_4$, $B=p(X)$ and $p=(1,u,0)$ is a covector. Since $Ds=0$, $\Box s=-4s$ and $\Box(sB^2)=2\delta s-18sB^2$,
$$
 \Box H=-18H,\qquad T=\tfrac12 DH,\qquad \operatorname{tr}T=21H .
$$
This removes the degree-one ambiguity even for the mixture. The last identity gives a field reconstruction directly from a known common tensor. A traceless variation fails wherever $H\ne0$.

For an explicit realization take the following action in dimensionless units with a positive overall coefficient,
$$
 \int\sqrt{-\hat g}\,[\hat R-|d\phi|^2_{\hat g}-2U(\phi)],
 \qquad U=3-9\phi^2+8\phi^4=15/32+8(\phi^2-9/16)^2 .
$$
The canonical energy seen by a unit timelike observer is half the sum of squared temporal and spatial derivatives plus $U$. At $\phi=0$ the stress is pure vacuum $-3\hat g$ and $U'=0$. At first order take $\dot{\hat g}=0$ and $\dot\phi=\psi=4\alpha H/7$. Both field equations hold since the canonical source has zero first variation and $\Box\psi=U''(0)\psi$.

**A necessary extra rule in this realization** is that clocks and rods read $g_{\rm obs}=e^{-\phi/2}\hat g$. Thus $\dot g_{\rm obs}=-\psi g/2$ and
$$
 \delta(G+3g)_{\rm obs}=\tfrac12D\psi=\frac{4\alpha}{7}T.
$$
The added multiple of $s g$ and the mixed correction in [COMPLETION](../COMPLETION.md) are Lie derivatives. The source normalization there takes $\alpha=1/(3\pi)$, giving the coefficient $1/(42\pi^2G_N)$ of $T$ in dimensionless components after dividing by $8\pi G_N$. **No choice of $\alpha$ follows from the wave equation.** With clocks reading $\hat g$ there is zero first-order response.

One can also vary directly in the measured metric. With $J=e^{\phi/2}$, substitution of $\hat g=Jg_{\rm obs}$ and integration by parts give $JR-(5/8)J|d\phi|^2-2J^2U$ in its volume element. The scalar equation at first order is
$$
 \tfrac54\Box\psi+33\psi+\tfrac12\delta R=0 .
$$
The metric trace gives $\delta R=\tfrac32(\Box+4)\psi$, so the same wave equation follows. Omitting curvature feedback would change its coefficient. The conformal change of variables is the familiar scalar–tensor construction [illustrated by Chiba, equations 4–6](https://arxiv.org/pdf/astro-ph/0307338#page=2). Here the potential and matter coupling are explicit choices.

**Minimality within this class.** Take any finite set of independent scalar normal modes at a constant vacuum, with $\Box\psi_i=\lambda_i\psi_i$, and a smooth common conformal coupling of the rulers. The canonical scalar source varies only at second order after the vacuum term is moved to the left. The effective trace is a linear combination of $(\Box+4)\psi_i$, hence is annihilated by $\prod_i(\Box-\lambda_i)$. Applied to $21H\ne0$ this forces some $\lambda_i=-18$. One mode suffices. No collection with all $\lambda_i\ge0$ works on an open region under these assumptions. Positive energy does not stabilize the reference at the local maximum. The cubic mode itself can grow as $\cosh(t)\sinh^2(t)$ along $X=(\sinh t,0,0,0,\cosh t)$ for the sharp source. Use the linearization only on bounded patches. This excludes neither driven fields nor varying backgrounds.

## A held comparison without specifying a time derivative

Test the scalar hypothesis $L_n=(D\chi)(n,n)/(2s)$ with $\Box\chi=\lambda\chi$ and a common gain absorbed in $\chi$. Only on the rest cut impose
$$
 \chi(0,z,s)=s z^t M z+\ell(z,s)
$$
for arbitrary symmetric $M$ and ambient linear $\ell$. The rest constraint $2sL_0=(\Delta_{S^3}+3)\chi$ is independent of $\lambda$. The assumed form reproduces precisely the centred quadratics $L_0=\operatorname{tr}M-6z^tMz$ measured by [paired signs](../PAIRS.md). It is forced if that profile holds on the entire round three-sphere with smooth extension, since only degree one is in the kernel. A finite patch by itself does not imply that extension.

Put $\rho=v^t Mv$, so $C=-6\rho$. For each unit spatial $a$ along a tilt, $a\cdot v=0$. Twice differentiating the rest data on $(z,s)\cos t+(a,0)\sin t$ gives
$$
 \Delta\big(\chi/s\big)=\rho,\qquad
 \Delta\big(\nabla^2_{aa}\chi/s\big)=-3\rho .
$$
The linear ambiguity cancels. The spatial stress contrast along $a$ is therefore $-(\lambda+6)\rho/2$. The mixed time derivatives are free. They cancel from $P$ because the $\gamma$ factors agree and $w_1+w_2=w_3$. This yields
$$
 \boxed{P=\left(1+\frac{32}{49}\frac{\lambda+18}{12}\right)C}.
$$
Each pair among the three tilts is linearly independent. With unrestricted mixed derivatives no pair alone suffices for this cancellation. The reader bounds $\lambda$ from the intervals for $P-C$ and $C$ when the latter omits zero. The test uses neither an assigned velocity nor a temporal evolution of the pilot.

**Control outside the profile.** At each of the three events prescribe zero scalar value and gradient, zero initial velocity and an arbitrary spatial Hessian $K$. Any $\lambda$ then gives $2sL_0=\operatorname{tr}K$ and $2sL_i=\gamma^2\operatorname{tr}K+K(w_i,w_i)$. The three spatial quadratic readings determine the symmetric form on their common plane. The perpendicular entry fixes the trace. Disjoint smooth initial bumps can carry all three jets, so the same twelve readings alone permit every $\lambda$. The [test](test_check.py) checks the rank and independently differentiates the restrictions with arbitrary velocity and linear data.

At the instrument level $w_i\cdot v=0$ makes the signed spatial projection onto $v$ invariant, so the calibrated sharp comparison gives $P=C$ even without any equation of motion. Identifying this input with a physical stress requires the common calibration and the field hypothesis. The result supplies a consistent dynamical model and a conditional test of its coefficient. It does not identify a unique matter species, a clock response, a horizon entropy or a gravity mechanism.

## A fixed-volume check on the entropy interpretation

The coefficient $J$ of $R$ weights the curvature derivative of the action. A [Noether charge](https://arxiv.org/pdf/gr-qc/9403028#page=13) with area factor $J\,dA_{\rm obs}=dA_{\hat g}$ has zero first variation on a fixed surface in this gauge. An area-only entropy law for the measured metric needs a separate argument.

For a sharp ray, even the **sign** changes if one tries that weighting at fixed measured volume. On a centred ball of angular radius $r$ in the rest cut, put $R=\sin r$. In the gauge $\dot{\hat g}=0$ the mean of $\psi$ on the rim is $4\alpha\cos r\, R^2/21$. Compensation for the measured volume change requires integrated outward displacement $\tfrac34\int_B\psi\,dV$. Thus, in unit-radius areas,
$$
 \delta\!\int_{\partial B}J\,dA_{\rm obs}\bigg|_{V_{\rm obs}}
 =\frac32\cot r\int_B\psi\,dV
 =\frac{8\pi\alpha}{35}R^4\cos r
 =-\frac32\,\delta A_{\rm obs}\big|_{V_{\rm obs}}.
$$
The last equality subtracts the explicit rim term $\tfrac12\int_{\partial B}\psi\,dA$ to recover the [ordinary area](../SCREEN.md#2b--area-at-fixed-volume). The Noether formula for a stationary horizon supplies no mandate to use it for this finite ball. This calculation distinguishes the two proposed functionals at the same volume.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -W error -m "$m.check"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_check"
~~~
