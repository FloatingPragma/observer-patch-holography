# How the two clocks fix the first variation

[Registration and records](README.md#2a--who-compares-what) · [Costs and bounds](MEASUREMENTS.md) · [Central calibration](CENTRE.md) · [Formal implications](Agreement.lean)

## 2a · One reference history, two measures

At polar contrast $r$ set $s=\sqrt{1-r^2}$. Use [the A,C record clock](../../skytime/README.md). A polar disagreement occurs with probability $d=s^2/2$. Update two independent transverse fair tallies whether or not it occurs. Write a tick at the first disagreement or return to equality of the tallies. Record disagreement on simultaneous triggers. For the waiting time $T$ in pairs the return formula gives
$$
 c_j={2j\choose j}4^{-j},\qquad
 \Pr(T>j\mid r)=c_j(1-d)^j,\quad
 \mathbb E(T\mid r)=d^{-1/2},\quad
 \Pr(\text{disagreement stop}\mid r)=d\mathbb E(T\mid r)=\sqrt d.
$$
The last equality counts the chances to disagree while the cycle is live. No independence between the stopping time and stopping mark is presumed.

Draw one [scatter word](../../scatter/README.md) per cycle, held until the next tick. In its uniform solid-ball limit $d\mu=3\,d^3y/(4\pi)$, $r=|y|$. The [transpose test](../transpose/README.md) implements the disagreement chance without using $r$. The long-record tick fraction is
$$
 \beta^{-1}=\mathbb E_\mu T=\sqrt2\int_0^1\frac{3r^2\,dr}{\sqrt{1-r^2}}
 =3\pi\sqrt2/4.
$$
For any bounded recorded function, sum it over a cycle and divide totals by elapsed *opportunities*. The strong law applied to independent cycles gives
$$
 dP_{\rm pair}=\beta\,d\mu/\sqrt d = dV/\pi^2,\qquad
 dP_{\rm hit}=\sqrt d\,d\mu/\mathbb E_\mu\sqrt d
             =4s^2 dV/\pi^2,\qquad dV=d^3y/s .
$$
Here $dV$ is exactly the volume element of the [statistical hemisphere](../../sky/METRIC.md). The second measure is the pilot measure $d\pi_*$ of [the original journal](../SCREEN.md). One disagreement stop occurs per eight pairs on average. Sampling launches, pairs and disagreement stops gives squared-radius means $3/5$, $3/4$ and $1/2$ respectively. The receipt brackets the middle value in [.7499977, .7500023]. These are record counts. Their interpretation as physical volume requires identifying the ruler.

Use a bounded waiting time first, then the scatter limit, then remove the bound. An atom at $r=1$ in a finite word catalogue can give infinite mean. For the virtual limiting comparator take the largest of three fair ranks as the radius, which has distribution $r^3$. This implements a limiting supply, with no desired clock rate in the draw. Changing the pilot on every **pair** gives a constant averaged disagreement probability $1/5$ and rate $1/\sqrt5$. It would spoil the normalization.

## The mark and the ruler

Denote by $\ell=s/\sqrt2$ the fixed-setting disagreement stop fraction. Take a fresh mark at reference intensity $\beta$ and an independent local mark at intensity $\ell$. The count simulation uses independent samples of the calibrated reference fraction. An exact alternative is to run fresh cycles up to a disagreement stop and keep that cycle if it stopped immediately and a fresh $5/8$ herald succeeds. The chance is $(5/8)(1/5)/\mathbb E_\mu\sqrt d=\beta$ and the expected cost is eight pairs. This identity is specific to the limiting distribution. Serial samples of two unsynchronized renewal clocks do not supply independent trials.

Let $p=1/2+v$ be the H activation probability on an accepted comparison. Confirm two independent labels, retrying a split. The resulting probability is $p^2/(p^2+(1-p)^2)$. Substitute a fair answer on noncoincidence. The opening probability is therefore
$$
 Q=\tfrac12+\frac{2\beta\ell v}{1+4v^2}.
$$
Using the original $v=E q(y)$ gives $h=\partial_E Q|_0=z s q$, with $z=\sqrt2\beta=4/(3\pi)$. The earlier [exit-four reader](../LOCAL.md) had $4s q$. The factor between them is now determined by the two clocks and the confirmation rule. Using one label gives half the new response.

For a fresh local clock use **one** opening for both signs in a polar pair, with independent transverse returns on every pair. Its disagreement probability is $Q s^2/2$. Its rate $\nu$ relative to the central vacuum clock of rate $1/2$ gives
$$
 N=2\nu=s\sqrt{2Q}.
$$
A relative lapse to the intervened central clock is $N(y)/N(0)$ instead. The first derivative of its log subtracts the central response. If the two signs have separate gates and disagreement requires both openings, the rate becomes $Qs/\sqrt2$. Its squared lapse relative to its own vacuum is $4Q^2$, twice the first variation of $2Q$. This control keeps the single-sign aperture frequencies fixed.

Keep blanks. Optimizing the sign axis in the ternary probabilities $(Q(1\pm m)/2,1-Q)$ gives the normalized information metric
$$
 \gamma_F=2Q\gamma+\frac{2\,dQ\otimes dQ}{Q(1-Q)},\qquad
 \gamma=dy^2+\frac{(y\cdot dy)^2}{s^2}.
$$
Indeed the information in $Q$ and in a conditional sign adds. The sign information at fixed axis $e$ is $(e\cdot dy)^2/(1-(e\cdot y)^2)$. Maximizing it gives $\gamma$ by the inverse of $I-yy^\top$. The term from variable $Q$ starts at second order about the fair reference. At fixed aperture the relative length is $\sqrt{2Q}$. One can realize the same factor by independent records. Make the opening itself the stopping trigger against an independent transverse return. Its chance of being the terminal cause is $\sqrt Q$. Thus joint success of two or three independent copies relative to the fair reference gives $2Q$ or $(2Q)^{3/2}$. Their log derivatives are $2h$ and $3h$. Their use as spatial area and volume assumes independent spatial directions. No number of spatial directions follows from a single scalar rate.

## 2b · Fixed volume and the local tensor

Use the equilibrium comparison on a cut. The [two-sign admission](../UNIFORM.md) and the source moments give $q(y)=(|b|^2/6-(b\cdot y)^2)/28$ for the normalized boosted vector $b$. The function $h=zs q$ extends to a homogeneous harmonic cubic on four Cartesian coordinates after replacing the constant by $|Y|^2|b|^2/6$ with $Y=(y,s)$. Hence $\Delta_\gamma h=-15h$. This holds for all six linear combinations of the quadratic coefficients.

On a round aperture of centre $C$, angular radius $r$ and $R=\sin r$, let $c=\cos r$. For $h_0=h(C)$ the mean at angle $\theta$ from $C$ is $h_0\cos\theta(1-2\sin^2\theta)$. Expand the cubic in the central direction and average over the three tangent axes and their antipodes. Harmonicity gives this mean. Integrating the volume and rim derivatives on the statistical metric gives
$$
 V'/(4\pi a^3)=(R^3-6R^5/5)h_0,\quad
 A'/(8\pi a^2)=R^2 c(1-2R^2)h_0 .
$$
Since $dA_0/dV_0=2c/(aR)$, subtracting the volume change yields
$$
 -\frac{A'|_V}{8\pi a^2}
 =\frac cR\frac{V'}{4\pi a^3}-\frac{A'}{8\pi a^2}
 =\frac45 R^4 c h_0 .
$$
An infinitesimal shape change of a round boundary contributes only through its mean normal displacement, so the subtraction is independent of that choice at this order.

Independently H uses only the original public labels. The [entropy proof](../SCREEN.md) with the smaller ticket $W/s$, $W=[C\cdot Y-c]_+/R$, gives the entropy derivative in bits
$$
 \frac{S'}{\ln2}=\int q\,\frac Ws\,d\pi_*
 =\frac4{\pi^2}\int W\,s q\,dV
 =\frac45 R^4 c h_0 .
$$
The last integral follows by inserting the same cubic spherical mean and $z=4/(3\pi)$. It uses no rim counts. Require a positive implementable ticket and positions covered by the analyzer. At the pole $h_0=zq(0)$, the case checked in [Agreement.stationary](Agreement.lean). A constant activation outside the centred quadratic space is not covered.

For a totally geodesic reference cut, first variations of the extrinsic quadratic terms vanish. The scalar curvature formula for $a^2(1+2E h)\gamma$ gives the normal variation
$$
 a^2 J_n=-2(\Delta_\gamma+3)h=24 h=\frac{32}{\pi}s q .
$$
This equals $8\pi G_N a^2\delta\rho$ from the [accepted action](../SCREEN.md#the-remaining-physical-comparison) using $G_N\ln 2=2\pi a^2$, $k=\pi/4$, $\Delta=2\pi a(2k/\ln2)$, volume $a^3\pi^2 w/(4s^2)$ and local duration $s\Delta$ per accepted offer of weight $w$. These units and the identification of the signed two-bank action as the whole source are assumptions. Ten compatible constraints at the common event determine every component by [Agreement.origin](Agreement.lean). A representative for the sharp first variation on the de Sitter chart is $k_{\mu\nu}=-sB^2g_{\mu\nu}/(21\pi)$ in the convention $g+2E k$. Add the cut registration $s|b|^2 g/(126\pi)$ as in [the geometric comparison](../COMPLETION.md). The [central reference](CENTRE.md) eliminates that registration term and extends the point result to finite drive.

### Relation to gravitational arguments

[Jacobson's argument](https://arxiv.org/abs/1505.04753) concerns first variations of entanglement at fixed volume about a locally symmetric vacuum. The calculation here uses the Shannon entropy of disclosed records and a specified finite set of perturbations. The two arguments share a small-ball identity. Applying the physical entanglement interpretation would need another identification. The all-ball constraints of [Faulkner, Guica, Hartman, Myers and Van Raamsdonk](https://arxiv.org/abs/1312.7856) motivate varying the cuts and normals. Their semiclassical holographic dictionary is an assumption of that result. It supplies no v5 duality. Likewise [causal set reconstruction](https://arxiv.org/abs/1903.11544) motivates looking for a counting measure in addition to the order. Dwell here counts prepared opportunities at settings. Matching it to events of [the shared causal history](../CHART.md) is open.
