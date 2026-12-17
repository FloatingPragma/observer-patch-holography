# An angular survivor test from the same eight homes

[Plan](PLAN.md) · [code](kernel.py) · [verified receipt](receipt.json) · [tests](test_kernel.py)

**Result.** A marked transition between scatter words gives the entire three-dimensional scalar constraint at first order under a conformal ruler calibration. An extra clock comparison after a native pair return gives the same limiting operator. The pair return alone fails a dimensionless two-mode test. Neither transition proves that observers must use that ruler. A lifetime alone cannot normalize the interaction strength.

## 2a · What the observers read

[Displaced balls](DISPLACED.md) · [Local action and stopping cost](GAIN.md) · [Exposure rates under loss](RATES.md) · [One accepted report](../raytensor/LOCAL.md) · [Radial response and the gravity test](../raytensor/COMPLETION.md)

Use [the Level 202 v5 opening](../../../../../cloud/receipts/level202-r13952/manifest.json), job `20261216-v5-r13952-02`, seed 2026120202, shot 0, fork 204. The manifest SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a` and the extract is `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Add 1600534000 to 782, 777, 730, 731, 728, 776, 729 and 550 for D, B, A, C, X, Z, U and T. Only the opening comes from the archive. The transitions below are simulated follow-ups, conditional on the five stock transfers succeeding (probability .999583) and fresh heralded launches where specified.

* Preserve the [balanced centre and displaced programs](../scatter/RADII.md). The active D and B inputs return the same three sign means $u$ on separately marked copies. Centre, plus and minus give $0$ and $\pm(1/2,1/2,0)$. The inactive report is kept in the source ledger. The spatial calibration uses only marked copies. Give each program weight $1/2$ when comparing opposite changes of activation at the two displaced settings. Per unit change the signed launch measure is $\sigma=(\delta_+-\delta_-)/2$. This has zero radial signature and dipole $(1/2,1/2,0)$. A measured change of $1/16$ multiplies the response by $1/16$.
* Compare the [three independent clock renewals](../scatter/REDISTRIBUTION.md). Each has rate $\nu_j=\sqrt{(1-u_j^2)/2}$. Thus $N=\sqrt{2(\sum_j\nu_j^2-1)}=\sqrt{1-|u|^2}$. The experiment uses a separate clock pilot and sign pilot on matched copies. A transition counts a marked comparison. No visit number is interpreted as universal time.
* Propose words by the [fair scatter program](../scatter/README.md). In its weak mixing limit the signs have uniform law $\mu(dv)=3\,d^3v/(4\pi)$ in the ball. The proof below takes that limit at fixed gate order $m$, with calibration errors taken to zero. In the finite trial there are 65,536 proposals of 64 turns, $2^{24}$ admitted signs and the same number of independent renewal outcomes per axis per proposal, simulated by their binomial laws. The three anchors use their exact limiting means in the gates and separate renewal checks. Pilot probabilities and clocks are clipped to physical intervals. Seventeen proposals have a clipped zero clock. Each has zero reflected acceptance. The finite catalogue uses the first 253 strictly positive pilot clocks and three anchors.
* The only extra marking for the first construction is a comparison of recorded numbers with common fair tickets. The second uses word and adjoint, then a clock race. These are two choices of apparatus. Full costs of providing copies and computing settings are outside the source energy.

## 2b · Exact transverse prediction

Write $x=(N,u),\ y=(M,v)$ on the unit upper three-sphere. Set
$$
 p_\pm=(1+u\cdot v\pm NM)/2,\qquad K=p_+^m-p_-^m .
$$
Keep a proposal if the largest of $m$ independent uniform tickets is in $(p_-,p_+]$. This implements a nonnegative symmetric weight. Clipping both thresholds still gives $0\le K\le mNM$ by the mean value bound. No radius or sphere volume weights are needed to sample the next admitted word.

**Why survival gives this rule.** Let $d\tau=dV/(2\pi^2)$ on the full unit sphere, with $dV$ its volume. The isotropic endpoint law $p_+^m d\tau/c_m$ has $c_m=(3/2)_m/(3)_m$ using rising products. Reflect the lower hemisphere across the equator and subtract it. On the upper hemisphere the positive remainder $P(dy)=K\,d\tau/c_m$ has total at most one. Missing probability kills the trajectory. Odd extension converts $P$ into the full isotropic average. Since $(1+x\cdot y)/2$ has tilted beta law $(m+3/2,3/2)$, $PN=\lambda N$ for $\lambda=m/(m+3)$. Strict interior positivity and finite rank give the simple top mode. Conditioning a finite initial segment on long survival gives
$$
 Qf(x)=P(Mf)(x)/(\lambda N).
$$
Indeed the powers of $P$ on the remaining constant survival test converge after rescaling to a positive multiple of $N$. Now $\mu=(3\pi/2)M\,d\tau$, so the direct ticket has mean $(3\pi/2)c_m\lambda N$ and its successful step is exactly $Q$. Detailed balance gives $\pi_*(dx)=N^2dV/Z,\ Z=\pi^2/4$. Radially this is proportional to $\sin^2(2\chi)\,d\chi$ for $r=\sin\chi$.

There is also a genuine killed ticket built from the same proposals. Keep with probability $K/(mM)$ or die. Its continuous operator is $(3\pi/2)c_m P/m$, changing the survival cost but leaving $Q$ unchanged. The finite panel tests the actual top mode of this version. The normalized inner product with the clock vector is .99678. The finite panel has no assumed exact sphere quadrature. Direct tickets and long survivors there are separate comparisons.

**Two independent modes.** For distinct $i,j$,
$$
 Q u_i=d_m u_i,\qquad Q(u_i u_j)=b_m u_i u_j,\qquad
 d_m=\frac{m-1}{m+4},\quad b_m=\frac{(m-1)(m-2)}{(m+4)(m+5)}.
$$
Condition on $t=x\cdot y$. The transverse component has mean zero and covariance $(1-t^2)(I-xx^\top)/3$. Applying it to $y_0 y_i$ and $y_0 y_i y_j$ gives multipliers $(4t^2-1)/3$ and $2t^3-t$. The beta moments divided by $\lambda$ give the displayed values. `moments` uses rational arithmetic. `cubature` independently integrates the odd extensions against the full sphere product rule for degree through $m+3$.

At order four the plus program gives the following two admitted averages.

| Comparison | $u_x$ | $u_xu_y$ |
|---|---:|---:|
| Reflected limit | .18750 | .02083 |
| 20,473 admitted proposals | .18922 | .02098 |
| Direct native limit | .25000 | .04167 |
| Direct native weights on finite words | .25116 | .04373 |

The first empirical averages use the recorded pilots. Each signed entry is bounded by one. At the stated admit count the distribution-free two-sided 99% sampling error bound for an individual entry is $\sqrt{2\log(200)/20473}<.023$ about the finite pilot experiment. This bound omits the systematic difference from the infinite calibration and mixing limits. The native weighted row is a probability calculation.

**A held comparison.** At fixed order four freeze the 256 settings, transition matrix and pilot readings before the terminal signs. Predict the difference divided by two in the fresh X sign after two transitions from the opposite launches. The guess uses the calibrated matrix and the terminal sign law. The check independently samples admissions, failures and endpoints in batches. There are $2^{18}$ paths per launch.

| Rule | Predicted | Read | Randomize terminal high bit |
|---|---:|---:|---:|
| Reflected | .05805 | .05892 | −.00043 |
| Long survivor | .05716 | .05610 | .00023 |
| Native pair | .14037 | .14134 | .00138 |
| Native with clock race | .29689 | .29576 | .00024 |

Each contrast has conditional two-sided 99% sampling radius $\sqrt{\log(200)/2^{18}}<.00450$. The survivor row is sampled from its spectral conditional law with no raw trajectory cost estimated. Other rows keep failed proposal counts. Independent fair high-bit X and Z flips, implemented by complete swaps and double phase turns, erase both selected angular moments while preserving every radius exactly. The controller changes only the terminal setting. This demonstrates why radial agreement alone cannot validate the angular response.

## Native return and one extra clock comparison

Start a fresh heralded odd DB launch. Apply the first word and the physical inverse of the second. Measure every sharp endpoint. In the four-dimensional odd basis a return to D or B has probability $s=|z^\dagger w|^2$ for word columns $z,w$. `record` replays all nine comparisons of the three matched launches with the pinned first three random words. It checks the full eight-site generators, fields $(0,0,0,0,1,0,-1)$ and the electric phase $2/108$ on every visit. Three positive repeats implement an inverse exchange up to this common phase. All the power tests use fresh copies. The probability that $m$ copies all return is $s^m$. The uniform complex-sphere limit has average acceptance $6/[(m+1)(m+2)(m+3)]$.

For the accepted proposal, choose the irrelevant overall phase so that $w=\sqrt s\,z+\sqrt{1-s}\,\xi$, where $s$ has beta law $(m+1,3)$ and $\xi$ is uniform on the complex unit sphere orthogonal to $z$. Let $A_j$ be the three high-bit signed tests, with $\{A_i,A_j\}=2\delta_{ij}I$. Write $u_j=z^\dagger A_jz$ and $v_j=w^\dagger A_jw$. The first two moments follow by expanding this decomposition. With $P=I-zz^\dagger$, $E[\xi\xi^\dagger]=P/3$ and the squared tensor moment is $(P\otimes P)(I+\mathrm{swap})/12$ by unitary symmetry and trace. Hence
$$
 E[v_i]=\frac m{m+4}u_i,\qquad
 E[v_iv_j]=\frac{m(m-1)u_i u_j+2(m+2)\delta_{ij}}{(m+4)(m+5)} .
$$
The ratio of quadrupole loss to dipole loss exceeds the reflected ratio by $(m+14)/[10(m+5)]$. A common change of time unit cannot correct both.

Write $A=I-uu^\top$. On smooth tests away from the rim the limit of $m(Q_{\rm raw}-I)$ is
$$
 L_0=A:\partial^2-4u\cdot\partial.
$$
Indeed $mE[(v-u)(v-u)^\top]\to2A$ and the third absolute moment is $O(m^{-3/2})$ by the bound $|v-u|\le C\sqrt{1-s}$. The isotropic sphere step on the full three-sphere instead has $m(T-I)\to\Delta$ by its beta moments. Reflection terms decay exponentially on compact interior sets. Since $\Delta N=-3N$,
$$
 m(Q-I)H\longrightarrow L H
 =N^{-1}(\Delta+3)(NH)
 =\Delta H+2\nabla\log N\cdot\nabla H
 =A:\partial^2H-5u\cdot\partial H.
$$

After a raw proposal let the two calibrated clocks compete. Move with probability $M/(M+N)$, holding the old word otherwise. For example, toss a fair selector and test the selected clock probability, repeating until one passes. Clock probabilities here come from matched pilots. Each raw proposal counts one race opportunity, including holds. Rates of failed attempts and elapsed times are separate data. This rule uses no sphere overlap or angle between the words. The finite equilibrium is proportional to the raw row sum times the local clock. In the uniform-word limit it projects to $N\,d^3u$. With twice the exposure, $2m(Q_{\rm race}-I)$ has limit $L_0+(A\partial\log N)\cdot\partial=L$ since $2M/(M+N)=1+\tfrac12\partial\log N\cdot(v-u)+O(|v-u|^2)$. The independent `continuum_check` in the receipt samples the tilted beta law directly, separate from the 64-turn trials.

Another conditional construction on the open hemisphere kills the limiting raw process at rate $\tan^2\chi/4$. Direct differentiation gives $(L_0-\tan^2\chi/4)\sqrt N=-3\sqrt N/2$. Its positive transform gives $L$ again. This local identity assumes the indicated killing and does not assert a discrete horizon limit. Even a constant extra killing shifts the loss with no effect on the conditioned paths.

## Source normalization and geometric implication

All distances below are in units of the background curvature radius $a$. Take the unit sphere spatial metric $g_0$, $r=|u|=\sin\chi$, and $dV$ its volume form. A proposed ruler is $g=a^2 e^{2\epsilon h}g_0$ with $h=NH$. Assume vanishing background extrinsic curvature. The first variation of the normal Einstein constraint is
$$
 \delta G_{nn}=-2a^{-2}(\Delta+3)h,\qquad
 d\sigma=-\frac1{4\pi}\operatorname{div}(N^2\nabla H)dV
        =-\frac{\pi}{16}LH\,d\pi_*.
$$
The first formula follows from the conformal scalar variation in three dimensions and the Gauss constraint. The second specifies the dimensionless normalization to test. If the activation source independently measures $Ga^2N\,\delta\rho\,dV$, these two equations give $\delta G_{nn}=8\pi G\,\delta\rho$. In a concentric region the integrated source is $-r^2N^2\partial_\chi H$ at its boundary for radial $H$. Angular dependence requires the full divergence.

For a finite positive reversible matrix $Q$, let $V$ be signed visits per equilibrium fraction, with the constant part removed on a closed catalogue. Equivalently
$$
 \pi_{*,i}[(I-Q)V]_i=\sigma_i,\qquad \pi_*\cdot V=0.
$$
Reversibility gives this equation by summing forward visits from $\sigma$. For a stopped catalogue one restricts $Q$ to the interior with zero exterior value, keeping the original equilibrium weights. If $Q-I$ approximates $cL$, use $H=(16/\pi)c V$ to match the stated normalization. The finite equation is then exact for $(Q-I)/c$. For the clock race this limit is a consistency statement on smooth interior tests. The reflected construction also controls the entire response to the opposite point sources as follows.

* Reflected steps give $c=1/m=(1-\lambda)/(3\lambda)=(1-d_m)/(1+4d_m)$. The last expression can be calibrated by an independent one-step angular reading without measuring the field response. Native races give $c=1/(2m)$ asymptotically.
* For the [radial ladder](../survival/PLAN.md) with interval $\delta\chi$, $c\sim\delta\chi^2/4$ and the leading loss is $4c$. Dividing that loss by the local action $k=\pi/4$ yields the factor $(16/\pi)c$. Transferring this prescription unchanged to the normalized full-sphere step gives only $3\lambda/4$ of the required factor, tending to $3/4$. The killed ticket has yet another loss. A constant independent chance to discard a path changes all those losses while preserving the conditioned walk. A native angular exposure calibration and a physical action-to-ruler conversion have distinct roles.
* A closed finite walk annihilates constants. The co-loaded signs have unit total and fail the closed equation by exactly one. At the aperture $r<7/8$ the finite reflected panel has 172 retained settings and 5.790706 mean visits per positive launch. All unit input exits. The signed transfer on the closed panel restores the prescribed dipole and zero total. These are conservation checks on the measured transition matrix. The held two-step readings test that matrix independently. They do not independently verify the ruler $h=NH$.

### All angular modes, including the two localized sources

Take the limiting proposal law at each $m$. For a finite signed measure $\sigma$ of zero total with $\int N^{-1}d|\sigma|<\infty$, define
$
 \Psi_m\,d\pi_*=\frac1m\sum_{j\ge1}\sigma Q^j .
$
The initial contact would add $\sigma/m$, which vanishes in total variation. Excluding it leaves only the contribution of subsequent comparisons, a density even for point launches. Then $\Psi_m\to\Psi$ in $L^2(d\pi_*)$, with zero mean and $-L\Psi\,d\pi_*=\sigma$ weakly in the interior. Thus $H=16\Psi/\pi$. This controls all angular modes together. The finite catalogue alone does not assert the same limit as $m$ increases.

**Proof.** Use real unit spherical harmonics $Y_{\ell j}$ orthonormal in $d\tau$ and odd under equator reflection. The functions $e_{\ell j}=Y_{\ell j}/(2N)$ on the hemisphere form an orthonormal basis in $d\pi_*$, by odd extension. The degree-one mode is constant after division. At degree $\ell$ the eigenvalue of $-L$ is $D_\ell=(\ell-1)(\ell+3)$.

For completeness average a degree-$\ell$ harmonic over directions at fixed $t=x\cdot y$. The average is $Y_{\ell j}(x)P_\ell(t)$ with $P_\ell(1)=1$. Indeed this average is polynomial in $t$ of degree at most $\ell$, orthogonal to lower powers against $\sqrt{1-t^2}\,dt$ by harmonic orthogonality. The polynomial
$
 P_\ell(t)=\frac{(-1)^\ell(1-t^2)^{-1/2}}
 {2^\ell(3/2)_\ell}\,\partial_t^\ell(1-t^2)^{\ell+1/2}
$
has exactly these properties by parts and the endpoint limit. Integrating by parts against $p^m$, $p=(1+t)/2$, gives zero above degree $m$. Otherwise it gives
$m^{\underline\ell}\,E[(1-p)^\ell]/(3/2)_\ell
=m^{\underline\ell}/(m+3)_\ell$
under the tilted beta law, with the underline denoting the falling product. Dividing by the degree-one eigenvalue therefore gives
$
 \rho_\ell=\prod_{j=1}^{\ell-1}\frac{m-j}{m+3+j}
 \quad(1\le\ell\le m),\qquad \rho_\ell=0\quad(\ell>m).
$
For $\ell\ge2$ the coefficient of $\Psi_m$ is $\sigma(e_{\ell j})$ times
$
 g_{\ell m}=\frac{\rho_\ell}{m(1-\rho_\ell)}
 \ \le\ \frac1{D_\ell},\qquad g_{\ell m}\longrightarrow\frac1{D_\ell}.
$
For $\rho_\ell>0$, expand $1/\rho_\ell$ as the product of $1+(3+2j)/(m-j)$. The constant and linear terms give the lower bound $1+D_\ell/m$, and the bound is asymptotically tight at fixed degree.

Rotation invariance makes the full degree-$\ell$ sum of squares constant. Its integral is the harmonic dimension $\binom{\ell+3}3-\binom{\ell+1}3=(\ell+1)^2$. Restricting to odd modes and using the triangle inequality on their coefficient vector gives
$
 \sum_j|\sigma(e_{\ell j})|^2
 \le \tfrac14(\ell+1)^2\left(\int N^{-1}d|\sigma|\right)^2 .
$
This bound times $D_\ell^{-2}$ is summable. Dominated convergence proves the claim, and testing against smooth compactly supported functions gives the weak equation by harmonic expansion. The displaced pair has prefactor $1/2$. `green` evaluates its squared error bound through $\ell=m+1$ and bounds the remaining sum of $(\ell+1)^2/D_\ell^2$ by $1/[(m+2)(1-4/(m+3)^2)^2]$. The resulting $L^2$ bounds on $\Psi_m-\Psi$ at $m=4,16,32$ are .428, .305 and .259. There is no claim of uniform convergence at a point source or at the horizon.

### Conditional fixed-volume reading

The conditional implication concerns off-centre balls too. For any geodesic ball wholly within the calibrated domain let $W=(\cos s-\cos R)/\sin R$, with $s$ the unit distance from its own centre. Then $(\Delta+3)W=-3\cot R$, $W=0$ and $\partial_n W=-1$ on the rim. Integrating by parts gives
$$
 -\delta A|_V
 =a^2\left[6\cot R\int_B h\,dV-2\int_{\partial B} h\,dA_0\right]
 =8\pi a^2\int_B (W/N)\,d\sigma .
$$
The volume correction uses the background area slope $2\cot R$ in unit coordinates. This is the scalar, time-symmetric first variation for smooth sources.

**A signed prediction invisible to a radial survey.** In the unit sphere the opposite displaced settings have dot product zero and hence separation $\pi/2$. Place two balls of angular radius $\pi/8$ at those settings. Both remain strictly inside the hemisphere. Take smooth source patches concentrating at the displaced settings after taking the first variation. The balls then give respectively
$
 \frac{-\delta A|_V}{8\pi a^2}=
 \pm \frac{\tan(\pi/16)}{\sqrt2}=\pm .14065228\ldots
$
per unit common transfer parameter, or opposite linear contributions of magnitude .00879077 at $1/16$. Every origin-centred ball gives zero for mirror-matched patches. The limit uses the continuous weight $W/N$ on the source patches. It avoids treating the exponential of a singular point response as a regular metric. These two area readings are held predictions conditional on the physical calibration, with no claim that the simulated terminal signs measured them. The result needs the same observer ruler to track $h$ in all directions and the same measured stress calibration. The simulation establishes alternative transition laws, angular comparability, a conserved signed source and their low-mode tests. It leaves open which operation changes a shared physical ruler, its absolute strength, and the remaining stress components.

## Replay

Run from the repository root, with single-thread linear algebra if needed.

```sh
mod=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk
.venv/bin/python -B -W error -m "$mod.kernel"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skywalk
```

The first command checks the receipt without rewriting. Add `--write` to regenerate the rounded values.
