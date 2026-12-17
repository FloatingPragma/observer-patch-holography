# Waiting after an inner field pulse

**The two homes detect a delayed response on three exterior contacts. Their present five Maxwell packets cannot be propagated by a free translation.** A single delayed comparison already distinguishes that registration from the translation of a normalized packet. Two successive waits give a stronger theorem for every fixed choice of five complete complex modes formed linearly from the same fourteen channels.

[Preparations](packet_map.md) · [Ordered readings](packet_weyl.md) · [Registered tests](light_weyl.md) · [Stationary pilots](outer_returns.json) · [Sign counts and clock marks](light_wait_signs.json) · [Reader](light_wait.py) · [Results](light_wait.json) · [Independent tests](test_light_wait.py) · [Lean identities](LightWait.lean)

## 2a · Preparations, signs and actual waits

Use `20261203-electric-seams-v1`, Level 202 `level202-r3000`, seed 2026120202. The mounted manifest has SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [local contacts](phase_chart.json) and [exterior survey](outer_chart.json) are taken from that run. The sign counts are simulated follow-ups on the [split action](../../openwave/joint_field/ACTION.md).

P (1549354416) and W (1549354392) repeat the [ten blind preparations](packet_returns.json). Each is a classical mixture of coherent releases on the nine-site tree. The five visits are PK, PV, PW with VX, WZ with XT and VH, then WY. The strict source at cut two writes 0 or +3 with equal probabilities. Both answers are retained and unread. No visit has a path mark. Only the generator uses the launch keys. All final sites are summed, including their actual parked electric offsets on the subsequent waits. The same split dynamics, charge balances, initial field, coherent control availability and matched copy preparations are assumed throughout.

The [packet bank](light_weyl_plan.json) has five ordinary tests centred at P,V,W,X,T and their five conjugates. Each test uses fourteen electric and magnetic channels. Keep every coefficient and nominal packet delay fixed. Immediately after visit five apply $W(\pm A/2)$ on both arms, then leave the charge parked. After $n$ further complete field waits interrogate $W(B/16)$ on one arm. Here $W(X)=\exp(iX)$. Use separate cohorts for the real and imaginary signs. For the inner bank measure all 100 ordered emitter/receiver pairs at one and two waits separately for each home. The exterior contacts below also cover lags zero and three.

The two earlier kicks differ only by sign. With $B_n(A,B)=[A,B(n)]/(2i)$ the two means satisfy
$$
 z_\pm=e^{\pm iB_n(A,B)/16} z_0,\qquad B_n(A,B)=8\arg(z_+/z_-)\pmod{16\pi}.
$$
The release and unread answer cancel. There is no time reversal or later adjustment of the pulse. The ratio alone determines a residue class. The independently computed shear responses below are all smaller than 12 in modulus, fixing this branch on the tested law. The rejection of a normalized free translate works on every branch.

## 2b · Shared events and a forecast from parked measurements

Each home uses its own [two-port standard](joint_plan.py), an undisclosed initial phase and an unknown number of prior idles. Ratios to the initial local mark select stops 5,6,7,8 uniquely among the first ten positive counts. P gives passive interval [.00842684,.00842944] and W [.00842672,.00842932] in their calibrated units, rounded outward. The initial alignment and association between a stop and its release are apparatus conditions. No absolute time or conversion to a Maxwell delay is inferred.

Use panel indices starting at zero. Both endpoints lie outside the launch tree on every contact. W2 and W3 share one station. P and W are separate panels.

| Electric readout | From station, port | To station, port | Response to VX/3 after two waits | After three |
| --- | --- | --- | ---: | ---: |
| P4 | 1549354369, 3 | 1549365826, 0 | −.107639 | −.292631 |
| W2 | 1549365830, 0 | 1549365836, 3 | +.055556 | +.145705 |
| W3 | 1549365830, 2 | 1549366153, 1 | 0 | +.011908 |

**Independent prediction.** Apply the electric kick $A=E_{VX}/3$, a member of the canonical basis of the registered span. For each exterior contact subtract the earlier parked X pilot from the parked V pilot, obtaining $h(n)$. Their initial electric difference is a directed VX unit $e$. The contact is disjoint, giving $h(0)=0$. In the forward empty shear $M$ the magnetic flux changes first by $-C^\mathsf{T}E/3$, then the electric field changes by $C\operatorname{diag}(1/(3a_f))\Phi^+$. Here $C$ is the signed edge–face incidence and $a_f$ the face area. Thus
$$
 (M^{-1}-I)(e,0)=(0,C^\mathsf{T}e/3).
$$
A unit-strength electric kick displaces the flux by $6C^\mathsf{T}e$. Dividing that response by two to read the bracket gives $9[h(n-1)-h(n)]$ for $n\ge1$. The forecast uses only the older stationary records. No layout of the exterior faces or mixture weights enters the reader.

All three taps have zero within uncertainty at lags zero and one. Among the ten positive pilot lags either P4 or W2 alone selects two and three from each respective delayed measurement. W3 is reserved from this inference. It is silent through two waits and then responds at the third. The 90 positive-lag predictions differ by at most $6.67\cdot10^{-8}$ from the fresh signs, including W3 within $4.69\cdot10^{-8}$. The combined allowance is $2.88\cdot10^{-6}$. Switching the two delays, flipping the kick labels or extinguishing W3 defeats the prediction.

The conjugate P kick first changes P4 and W2 after one wait (−.709800 and +.397079). W3 is silent then and responds after two waits (+.090255). Both homes' choices of the P filter agree within the combined allowances. This preparation dependence matters in assigning a propagation time. The test establishes delayed response to controlled perturbations on the release. It does not assign a radial distance, a passive arrival of the strict event or a light cone to the three contacts.

## Which translations are excluded?

For a complex unitary $U$ on the positive-frequency Maxwell space and a unit packet $f$,
$$
 |\operatorname{Im}\langle f,Uf\rangle|\le 1 .
$$
At the first wait the conjugate P bracket exceeds **7.20036** on all ten preparations at each home, including uncertainty. Every conjugate test exceeds one against its own delayed copy. Even the real P and V tests have different self-responses (.421566 and .629693), whereas translating the same spatial profile by a common time would give identical self-responses. This is independent of the fitted speed and of the vacuum preparation.

A basis-independent check uses the [equal-stop loops](light_weyl_signs.json) to determine $\Omega=B_0$. The determinant ratio $|\det B_1/\det\Omega|$ lies between 3.763 and 3.793 throughout. The exact ratio is $34/9$. A compression of a unitary to a complex subspace has determinant modulus at most one. In orthonormal real coordinates this follows by bounding each column norm by one. Changing the fixed coordinates conjugates $\Omega^{-1}B_1$. Even independent basis changes at both stops cancel from the version with denominator $\sqrt{|\det\Omega_0\det\Omega_1|}$.

### Exact one-wait calculation

Write electric and magnetic weights as $x,p$ and let $r=C^\mathsf{T}x$. The pairing is nine times $r^\mathsf{T}p'-p^\mathsf{T}r'$. Let $I$ be the six inner faces, $O$ the exterior, $K=C^\mathsf{T}C$, $G=K_{II}$, $D=\operatorname{diag}(1/(3a_f))$. The pullback of one parked wait is
$$
 T(r,p)=(r-Kw/3,w),\qquad w=p+Dr.
$$
When excluding face $f$ from the magnetic basis choose row matrices $Y_i=e_i^\mathsf{T}, X_i=(e_i-e_f)^\mathsf{T}$ for $i\ne f$. They satisfy $XY^\mathsf{T}=I_5$. In the basis of electric $X$ and magnetic $Y$, suppressing the common factor nine,
$$
 B_1=\begin{pmatrix}
 XD_I X^\mathsf{T} & I_5\\
 -I_5+YGD_I X^\mathsf{T}/3 & YGY^\mathsf{T}/3
 \end{pmatrix}.
$$
Eliminating the identity block leaves the determinant of $I_5+YG(Y^\mathsf{T}X-I_6)D_I X^\mathsf{T}/3$. Since $Y^\mathsf{T}X-I_6=-\mathbf1 e_f^\mathsf{T}$, the rank-one formula gives
$$
 \det(\Omega^{-1} B_1)=1+\frac{\sum_{i\ne f}(G\mathbf1)_i}{9a_f}.
$$
Here $G\mathbf1=(3,3,1,12,6,3)$ and $a_I=(1,1,1,3,2,1)$. The registered choice omits face zero. All six omissions give a ratio above one. Other choices of the central flux need the following argument.

### Two waits for every fixed linear registration

**Claim.** Choose any ten real linear tests among the fourteen channels which could represent five complete complex modes. No common complex unitary and its square reproduce their complete one- and two-wait brackets. The conclusion allows an arbitrarily large unseen Maxwell sector.

Let $S$ be the real symplectic ten-space, $\Pi$ its symplectic projection. Electric weights annihilated by $C^\mathsf{T}$ have zero bracket at every wait and disappear from this comparison. On the six faces the electric range is $V=\mathbf1^\perp$ by the rank-five pilot incidence. Thus $S$ is a hyperplane $\beta^\mathsf{T}r+\mu^\mathsf{T}p=0$ in $V\oplus\mathbb R^6$. Set
$$
 R_j=\Omega^{-1}B_j=\Pi T^j|_S,\qquad
 D_1=\Omega-R_1^\mathsf{T}\Omega R_1,\qquad F=R_2-R_1^2 .
$$

1. In a complex Hilbert realization $\Pi$ is orthogonal. With $L=(1-\Pi)U|_S$, $D_1$ is the imaginary part of the Gram form of $L$ and $F=\Pi UL$. Testing the form against $ix$ gives $\ker D_1=\ker L$. Hence $\operatorname{rank}F\le\operatorname{rank}D_1$ over the reals.
2. On the actual shear $D_1$ is the symplectic pairing of $(1-\Pi)T|_S$. The exterior part is purely electric. Its mutual pairing vanishes. The inner complement has real dimension two. Thus $\operatorname{rank}D_1\le2$.
3. Choose inner $w$ so that the inner part of $T(r,p)$ again belongs to $S$. With $r\in V$ and $p=w-D_Ir$ this requires
$$
 \mathbf1^\mathsf{T}Gw=0,\qquad
 (\beta-D_I\mu)^\mathsf{T}r=-\mu^\mathsf{T}w,\qquad
 \beta^\mathsf{T}r=\beta^\mathsf{T}Gw/3-\mu^\mathsf{T}w.
$$
At least four independent $w$ qualify. After the first equation the two equations for $r$ impose at most one additional condition on $w$ if either row on $V$ is nonzero. If both vanish, $\beta$ is proportional to $\mathbf1$ and both right sides coincide.
4. For these inputs only the exterior part $(-K_{OI}w/3,0)$ escapes. After one more step the inner return before projection is $(K_{IO}D_O K_{OI}w/9,0)$. The signed incident list gives $\det(K_{IO}K_{OI})=936$ exactly. Positivity of $D_O$ makes the return injective. Projection loses at most one electric direction because the magnetic components of $S$ span at least five dimensions. Therefore $\operatorname{rank}F\ge3$, a contradiction.

The [rational check](test_light_wait.py) gives ranks two and six for $D_1,F$ on the registered span. The measured sixth singular value of $F$ is .005070, exceeding the perturbation allowance .002256. [Lean](LightWait.lean) checks the finite Gram rank inequality, omitted-pair bound and elementary identities. The hyperplane and return argument above is a mathematical proof outside Lean. The conclusion concerns fixed linear registrations of five full complex modes and equal steps. A smaller complex family, a larger aperture, time-dependent detectors, anomalous mixing of quadratures, an interacting response or an approximate continuum limit remains a distinct comparison.

### The return rank from additional recorded signs

In a [second follow-up](light_wait_faces.json) on the same ten mixtures, use all six pure fluxes $\Phi_i/3$ as kicks and detectors at one and two waits. Let $H_n$ denote their measured brackets. The first pullback of a magnetic test $p$ has electric part $-Kp/3$. The second has electric part $-2Kp/3+KDKp/9$. With the same normalized bracket the signs thus determine
$
 G=3H_1,\qquad K_{IO}D_O K_{OI}=6G-9H_2-GD_I G.
$
The [earlier pilot inversion](inner_inverse.py) gives each inner gain within $24(3\cdot10^{-7})$. On the calibrated shear branch the integer block $G$ is resolved to nearest integer. The same protocol adds 2,880 real means with field sampling risk below $5.31\cdot10^{-22}$ and visibility above .9727. Use $3\cdot10^{-6}$ per bracket. The operator error of the symmetrized return is at most $54(3\cdot10^{-6})+\|G\|_2^2(7.2\cdot10^{-6})<.00162$. The smallest central eigenvalue across all ten preparations exceeds .05824. Thus the comparison resolves six return directions using the earlier pilots and subsequent signs, without consulting the exterior face layout to estimate the return. The measured phase branch is checked against the finite face support.

## Error budget and replay

Each of 17,440 real sign means uses $2^{58}$ trials. The simultaneous radius $2\cdot10^{-8}$ costs at most $3.22\cdot10^{-21}$ by Hoeffding on the new field signs. For each complex reading use $1.5\cdot10^{-7}$ including numerical integration, rounding and sampling. This uses the [six-node bound](light_check.py), [nine-launch envelope](packet_audit.json), and later test norm below one. The common kick leaves only a phase. The minimum visibility .92218 gives radius $16\arcsin(1.5\cdot10^{-7}/.92218)<2.7\cdot10^{-6}$. Add $36\cdot5\cdot10^{-9}$ for the older pilot signs. Their allowances and the earlier clock and loop calibrations are separate. For the new clock means, each of 74 readings has $2^{48}$ trials and radius $2.5\cdot10^{-7}$, giving total failure probability below $8\cdot10^{-14}$.

An entrywise error $e$ gives operator error at most $10e$. For a determinant multiply by $(1\pm 10e\|M^{-1}\|_\infty)^{10}$. For the two inversions use the measured $\Omega$ and $R_j$, and put $u=\|\Omega^{-1}\|_2$. The error of each $R_j$ is at most $d_j=10u(e_j+e_0\|R_j\|_2)/(1-10ue_0)$. Use $d_2+(2\|R_1\|_2+d_1)d_1$ for $F$. Floating-point evaluation is checked numerically. The independent forward test sends a signed Gauss-preserving displacement through the actual face shears and checks all 4,360 inferred brackets. The generator instead pulls each later detector back to the initial field and evaluates the two arms on all coherent terminal sectors.

Run from the repository root with the release mounted for the first two lines.

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/light_wait_signs.py --rer . --verify
.venv/bin/python -B ../large-defect-collider/science/paired_space/light_wait_faces.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.light_wait
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_light_wait.py
```
