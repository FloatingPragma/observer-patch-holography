# A source-dependent phase and a test of common modular time

**2a · What changed.** At the gate $y=(.42,.56,0)$ a single live BA contact shifted the AC fringe by **.001026 ± .000034 radians** between drives. Inverting the contact reversed the shift. The phase accurately measures a change in the local report odds. A separate two-clock experiment ruled out interpreting the reloaded odds as a common modular evolution of the two clocks. One extra pilot sign can even establish a change of modular **axis** at a gate where all active frequencies stay fixed.

**2b · What the observers can predict.** The phase together with three pilot sign means determines the proposed [scalar clock ratio](../matter/REVERSAL.md) on the calibrated sharp initial slice. The prediction uses neither a delivered address nor a polarization input. It still requires testing on independent proper clocks. No rate conversion can be inferred from counting control pulses.

[Plan and additions](PLAN.md) · [Simulation and reader](beat.py) · [Counts](beat.json) · [Independent checks](test_beat.py)

## The matched reports

Use [v5 World fork 204](../README.md#2a--who-compares-what), Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot 0. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1600534000 to D,B,A,C,X,Z,U,T,H,Y = 782,777,730,731,728,776,729,550,556,559. The archive fixes the opening. Every new count below is a simulated follow-up on matched copies.

H selects the [two-sign gate](../UNIFORM.md) with stationary supplier and keeps the [sharp rest report](../cone/DIPOLE.md). The D or B probability on an admission is
$$
 p_\pm=1/2\pm q/36,\qquad q=(1/6-(u\cdot y)^2)/28,\quad u=(3,4,0)/5 .
$$
Conditional on activation the two letters are fair. Count B separately and retain D versus blank. Encode D as the odd mode $o=(1,-1)/\sqrt2$ on DB and blank as the even mode $e=(1,1)/\sqrt2$. Their probabilities are $\lambda=p/(2-p)$ and $1-\lambda$. The AC reference independently uses the same selector at zero drive. Thus its odd probability is $1/3$. These are deliberately prepared references. The two alternatives on any one trial are classical reports. Coherent probes use separate matched copies.

Use [the second neutral and seven registered links](../../scatter/LOAD.md) with fields $(0,0,0,0,1,0,-1)$. Park the second neutral at T. Route a sharp launch to B or D and apply the [X encoder](../../skyboost/README.md) `01h0011100h` on DB with A vacant. This makes odd or even up to phase with success $1/2$ in either case. Move T to A via U,C. For the reference comparison repeat on AC with X vacant. Two routed terminal X analyzers with vacant helper pairs UT and XZ measure both parities. The generator checks use all 28 two-neutral placements. A common electric phase drops out of each comparison. Label forwarding, preparations, resets, gate choice, repetitions, and a fixed orientation for comparing the signs are supplied apparatus.

## One clock in isolation and two clocks together

For a faithful two-mode reference the modular action at $t$ is conjugation by the matrix of weights raised to $it$. Up to phase its relative odd amplitude is $e^{-itg}$, where
$$
 g=\log[(1-\lambda)/\lambda]=\log[2(1-p)/p],\qquad g_0=\log 2 .
$$
A native turn has odd phase $-\pi/2$ in the exponent. Each isolated turn therefore implements a positive modular increment $\pi/(2g)$. Using the fixed zero-drive reference gives the same increment on both pairs. Reloading DB changes this conversion. The relative modular unitary $\rho_p^{it}\rho_0^{-it}$ adds angle $t(g-g_0)$ on DB. This is an observable prediction when tested against a separate reference on AC. The sharp record algebra alone has no such phase.

On the two-pair code the simultaneous generator after common subtraction is $(\pi/2)(P_{o,DB}+P_{o,AC})$. The modular generator of the product is $gP_{o,DB}+g_0P_{o,AC}$. They are proportional exactly when $g=g_0$. Even allowing correlations, any faithful reference producing the same continuous action up to a common rate on the full matrix algebra has negative log equal to that simultaneous generator times a constant plus a scalar. This follows by commuting the difference with all matrix units. Exponentiation forces equal odd marginals and independence. At the two nonzero-contrast rational settings a product reference cannot even implement the single turn at a different winding. Equality would require $g/g_0=(1+4j)/(1+4k)$ for integers $j,k$. The odds are rational, strictly between 1 and 4 and distinct from 2. A rational power of 2 is rational only for integer exponent, by prime factorization. Finite phase precision alone does not exclude distant aliases.

**How to see the failure.** On AC, start at A and ask Z and Y on separate copies after one simultaneous turn. Its principal advance is $1.570715\pm .000496$. Use the [registered split](../../scatter/LOAD.md) on the odd-even column to prepare $(oe+i\,eo)/\sqrt2$ up to phase. After $M=256$ joint turns without intermediate marks measure $Z_{DB}Z_{AC}$, or first give AC one further turn. On $oe,eo$ the product of the Z questions exchanges the alternatives. The second reading and the negative of the first are cosine and sine of their relative phase. A common modular time calibrated by AC would give
$$
 \delta=M\theta_{AC}(g/g_0-1).
$$
The measured parity odds and AC angle predict **[.72452,.76318]** radians on the positive drive at $(.42,.56,0)$ and **[−.76486,−.72627]** on the negative drive. The independent coherence probe gives **−.000010 ± .000992**. Its channel is identical under the two drives, so one probe bank serves both. An added DB turn gives $1.57068\pm .00100$. An unreported fair choice of zero or two extra DB turns erases both quadratures. This tests the clock identification for these references and this exposure. It does not require another observer to use this reference.

## What a live contact transmits

On a new wave of DB reports apply the adjoint encoder with the same empty-helper rule before loading AC. Its success is $1/2$ independently of the input. This turns odd back to B and even to D. Split the other neutral from A into positive Y. Give BA one turn. Ask AC for X and Y separately, scoring empty or double AC as zero. No source label chooses the contact or reaches the AC detector.

For a neutral at D only the A arm of AC picks up the stay amplitude $t=(1-i)/2$ in the one-on-each subspace. For B only the C arm does. The off-sector alternatives have zero signed readout. Therefore the unconditioned fringe on prepared copies is
$$
 Z=\langle X\rangle+i\langle Y\rangle
 =i[(1-\lambda)\bar t+\lambda t]
 =\lambda-1/2+i/2.
$$
Three turns conjugate $t$ and predict $-\bar Z$ without a fit. Omitting the decoder gives $i/2$ on both drives because both parity alternatives have the same seat populations. At the first displaced gate, inverse and unrotated phase changes are $-.001027\pm.000034$ and $-.0000011\pm.000026$. The phase response survives a common unknown positive visibility. Invert it with $\lambda=(1+\Re Z/\Im Z)/2$. On the positive drive the implied modular gap is $.694428\pm.000039$, independently checked by parity at $.694428\pm.000017$. This is a contact-induced phase change of an ensemble fringe. It can arise purely from changing the mixture of the same two scattering responses.

## A hidden angular comparison that breaks the degeneracy

Take $y_1=(.42,.56,0)$ and $y_2=(.42,.56,.48)$. Both have $u\cdot y=.7$. Any fixed reader driven only by fresh accepted labels and the admission flag has identical laws at both settings, even with adaptive coherent contacts. Couple the same incoming labels and proceed by induction. Yet the sharp initial scalar in [the round calibration](../matter/BALANCE.md) requires
$$
 \log \rho(y)=-\frac{2}{21\cdot36\pi}\sqrt{1-|y|^2}\,(u\cdot y)^2 .
$$
A common nonzero change of scalar normalization preserves this separation. At the pole the log ratio is zero while the isolated reloaded modular increments give $\log(g_-/g_+)=.001911\pm.000048$. At the activation node $(0,5/\sqrt{96},0)$ the two drives give identical label laws but the proposed log ratio is $-.00012070$.

Ask one extra X, Y or Z question on a fresh high-bit pilot at the same hidden supplier setting as the admission pair. The [gate moments](../cone/DIPOLE.md) give $m=2y/7$ for the mean sign vector. The proper high-bit rotations cover all 57 choices. In the matched qubit algebra let $R=(I+m\cdot\sigma)/2$. Its relative entropy from the polar reference is
$$
 D(I/2\Vert R)=-\tfrac12\log(1-|m|^2),\qquad
 s_y^2=(49 e^{-2D}-45)/4 .
$$
This follows from the two eigenvalues. It recovers the round static lapse **factor** from records. It does not show that a clock advances at that rate. Just the Z sign separates the two specified choices. For unknown bearings use all three. Combine the factor with $p=2\lambda/(1+\lambda)$ from the contact phase and $(u\cdot y)^2=1/6-504(p_+-p_-)$. Neither the station label nor the assumed $u$ enters this inversion.

| Gate | Inferred $s_y$ | Predicted log proper ratio from signs and phases | Round model |
|---|---:|---:|---:|
| $y_1$ | [.71403,.71426] | [−.00030032,−.00028872] | −.00029467 |
| $y_2$ | [.52857,.52901] | [−.00022227,−.00021356] | −.00021818 |
| Node | [.85994,.86005] | [−.00012828,−.00011440] | −.00012070 |

**Held test of a common time axis.** Retain the blank flag with the additional sign. Put $F(v)=1/6-(u\cdot v)^2$. The [fourth moments](../README.md#four-pilots-integrate-the-needed-moments-exactly) give
$$
 c=\mathbb E[vF(v)\mid\mathrm{admit}]=y/84-(u\cdot y)u/14.
$$
Only the linear term $12y\cdot v/7$ in the admission kernel contributes. The two blank-conditioned signs have means $z_\pm=(m\mp c/18)/(1\mp q/18)$, hence
$$
 z_+\times z_-=-\frac{(u\cdot y)y\times u}{441(1-q^2/324)} .
$$
At $y_2$ the held vector is $(.00060969,-.00045768,.00000047)$ with Euclidean error below $.00001303$. At $y_1$ it is consistent with zero. At the node the Z component is $.00028288\pm.00000783$ despite unchanged activation. For two faithful qubit references to generate a common modular flow up to rescaling on these matched X,Y,Z questions their logs must agree up to scale and identity. They must commute. The Pauli commutator is proportional to the displayed cross product, excluding that identification. This concerns the **reloaded blank-conditioned pilot algebra**. A fixed external reference or a physical transport of axes across drives needs its own comparison. Neither changing the modular reference nor reading a sign likelihood determines the physical time standard in [the reversal test](../matter/REVERSAL.md).

### Even rotating the matched axes leaves a spectral test

The cross products require an axis change of at least .0127 radians at $y_2$ and .0129 at the node, using the lower bound on the cross norm and upper bounds on the two lengths. Allow independent unitary identification of the signs between drives at every gate. On a qubit, a complete modular rotation still has gap $g_\pm=2\operatorname{atanh}|z_\pm|$, by the measured eigenvalue ratio. The ratio of modular increments for equal unwrapped phase is necessarily $g_-/g_+$. This compares the two **blank-selected pilot** references, different from the D versus blank alternatives on DB.

An additional check on those counts rules out even a free affine conversion of the log ratio across the three gates. Write $T_i$ for the last table's predictions inferred from signs and phases, $L_i=\log(g_-/g_+)$, and subscript 3 for the node. If $L_i=a+bT_i$ with any common constants,
$$
 L_1=L_2+\frac{T_2-T_1}{T_3-T_2}(L_2-L_3).
$$
The interval extrapolated from $L_2,L_3$ is **[−.01456,−.01286]**, disjoint from **[−.02274,−.02218]** measured at $y_1$. The angular calibration and drive profiles here are fixed. This excludes a universal gap-to-clock identification of this form even after changing axes, drive normalization and a common offset. A general position-dependent time standard remains undetermined. Nothing in the argument assumes that the native dynamics implement these blank-selected modular groups.

## Counts and uncertainty

All banks simulate independent grouped draws with fresh prepared inputs, conditional on the upstream source and pilot heralds. The eight source banks each use $2^{43}$ admitted trials per question. `H_rejected` retains the negative-binomial losses for the pair table, then X,Y on each of forward, inverse and unrotated. Histograms start with stock failure and DB selector loss. The pair then reports AC selector loss, both preparation losses separately and ee, oe, eo, oo. Contacts give encoder loss, decoder loss if used, positive, negative, empty and double. Split probes use $2^{29}$ trials, with stock loss, the two preparation losses, positive and negative. The one-turn check needs just stock. Marginal and joint pilot questions use $2^{37}$ and $2^{39}$ admissions each with losses retained. Joint counts list active plus, active minus, blank plus and blank minus. All appointment counts are local. No global synchronization or physical budget for preparing the reports is assumed.

Conditional on $n$ retained preparations, bound each proportion by $\sqrt{33/(2n)}+10^{-10}$ and each signed mean by $\sqrt{66/n}+10^{-10}$. The padding covers probability rounding in this grouped model. Propagate intervals through ratios, logarithms and the inverse phase. For quadrature error $e$ use angle width $\arcsin(\sqrt2 e/|\hat Z|)$ when resolved. For vector errors $d$ the cross-product error is bounded by $d(|\hat z_+|+|\hat z_-|+d)$. The simultaneous sampling exception over at most 120 component readings is $240e^{-33}<1.2\,10^{-12}$. This bound excludes calibration and model uncertainty.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.modtime
.venv/bin/python -B -Werror -m "$m.beat"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_beat"
~~~
