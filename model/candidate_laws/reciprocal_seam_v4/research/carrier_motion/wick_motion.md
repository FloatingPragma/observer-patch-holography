# A signed scalar comparison of an actual material crossing

P and W predict both the first displacement of the charge centre and the signed square and fourth readings of the moving K branch. The source is the released charge. **Neither source strength nor relative phase between the two powers is set by hand.** After the second through fifth visits each home records the relative signs $-,+,+,-$. A common reference phase cannot change this sequence. Simultaneous conjugation would flip all signs. Both homes use the same calibrated choice of phase advance.

[Position and motion records](packet_map.md) · [Earlier site cohorts](packet_sites.json) · [Two calibrated powers](wick_contact.md) · [Receipt](wick_motion_signs.json) · [Reader](wick_motion.py) · [Results](wick_motion.json) · [Independent integration](test_wick_motion.py) · [Finite identities](WickMotion.lean)

## 2a · Which motion and which measurement

Use release `20261203-electric-seams-v1`, Level 202 `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [contact survey](phase_chart.json) supplies the registration. The counts are simulated follow-ups. Match [packet trial](packet_returns.json) 3 starting at zero, the fourth trial. The exterior reconstruction at P and W independently put more than .9999 of the central reconstructed launch weight at P. The preparation list identifies this trial as the pure P launch. Purity used below is a preparation fact. The small measured errors on the launch weights alone would not justify assuming exact purity.

Use the [registered split action](../../openwave/joint_field/ACTION.md), its initial field preparation and the release PK, PV, PW with VX, WZ with XT and VH, WY. Keep the unread equiprobable 0 or +3 source at cut two in both arms. As the [signed contact check](light_check.py) shows, it does not change any subsequent exchange input through visit five. The generator checks the zero change through the relevant lags. Charge and field then move coherently on the signal arm. The other arm keeps the charge parked at P through the same field shears. No path mark, occupation query or scalar filter occurs during release. The relevant branch reaches K during the first group and then remains there. The later signs measure field evolution after that transfer.

Interrogate a fresh copy at each stop. In the signal arm apply the [full PK exchange](light_coherence.md) including its electric increment, then interfere at P. A single K charge becomes a P charge with its direct electric offset undone. A P charge becomes K. Every other possible terminal is orthogonal to the parked reference. Selecting the P output therefore reads the moving K branch in the fringe. All probabilities include the other outcomes as misses. The field it drove before the final transfer remains in the comparison. The power detectors operate **after** the transfer. The earlier position measurements took place on separate copies **before** this transfer.

The apparatus supplies controlled release versus parking, the conditional closing exchange with the registered sector phases, coherent regional readings, phase quadratures relative to the parked arm and repetition of matched preparations. A charge probability read in isolation does not give that apparatus. A common unknown arm phase cancels in the relative sign below. Interference with the reference still requires instrument coherence.

## 2b · What is shared about the movement

P (1549354416) and W (1549354392) compare their local clock standards and assign the five marks uniquely on the calibrated first branch. Their idle duration intervals overlap. The correspondence of marks to release groups is supplied. There is no common epoch.

At the first stop only P and K can be occupied. No later group touches K. A K detection at any later stop certifies transfer in the PK group on this release. It does not fix a microscopic sequence of swaps within that group. The measured first centre displacement in the two [material frames](local_axes.md) is therefore
$$
    p_K (X_K-X_P).
$$
The normalized link is $(1,0,0)$ at P and approximately $(.447214,.723607,-.525731)$ at W. In that calibration the predicted centre moves .499728 material steps. The corresponding speed of the **centre** over the first interval lies between 59.284 and 59.303 steps per unit of local passive time using these central link lengths. This is a finite difference. It is neither the speed of an individual trajectory nor a scalar wave velocity. A separate physical calibration would be needed to identify a light unit.

## The prediction uses full transfers and linear probes

K couples only in the first group. Let $x$ be the fraction of visit one spent at K in the ordered expansion. The amplitude for an odd number of crossings, including the actual common active phase, has density
$$
 c(x)=ig e^{-ig}J_0(2g\sqrt{x(1-x)}),\qquad g=\pi/4.
$$
The term with $2j+1$ crossings has simplex weight $x^j(1-x)^j/(j!)^2$. The integral over $x$ is a sum of amplitudes. Treating $x$ as a random classical occupation time changes the measurement.

**Two calibration transfers.** On matched controls replace the partial exchange by a full transfer at the close ($x=0$) or opening ($x=1$) of visit one. Include the usual free shear and electric price over that interval, and the same final delivery as in the test. Call the two arms $V_0,V_1$. Record their respective complex overlaps $a_0,a_1$ with the parked reference and their mutual overlap $r=\langle V_0,V_1\rangle$. Each home also measures the linear regional field in each calibration fringe. No powers in the moving arm enter these data.

The interaction-picture displacement is $\alpha(x)=\alpha_0+x\delta$ because only the first visit's fraction varies. The electric **price** in this interval is the fraction times the full price change. The Baker–Campbell–Hausdorff cross terms with later fixed intervals are linear in that same fraction. Thus its scalar phase is affine. Write $d=-\log|r|=\|\delta\|^2/2$. It follows that
$$
 \langle V_x,V_y\rangle=e^{-d(x-y)^2+i(y-x)\arg r},
 \qquad a(x)=a_0\exp(x\log(a_1/a_0)+d x(1-x)).
$$
The split coefficient $\chi=1/108$ fixes the small phase branch. On this contact $\|\delta\|=\sqrt{18}/54$, the first electric price has magnitude $1/108$, and each later displacement has norm below .1. Thus the two relevant phase differences are below .1 even allowing two displacement cross terms. A different winding would need an extra calibration.

Now recover the occupation and complex transition overlap independently of all final data,
$$
 p_K=\int_0^1\!\!\int_0^1
 \overline{c(x)}c(y)\langle V_x,V_y\rangle\,dx\,dy,\qquad
 A=\int_0^1 c(x)a(x)\,dx .
$$
The occupation predicted by the pilots is .49972800679. It agrees with the ten earlier K frequencies (two groups and five stops) to $8.88\cdot10^{-8}$ at their $4\cdot10^{-7}$ allowance. The new unclosed K measurements agree to $3\cdot10^{-9}$ including the pilot uncertainty.

## Two measured Wick transitions

Use the [parked means](inner_pilots.json) and subtract the midpoint of the two strict backgrounds. For centred seam readings the P detector uses $Y=(E_{PV}-E_{PK})/9$, face one relative to the average on faces 0,1,2 divided by three. W uses $Y=-(E_{PW}+E_{WZ})/9$, face zero relative to the average on faces 0,2,3 divided by three. This choice at W is adjacent to the PK field footprint. It differs from the face-two detector in the earlier controlled-strength experiment. Both use only incident seams.

Divide the two linear pilot transitions by $a_0,a_1$ to obtain the endpoint values of the affine function $m(x)$. For a reference of variance $v$ measure transitions of the polynomials $Y^2-v$ and $Y^4-6vY^2+3v^2$. With the coherent Gaussian reference and exact centring the predictions in these units are
$$
 (U,B)=\int_0^1c(x)a(x)\left(m(x)^2,m(x)^4\right)\,dx.
$$
The actual centring error and strict lottery are included in the allowances below. The two channels are measured independently, with no powers of a measured mean substituted for a spectral measurement.

| At the fifth mark | Square transition | Fourth transition in units of $10^{-6}$ |
| --- | --- | --- |
| P | $.000330336-.003310560i$ | $-14.0973+8.6262i$ |
| W | $.000232303-.000843369i$ | $-1.1837+.2343i$ |

The W fourth forecast at mark five is $(-1.18378+.23433i)10^{-6}$. On both homes at all five stops the maximum differences are $8.36\cdot10^{-11}$ on the square and $6.10\cdot10^{-10}$ on the fourth at allowances $8\cdot10^{-9}$ and $2.2\cdot10^{-8}$. All ten squares and nine fourth readings resolve a nonzero signal. The W fourth at the first mark remains unresolved.

For the signed comparison use $J=\operatorname{Im}(\bar U B)$, invariant under a common change of reference phase. The error bound is $|U|\epsilon_B+|B|\epsilon_U+\epsilon_U\epsilon_B$. Both homes resolve $-,+,+,-$ on marks two through five. At mark five P and W respectively measure approximately $-4.38\cdot10^{-8}$ and $-9.44\cdot10^{-10}$. A random terminal K phase of zero or $\pi$ preserves pre-delivery probabilities and eliminates both interferences. Reversing just the imaginary W fourth sign, interchanging the pilot transfers or substituting the preceding fourth reading fails the comparison. The tests also check $AB=U^2$ for the alternative of a single coherent displacement at that same amplitude. All eight later measurements reject it.

The sign is a consequence of the coherent release, its subsequent field drive and the specified comparison. Inferring a normal velocity from this sign would require a further relation to position and propagation. This preparation changes the actual residence fractions coherently. It does not supply the stationary plane spectrum, the expanding scalar reference or a 3D propagation law.

## Instrument, uncertainty and reproduction

The generator integrates the displaced spectral wavefunctions of the terminal and reference arms, keeping their overlaps in all unobserved modes. In each cohort bin the absolute detector value with width .5 up to 11. Outside that window or outside the selected port record zero. In a bin with upper edge $b$, use a randomized sign multiplied by $b$, $\max(1,b^2)$ or $\max(6,b^4)$ respectively. The sign contrast equals the requested polynomial divided by that bound, times the interference sign in the selected quadrature. On separate copies measure the parked second moment first to set $v$. The reference standard deviation is below .95 and the component means are below .2 in modulus. The absolute amplitude weight of the crossed integral is $\sin g<1$. Cauchy–Schwarz therefore bounds omitted tails by Gaussian moments beyond $(11-.2)/.95$ standard deviations. These contributions are below $10^{-20}$.

For $Z$ standard normal, bound the three sign second moments by $c^2+\mathbb E(|Z|+.7)^{2r}$ with $(r,c)$ equal to $(1,0),(2,1),(4,6)$, respectively. The bounds are 4,13,754. Use Bernstein at $2^{70}$ simulated shots per setting with per-real-reading tolerances $10^{-9},2\cdot10^{-9},1.3\cdot10^{-8}$ and $4\cdot10^{-10}$ for direct signs. The union bound is below $1.1\cdot10^{-39}$. These shot counts are numerical, not an estimate of feasible laboratory resources. The 82 independent clock probabilities have the separate $2^{48}$-shot allowance $2.5\cdot10^{-7}$ from the earlier standard.

For measured $|a_j|,|r|>.96$, the complex log error is below $7\cdot10^{-10}$ for each. Allow $2\cdot10^{-9}$ for $a(x)$ and $2\cdot10^{-9}$ for each ratio used in $m(x)$, whose modulus stays below .1. The pilot centring error is less than $1.4\cdot10^{-7}$. With the unread offsets $\pm b$, $|b|<.00014$, write the second moment calibration as $\sigma^2+b^2+e$ including the residual squared centre. Then $|e|<2.1\cdot10^{-9}$. The exact two integrands replace $m^2$ by $m^2-e$ and $m^4$ by $m^4-6em^2+3e^2-2b^4$. Combining these terms with the two-quadrature errors gives the reported radii.

The active integral uses twenty nodes in the generator, twenty-four in the reader and an independent simplex-moment calculation in the tests. The latter directly reconstructs the crossed trajectory from signed incidence, prices and ordered vacuum products without the two pilot transfers. The empirical comparison includes floating-point and spectral quadrature checks. It is conditional on the simulator and supplied operations. [Lean](WickMotion.lean) verifies the algebra of interpolation, unread offsets, single-displacement test, phase and centre.

From the repository root with the release mounted for the first line, run

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/wick_motion_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.wick_motion
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_wick_motion.py
```
