# Can a finite collision weigh the charged packet?

**Five collisions give a half-gap of 0.03903 to 0.04407 in neutral exchange units when both the exchange strength and the centre are fitted.** At the calibrated gain and centre the intersection is 0.041470 to 0.041855. The same sharp births supply the moving negative charge and the neutral probe. Every launch starts with the neutral probe on the left. The finite detector uses no fitted incoming or outgoing scattering wave.

This is the energy scale of the [alternating guide](NATIVE_ARM.md). The measured currents and recoil costs belong to its packet. Like [observer 228's impulse comparison](../../row_26/vacuum_release/recoil_mass/README.md), they leave a rest energy above a common vacuum open. On the [Level 202 contact](FACE_RECOIL.md) the two negative singles have a different instrument and remain at their apertures. No experiment here identifies a lepton family.

[Counts and inverse](pulse_recoil.py) · [Independent energy checks](test_pulse_recoil.py) · [Finite algebra](ChargedBand.lean) · [Stationary comparison](SCATTER_WINDOW.md)

## A pulse without a reflected input

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113. Observations manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Observer 2661 and peer 2663 keep both sharp orders and both collars of their strict write. On matched replicas use the [two-partner preparation](SCATTER_WINDOW.md#two-partners-on-one-guide). The receivers use the 66 enrolled seats in path order, counted from zero. The archive establishes the contacts. Apertures, preparations, continuing record clocks, simultaneous exchange, endpoint controls and counts are supplied for this experiment.

At seat $i$ in $[a,b]$ prepare amplitude proportional to
$\sin(\pi(i-a+1)/(b-a+2))\exp(ipi)$.
Put the lower on the even seats from 22 through 44 with $p=\pi/2$. Put the upper on 2 through 18 with $p=\pi/2+r$. Normalize each. The incident lower has zero mean current and no contact with the upper. It has a spread in energy. Release for 72 comparisons at one third of an exchange unit of time per record of 2661, with equal counts on the participating clocks. All 4,290 ordered pairs of distinct positions evolve, including both ends and both orders of the stocks. Apply exchange strength $h$ on a bond occupied by both and unit strength on the vacancy exchanges.

| Incident $r$ | $h$ | Upper loss | Lower gain | Contact energy | Lower current |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1/18 | 1 | 0.001876 | 0.005157 | −0.003280 | 0.371717 |
| 1/4 | 1 | 0.057467 | 0.060518 | −0.003050 | 0.430922 |
| 1/2 | 1 | 0.132422 | 0.135101 | −0.002679 | 0.458830 |
| 1 | 1 | 0.250267 | 0.252441 | −0.002175 | 0.381893 |
| 1/2 | 1/2 | 0.197854 | 0.202777 | −0.004920 | 0.707341 |

Compare the final joint energy to the sum of the two one-stock operators compressed to distinct seats. On adjacent seats the two missing independent hops remove one diagonal unit. The occupied exchange adds $h$ on the antisymmetric component. Thus the connected energy is $hP_{\rm odd}-P_{\rm adjacent}$. Count adjacency and the odd projection on separate copies, keeping all other outcomes. **Lower gain minus upper loss plus contact energy** is within 0.000003 of zero in every case, with counting allowance below 0.000024. Omitting the contact energy fails every balance. The current column gives the lower's mean sine from its translation measurement. It omits the occupied exchange current.

## Which records enter the inverse?

Read the upper's position on one set of copies and retain every outcome. Store that upper at 2682 by a reversible endpoint transposition, keeping the lower position coherent. This requires only the upper label to be distinguished during readout. A neutral removal leaves all final cuts unchanged. Compensate route phases on the lower by the measured exchange paths. Equivalently trace over the upper as an unread reference. No detector reads a hidden amplitude.

Use a supplied control branch which parks the lower at seat zero with exchanges off, retaining its original seat reversibly in an address register. Undo the routing after the dwell. Match the loading phases using zero-delay copies. Remove one neutral exchange energy from the resulting phase in processing. Write $G$ for this centred one-stock energy, $B$ for the projector on the two ends and $U=\exp(-iG/3)$. For delays $k=1,\ldots,6$, measure both quadratures of $\langle U^k\rangle$ and the imaginary parts of $\langle BU^k\rangle,\langle U^kB\rangle$. Test the end flag on the specified side of the dwell and score its complement with an unbiased sign. This keeps the normalization of every trial. The order of the flag matters.

Use separate copies for the end frequency and for a Fourier comparison on each label, padding the 66 sites with zeros to 132 ports. The phase outcomes are $p=\pi j/66$. The neutral energy is $1-\langle\cos p\rangle$ minus half the end probability. The charged input has exactly zero mean $G$ on the implemented guide. Its charged gain is therefore $u=\langle G\rangle$ after flight. The fit below only needs the measured final $u$.

## A finite identity for arbitrary packets

Let $X$ be minus half the open nearest-neighbour adjacency and $Z$ the alternating sign, positive at zero. Test the family
$$
G=JX+MZ+cI-JB/2.
$$
The implementation gives $J=1$, $c=-1/24$ and $M=1/24$ from the measured alternating squares 238 and 235 divided by 36. We withhold these values from the three-parameter fit. A shift in the energy of every stock cancels between the parked and released branches.

Each neighbour has the opposite sign, so $XZ+ZX=0$. The missing outward step at an end removes a quarter from the diagonal of $X^2$ compared to the padded Fourier measurement. Put
$$
v=\langle G^2\rangle,\quad b=\langle B\rangle,\quad
t=\operatorname{Re}\langle BG\rangle,\quad P=\langle\cos^2 p\rangle .
$$
Squaring $G+JB/2-cI$ gives
$$
v+Jt-J^2(P-b/2)=c(2u+Jb)+M^2-c^2.
$$
This holds on mixed lower records as well as pure inputs. The [Lean identities](ChargedBand.lean) check the neighbouring signs, expansion and elimination after clearing denominators. The [matrix tests](test_pulse_recoil.py) check the boundary terms, both detector orders and the collision cost. At $J=1,c=-M$, the inverse is $(P-b/2-v-t)/(2u+b)$. The sign of $M$ in the general fit requires a parity identification. Its magnitude is the band half-gap.

For $0\le J\le2$, $|c|\le1.09$, compare the left side to the measured coefficient $2u+Jb$ in each packet. Eliminate the common intercept by differences. The [reader](pulse_recoil.py) covers the entire gain range in bins of width $2^{-17}$. It enlarges the residual by the bin half-width times $|t|+4|P-b/2|+1.09b$ in addition to the count errors. For each surviving centre interval it bounds the convex quadratic in $c$ giving $M^2$ by its vertex and endpoints. These are outer bounds.

The first three packets admit $0.03850$ to $0.04464$ for $|M|$. All five constrain $J$ to 0.99798–1.00203 and $c$ to −0.04338 through −0.03995. For a competing pitch rule replace $\cos^2 p$ by $((p\bmod\pi)-\pi/2)^2$ with the same end correction. The first three central readings admit $J=0.88281033$, $c=-0.01444627$, $|M|=0.02222206$. The five exclude every such fit in the tested range. This result is specific to those operators and boundary conditions.

## Clock and counting errors

For $x=G/3$, $d=2-2\cos x$, expand
$$
9x^2=18\sum_{n\ge1}\frac{d^n}{n^2{2n\choose n}}.
$$
This follows by squaring $2\arcsin(\sqrt d/2)$ on the principal branch. Differentiate in $x$ and divide by six for $G$. On the specified clock domain $\|G\|\le1.09$, $d<0.14$. After six terms the absolute remainders for both expressions are below $10^{-8}$ by a geometric bound with ratio 0.14. Take the average of the two end-ordered imaginary scores for the real cross term. The simulated sensor uses the complete finite spectrum. The inverse receives only sign counts and port totals.

Use $2^{42}$ simulated trials per setting, seeds 26615017 through 26615021. For each panel allow 24 real clock means, four events and six Fourier means. Hoeffding and a union bound give simultaneous 99% radius $\sqrt{2\log(34000)/2^{42}}+10^{-10}$ for a sign mean. Scale it by half the score range for other bounded readings. The meter propagates the absolute coefficient sums and the two Taylor remainders before taking ratios. All probabilities use the stated simulator, calibrated shutters and ideal coherent routing. Neither the finite count allowance nor the two-control comparison covers a change in those operations.

Use the [reproduction commands](README.md#reproduction) to emit the histograms, signs, event totals and bounds.
